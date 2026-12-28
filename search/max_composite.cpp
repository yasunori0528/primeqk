// 手札から出せる最大の合成数を探す (並列化，途中保存，再開に対応)
//
// 使い方: max_composite [手札] [出力先フォルダ]
//   手札の既定値は山札全体 (1~K 各4枚とジョーカー2枚)．"deck" でも指定できる
//   出力先の既定値は work/max_composite/<手札>
//
// 素因数場の桁数 d を小さい順に調べる．d が大きいほど合成数の桁数の上限が下がるので，
// 上限が見つかった最大値以下になれば，それが全体での最大だと確定して終わる．
//
// 出力先フォルダの中身:
//   best.txt        最大値の更新履歴 (最後の行が今の最大．1行に「d 合成数」)
//   checkpoint.txt  途中経過
//
// Ctrl+C か kill で止めると途中経過を保存して終わる．同じ引数で実行すると続きから再開する．
// 強制終了や停電のときは最後の保存時点 (1分以内) から再開する．
#include "../core/head.h"

random_device seed_gen;
mt19937 engine(seed_gen());

#include "../core/time.h"
#include "../core/math.h"
#include "../core/miller_rabin.h"
#include "../core/pollard_rho.h"
#include "../core/trial_divition.h"
#include "../core/card.h"
#include "../core/hand.h"
#include "../core/max_prime.h"
#include "../core/min_prime.h"
#include "../core/search_composite.h"
#include "../core/max_composite.h"

#include "common.h"

using result = max_composite_search::result;

struct progress {
	int d = 2;              //調べている素因数場の桁数 (d-1 桁以下は完了)
	int unit = 0;           //search_small の番号．small_units() 以上なら search_large を調べている
	uint64_t pos = 0;       //unit の中，または大きい素数の，次に調べる位置
	double seconds = 0;     //探索にかけた時間の合計
	vector<string> records; //更新履歴 ("d 合成数")
};

void save(const filesystem::path &dir, const string &key, const progress &s) {
	string history;
	for (const string &r : s.records) history += r + "\n";
	replace_file(dir / "best.txt", history);

	ostringstream f;
	f << "primeqk-max-composite-1 " << key << "\n"
	  << s.d << " " << s.unit << " " << s.pos << " " << s.seconds << " " << s.records.size() << "\n" << history;
	replace_file(dir / "checkpoint.txt", f.str());
}

progress load(const filesystem::path &path, const string &key) {
	ifstream f(path);
	string version, k;
	progress s;
	size_t n = 0;
	f >> version >> k >> s.d >> s.unit >> s.pos >> s.seconds >> n;
	if (!f || version != "primeqk-max-composite-1") fail(path.string() + " を読めません");
	if (k != key) fail(path.string() + " は別の手札 (" + k + ") の途中経過です");
	for (size_t i = 0; i < n; i++) {
		string d, c;
		if (!(f >> d >> c)) fail(path.string() + " を読めません");
		s.records.push_back(d + " " + c);
	}
	return s;
}

string format_time(double sec) {
	ostringstream s;
	s << fixed << setprecision(1);
	if (sec < 60) s << sec << "秒";
	else if (sec < 3600) s << sec / 60 << "分";
	else s << sec / 3600 << "時間";
	return s.str();
}

int main(int argc, char **argv) {
	if (argc > 3) {
		cerr << "使い方: " << argv[0] << " [手札 (0-9,T,J,Q,K,X) または deck] [出力先フォルダ]" << endl;
		return 1;
	}

	bool is_deck = argc < 2 || string(argv[1]) == "deck";
	string cards = normalize_hand(is_deck ? DECK : string(argv[1]));
	hand h(cards);
	int max_d = h.max_natural().second;
	if (max_d < 3) fail("手札が少なすぎます");
	if (max_d > 76) fail("手札が多すぎます (76桁まで)");

	filesystem::path dir = argc > 2 ? filesystem::path(argv[2]) : filesystem::path("work/max_composite") / (is_deck ? "deck" : cards);
	filesystem::create_directories(dir);
	lock_directory(dir);

	progress now;
	bool resumed = filesystem::exists(dir / "checkpoint.txt");
	if (resumed) now = load(dir / "checkpoint.txt", cards);

	result best;
	if (!now.records.empty()) {
		string s = now.records.back();
		best.s = s.substr(s.find(' ') + 1);
		best.val = uint256::from_str(best.s.substr(0, best.s.find('=')));
	}

	signal(SIGINT, on_signal);
	signal(SIGTERM, on_signal);

	cout << "手札 " << cards << " (" << max_d << "桁), 出力先 " << dir.string() << endl;
	if (resumed) cout << "再開: 素因数場 " << now.d << "桁, 最大 " << (best.s.empty() ? "なし" : best.s) << endl;

	double base_seconds = now.seconds;
	int64_t t_start = get_time_ns();
	auto elapsed = [&] { return (get_time_ns() - t_start) / 1e9; };
	double last_save = 0;
	auto checkpoint = [&] {
		now.seconds = base_seconds + elapsed();
		save(dir, cards, now);
		last_save = elapsed();
	};
	auto log = [&](const string &message) {
		cout << "[" << format_time(base_seconds + elapsed()) << "] " << message << endl;
	};

	int threads = omp_get_max_threads();

	// [now.pos, end) を f(lo, hi, best) で並列に調べる．止めるように言われたら途中で戻る
	auto run = [&](uint64_t end, uint64_t width, const string &phase, auto f) {
		while (now.pos < end && !stop_requested) {
			double t = elapsed();
			uint64_t rest = end - now.pos;
			int n = min<uint64_t>(threads * 16, (rest + width - 1) / width);
			vector<result> results(n, best);
#pragma omp parallel for schedule(dynamic, 1)
			for (int i = 0; i < n; i++) {
				uint64_t lo = now.pos + width * i;
				f(lo, lo + min(width, end - lo), results[i]);
			}
			bool updated = false;
			for (const result &r : results) {
				if (best.val < r.val) {
					best = r;
					updated = true;
				}
			}
			now.pos += min(rest, width * n);
			if (updated) {
				now.records.push_back(to_string(now.d) + " " + best.s);
				log("更新 " + best.s);
			}

			t = elapsed() - t;
			if (t < BATCH_TIME / 2 && width < (uint64_t(1) << 40)) width *= 2;
			else if (t > BATCH_TIME * 2 && width > 1) width /= 2;

			if (elapsed() - last_save >= SAVE_INTERVAL) {
				checkpoint();
				log(phase + " " + to_string(now.pos) + "/" + to_string(end));
			}
		}
		return now.pos >= end;
	};

	checkpoint();

	bool finished = false;
	while (!stop_requested) {
		//素因数場が d 桁以上のものは 10^(max_d-d) 未満
		uint256 limit = 1;
		for (int i = 0; i < max_d - now.d; i++) limit = limit * uint256(10);
		if (now.d >= max_d || !(best.val < limit)) {
			finished = true;
			break;
		}
		if (now.d > 19) {
			checkpoint();
			fail("素因数場が20桁以上の探索には対応していません");
		}

		max_composite_search search(h, now.d);
		string name = "素因数場 " + to_string(now.d) + "桁: ";
		while (now.unit < search.small_units() && !stop_requested) {
			int u = now.unit;
			bool done = run(search.small_size(u), 1, name + "小さい素数の積 " + to_string(u + 1) + "/" + to_string(search.small_units()) + ",",
				[&](uint64_t lo, uint64_t hi, result &r) { search.search_small(u, lo, hi, r); });
			if (done) {
				now.unit++;
				now.pos = 0;
			}
		}
		if (stop_requested) break;

		if (now.pos == 0) now.pos = search.large_begin();
		bool done = run(search.large_end(), 1 << 14, name + "大きい素数",
			[&](uint64_t lo, uint64_t hi, result &r) { search.search_large(lo, hi, r); });
		if (!done) break;

		log(name + "完了");
		now.d++;
		now.unit = 0;
		now.pos = 0;
	}

	checkpoint();
	if (finished) log(best.s.empty() ? "完了．出せる合成数はありません" : "完了．最大は " + best.s);
	else log("中断 (同じ引数で再開できます)．今の最大 " + (best.s.empty() ? string("なし") : best.s));
	return finished ? 0 : 130;
}
