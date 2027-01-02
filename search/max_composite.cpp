// 手札から出せる最大の合成数を探す (並列化，途中保存，再開に対応)
//
// 使い方: max_composite [--gpu[=番号]] [手札] [出力先フォルダ]
//   手札の既定値は山札全体 (1~K 各4枚とジョーカー2枚)．"deck" でも指定できる
//   出力先の既定値は work/max_composite/<手札>
//   --gpu : 葉の判定を GPU で行う (CMake の PRIMEQK_CUDA を ON にしてビルドしたときだけ使える)．番号は GPU の番号 (既定値 0)
//
// 素因数場の桁数 d を小さい順に調べる．d が大きいほど合成数の桁数の上限が下がるので，
// 上限が見つかった最大値以下になれば，それが全体での最大だと確定して終わる．
//
// 出力先フォルダの中身:
//   best.txt        最大値の更新履歴 (最後の行が今の最大．1行に「d 合成数」)
//   checkpoint.txt  途中経過
//   digits.txt      素因数場の桁数ごとの開始・終了時刻，探索時間，進捗 (表示用．形式は digit_record を参照)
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

const double CHUNK_TIME = 0.5; //1スレッドが一度に調べる時間の目安 [秒]

struct progress {
	int d = 2;              //調べている素因数場の桁数 (d-1 桁以下は完了)
	int unit = 0;           //search_small の番号．small_units() 以上なら search_large を調べている
	uint64_t pos = 0;       //unit の中，または大きい素数の，次に調べる位置
	bool old = false;       //pos が以前の形式 (small_position で直す)
	int version = 3;        //読んだ checkpoint.txt の形式
	double seconds = 0;     //探索にかけた時間の合計
	vector<string> records; //更新履歴 ("d 合成数")
};

// 素因数場の桁数ごとの記録．digits.txt の1行に，この順に書く
struct digit_record {
	int d;
	int64_t start = 0, end = 0;           //開始・終了時刻 (UNIX時間．0 は不明または未完了)
	double start_sec = -1, end_sec = -1;  //そのときの探索時間の合計 (-1 は不明または未完了)
	double estimate = 0;                  //この桁の探索時間の見積もり [秒] (0 は未計算)
	double done = 0;                      //進捗 (0~1)
};

void save_digits(const filesystem::path &dir, const vector<digit_record> &digits) {
	ostringstream f;
	f << fixed;
	for (const digit_record &r : digits) {
		f << r.d << " " << r.start << " " << r.end << setprecision(1) << " " << r.start_sec << " " << r.end_sec << " " << r.estimate
		  << setprecision(6) << " " << r.done << "\n";
	}
	replace_file(dir / "digits.txt", f.str());
}

vector<digit_record> load_digits(const filesystem::path &dir) {
	ifstream f(dir / "digits.txt");
	vector<digit_record> digits;
	digit_record r;
	while (f >> r.d >> r.start >> r.end >> r.start_sec >> r.end_sec >> r.estimate >> r.done) digits.push_back(r);
	return digits;
}

// GPU を使うとき，見積もりは経過時間で測る (CPU 時間には GPU の時間が入らないので)
bool wall_time_estimate = false;

// 実行中のスレッドが使ったCPU時間 [秒]
double thread_seconds() {
#ifdef _WIN32
	return omp_get_wtime();
#else
	if (wall_time_estimate) return omp_get_wtime();
	timespec t;
	clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t);
	return t.tv_sec + t.tv_nsec / 1e9;
#endif
}

// 桁数 d の探索全体の計算量の見積もり．全体を細かい区間に分け，それぞれの一部だけを実際に調べて時間を測る
class work_estimate {
	struct section {
		int unit;
		uint64_t lo, hi, width;
		double sum = 0; //位置1つあたりの時間の合計
		int n = 0;      //調べた回数
		double cost() const { return n == 0 ? 0 : sum / n * (hi - lo); }
	};
	vector<section> sections;

public:
	bool ready = false;

	void calc(const max_composite_search &search, int d, const result &best) {
		const double TIME_LIMIT = 30;
		const int SPLIT = 16;
		sections.clear();
		for (int u = 0; u < search.small_units(); u++) {
			uint64_t size = search.small_size(u), width = search.small_width(u);
			if (size == 0) continue;
			uint64_t n = min<uint64_t>(SPLIT, (size - 1) / width + 1);
			for (uint64_t i = 0; i < n; i++) {
				uint64_t lo = size / n * i, hi = i + 1 == n ? size : size / n * (i + 1);
				sections.push_back({u, lo, hi, min(width, hi - lo)});
			}
		}
		for (uint64_t p = search.large_begin(); p < search.large_end(); p *= 10) {
			for (auto [a, b] : {pair(1, 2), pair(2, 5), pair(5, 10)}) {
				sections.push_back({search.small_units(), p * a, p * b, min<uint64_t>(1 << 22, p * (b - a))});
			}
		}

		//どの区間も1回は調べ，時間が余れば繰り返す
		double begin = omp_get_wtime();
		mt19937_64 rnd(d);
		int size = sections.size();
		for (int round = 0; round < 100 && !stop_requested && (round == 0 || omp_get_wtime() - begin < TIME_LIMIT); round++) {
			vector<uint64_t> pos(size);
			vector<double> t(size, -1);
			for (int i = 0; i < size; i++) pos[i] = sections[i].lo + rnd() % (sections[i].hi - sections[i].lo - sections[i].width + 1);
#pragma omp parallel for schedule(dynamic, 1)
			for (int i = 0; i < size; i++) {
				if (stop_requested || (round > 0 && omp_get_wtime() - begin > TIME_LIMIT)) continue;
				const section &s = sections[i];
				bool small = s.unit < search.small_units();
				//大きい素数は1個あたりの時間の差が激しいので，測るのに十分な時間になるまで幅を広げる
				for (uint64_t w = small ? s.width : min<uint64_t>(1 << 8, s.width);; w = min(w * 4, s.width)) {
					result r = best;
					double start = thread_seconds();
					if (small) search.search_small(s.unit, pos[i], pos[i] + w, r);
					else search.search_large(pos[i], pos[i] + w, r);
					double used = thread_seconds() - start;
					t[i] = used / w;
					if (used > 0.1 || w == s.width || stop_requested) break;
				}
			}
			for (int i = 0; i < size; i++) if (t[i] >= 0) {
				sections[i].sum += t[i];
				sections[i].n++;
			}
		}
		ready = !stop_requested;
	}

	// 全体の計算量 [秒] (1スレッドあたり)
	double total() const {
		double r = 0;
		for (const section &s : sections) r += s.cost();
		return r;
	}

	// (unit, pos) より前の計算量の割合
	double done(int unit, uint64_t pos) const {
		double r = 0;
		for (const section &s : sections) {
			if (s.unit < unit || (s.unit == unit && s.hi <= pos)) r += s.cost();
			else if (s.unit == unit && s.lo < pos) r += s.cost() * (double(pos - s.lo) / (s.hi - s.lo));
		}
		double t = total();
		return t > 0 ? r / t : 0;
	}
};

void save(const filesystem::path &dir, const string &key, const progress &s) {
	string history;
	for (const string &r : s.records) history += r + "\n";
	replace_file(dir / "best.txt", history);

	ostringstream f;
	f << fixed << setprecision(1) << "primeqk-max-composite-" << (s.old ? 1 : 3) << " " << key << "\n"
	  << s.d << " " << s.unit << " " << s.pos << " " << s.seconds << " " << s.records.size() << "\n" << history;
	replace_file(dir / "checkpoint.txt", f.str());
}

progress load(const filesystem::path &path, const string &key) {
	ifstream f(path);
	string version, k;
	progress s;
	size_t n = 0;
	f >> version >> k >> s.d >> s.unit >> s.pos >> s.seconds >> n;
	const string prefix = "primeqk-max-composite-";
	s.version = version.rfind(prefix, 0) == 0 ? atoi(version.c_str() + prefix.size()) : 0;
	s.old = s.version == 1;
	if (!f || s.version < 1 || s.version > 3) fail(path.string() + " を読めません");
	//形式2以前は，素因数場18桁以上の位置の意味が今と違う (16桁と17桁は同じ)
	if (s.version <= 2 && s.d >= 18 && (s.unit > 0 || s.pos > 0)) fail(path.string() + " は以前のプログラムの素因数場 " + to_string(s.d) + "桁の途中経過で，続きから再開できません");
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
	vector<string> args;
	int gpu_device = -1;
	for (int i = 1; i < argc; i++) {
		string a = argv[i];
		if (a == "--gpu") gpu_device = 0;
		else if (a.rfind("--gpu=", 0) == 0) gpu_device = atoi(a.c_str() + 6);
		else args.push_back(a);
	}
	if (args.size() > 2 || (!args.empty() && args[0].rfind("--", 0) == 0)) {
		cerr << "使い方: " << argv[0] << " [--gpu[=番号]] [手札 (0-9,T,J,Q,K,X) または deck] [出力先フォルダ]" << endl;
		return 1;
	}

	unique_ptr<max_composite_engine> gpu;
	if (gpu_device >= 0) {
#ifdef PRIMEQK_CUDA
		string error;
		gpu.reset(create_max_composite_gpu_engine(gpu_device, error));
		if (!gpu) fail("GPU を使えません: " + error);
		wall_time_estimate = true;
#else
		fail("--gpu を使うには，CMake の PRIMEQK_CUDA を ON にしてビルドしてください");
#endif
	}

	bool is_deck = args.empty() || args[0] == "deck";
	string cards = normalize_hand(is_deck ? DECK : args[0]);
	hand h(cards);
	int max_d = h.max_natural().second;
	if (max_d < 3) fail("手札が少なすぎます");
	if (max_d > 73) fail("手札が多すぎます (73桁まで)");

	filesystem::path dir = args.size() > 1 ? filesystem::path(args[1]) : filesystem::path("work/max_composite") / (is_deck ? "deck" : cards);
	filesystem::create_directories(dir);
	lock_directory(dir);

	progress now;
	bool resumed = filesystem::exists(dir / "checkpoint.txt");
	if (resumed) now = load(dir / "checkpoint.txt", cards);

	result best;
	if (!now.records.empty()) {
		string s = now.records.back();
		best.s = s.substr(s.find(' ') + 1);
		best.val = fixed_decimal::from_str(best.s.substr(0, best.s.find('=')));
	}

	signal(SIGINT, on_signal);
	signal(SIGTERM, on_signal);

	cout << "手札 " << cards << " (" << max_d << "桁), 出力先 " << dir.string() << (gpu ? ", " + gpu->name() : string()) << endl;
	if (resumed) cout << "再開: 素因数場 " << now.d << "桁, 最大 " << (best.s.empty() ? "なし" : best.s) << endl;

	vector<digit_record> digits = load_digits(dir);
	work_estimate estimate;

	double base_seconds = now.seconds;
	int64_t t_start = get_time_ns();
	auto elapsed = [&] { return (get_time_ns() - t_start) / 1e9; };
	double last_save = 0;
	auto checkpoint = [&] {
		now.seconds = base_seconds + elapsed();
		if (!digits.empty() && digits.back().d == now.d && estimate.ready) digits.back().done = estimate.done(now.unit, now.pos);
		save_digits(dir, digits);
		save(dir, cards, now);
		last_save = elapsed();
	};
	auto log = [&](const string &message) {
		cout << "[" << format_time(base_seconds + elapsed()) << "] " << message << endl;
	};

	int threads = omp_get_max_threads();

	// [now.pos, end) を f(lo, hi, best) で並列に調べる．止めるように言われたら途中で戻る
	// 1回が CHUNK_TIME 程度になるように width を [min_width, max_width] で調整しながら前から順に取り，SAVE_INTERVAL を過ぎたら新しく取るのをやめる (取った分は最後まで調べる)
	// 区切りごとに全スレッドの待ち合わせで無駄が出るので，保存するときだけ区切る
	auto run = [&](const max_composite_search &search, uint64_t end, uint64_t width, uint64_t min_width, uint64_t max_width, const string &phase, auto f) {
		while (now.pos < end && !stop_requested) {
			double t = elapsed();
			uint64_t next = now.pos;
			vector<pair<result, uint64_t>> results(threads, {best, 0}); //スレッドごとの最大と，その位置
#pragma omp parallel num_threads(threads)
			{
				auto &[r, r_pos] = results[omp_get_thread_num()];
				while (!stop_requested && elapsed() - t < SAVE_INTERVAL) {
					uint64_t lo, hi;
#pragma omp critical(take_range)
					{
						lo = next;
						hi = lo + min(width, end - lo);
						next = hi;
					}
					if (lo >= hi) break;
					fixed_decimal before = r.val;
					double start = elapsed();
					f(lo, hi, r);
					double used = elapsed() - start;
#pragma omp critical(take_range)
					{
						if (used > CHUNK_TIME * 2 && width > min_width) width = max(min_width, min(width, (hi - lo) / 2));
						else if (used < CHUNK_TIME / 2 && hi - lo == width) width = min(width * 2, max_width);
					}
					if (before < r.val) r_pos = lo;
				}
			}
			bool updated = false;
			uint64_t best_pos = 0;
			for (const auto &[r, r_pos] : results) {
				//同じ値なら，前の位置で見つかった方を選ぶ
				if (best.val < r.val || (updated && !(r.val < best.val) && r_pos < best_pos)) {
					best = r;
					best_pos = r_pos;
					updated = true;
				}
			}
			now.pos = next;
			if (updated) {
				now.records.push_back(to_string(now.d) + " " + best.s);
				log("更新 " + best.s);
			}

			if (elapsed() - last_save >= SAVE_INTERVAL) {
				checkpoint();
				//すぐ終わる桁では見積もらない
				if (!estimate.ready && !stop_requested) {
					estimate.calc(search, now.d, best);
					if (estimate.ready) {
						digits.back().estimate = estimate.total() / threads;
						checkpoint();
						log("素因数場 " + to_string(now.d) + "桁の見積もり: " + format_time(digits.back().estimate));
					}
				}
				log(phase + " " + to_string(now.pos) + "/" + to_string(end));
			}
		}
		return now.pos >= end;
	};

	checkpoint();

	bool finished = false;
	while (!stop_requested) {
		//素因数場が d 桁以上のものは 10^(max_d-d) 未満
		fixed_decimal limit = 1;
		for (int i = 0; i < max_d - now.d; i++) limit = limit * fixed_decimal(10);
		if (now.d >= max_d || !(best.val < limit)) {
			finished = true;
			break;
		}
		if (now.d > 21) {
			checkpoint();
			fail("素因数場が22桁以上の探索には対応していません");
		}

		if (digits.empty() || digits.back().d != now.d) {
			digit_record r{now.d};
			if (now.unit == 0 && now.pos == 0) { //途中からなら開始時刻は不明
				r.start = time(nullptr);
				r.start_sec = base_seconds + elapsed();
			}
			digits.push_back(r);
		}
		estimate.ready = false;

		//この桁を始めたときの最大 (前の桁までの最大)．表と unit をこれで絞るので，途中で再開しても同じ値を使う
		fixed_decimal start_best;
		for (const string &r : now.records) {
			if (stoi(r.substr(0, r.find(' '))) >= now.d) break;
			string c = r.substr(r.find(' ') + 1);
			start_best = fixed_decimal::from_str(c.substr(0, c.find('=')));
		}
		max_composite_search search(h, now.d, 3e7, start_best);
		if (!search.large_complete()) {
			checkpoint();
			fail("素因数場 " + to_string(now.d) + "桁では20桁以上の素数が必要になり，対応していません");
		}
		log("素因数場 " + to_string(now.d) + "桁の表: " + search.summary());
		if (gpu) search.use_engine(gpu.get());
		if (now.old) {
			if (now.unit < search.small_units()) now.pos = search.small_position(now.unit, now.pos);
			now.old = false;
		}
		string name = "素因数場 " + to_string(now.d) + "桁: ";
		while (now.unit < search.small_units() && !stop_requested) {
			int u = now.unit;
			bool done = run(search, search.small_size(u), search.small_width(u), search.small_min_width(u), search.small_width(u), name + "小さい素数の積 " + to_string(u + 1) + "/" + to_string(search.small_units()) + ",",
				[&](uint64_t lo, uint64_t hi, result &r) { search.search_small(u, lo, hi, r); });
			if (done) {
				now.unit++;
				now.pos = 0;
			}
		}
		if (stop_requested) break;

		if (now.pos == 0) now.pos = search.large_begin();
		//GPU では1回を長くして，呼び出しの手間を減らす
		bool done = run(search, search.large_end(), 1 << 8, 1, gpu ? uint64_t(1) << 30 : 1 << 22, name + "大きい素数",
			[&](uint64_t lo, uint64_t hi, result &r) { search.search_large(lo, hi, r); });
		if (!done) break;

		log(name + "完了");
		digits.back().end = time(nullptr);
		digits.back().end_sec = base_seconds + elapsed();
		digits.back().done = 1;
		now.d++;
		now.unit = 0;
		now.pos = 0;
		checkpoint();
	}

	checkpoint();
	if (finished) log(best.s.empty() ? "完了．出せる合成数はありません" : "完了．最大は " + best.s);
	else log("中断 (同じ引数で再開できます)．今の最大 " + (best.s.empty() ? string("なし") : best.s));
	return finished ? 0 : 130;
}
