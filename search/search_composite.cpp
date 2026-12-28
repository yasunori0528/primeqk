// 手札から出せる合成数を全探索する (並列化，途中保存，再開に対応)
//
// 使い方: search_composite <手札> [素因数場の桁数の上限] [出力先フォルダ]
//   例: search_composite 23456789TJQ
//   出力先の既定値は work/composite/<手札>_d<桁数>
//
// 出力先フォルダの中身:
//   found.txt       見つけた合成数 ("91=7*13" の形で1行に1つ)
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

#include <csignal>
#include <filesystem>
#include <fstream>
#include <omp.h>
#ifndef _WIN32
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>
#endif

const double SAVE_INTERVAL = 60; //保存の間隔 [秒]
const double BATCH_TIME = 1;     //1バッチの目標時間 [秒]

volatile sig_atomic_t stop_requested = 0;

void on_signal(int) {
	stop_requested = 1;
}

[[noreturn]] void fail(const string &message) {
	cerr << "エラー: " << message << endl;
	exit(1);
}

// ファイルの内容をディスクに書き込ませる
void sync_file(const filesystem::path &path) {
#ifndef _WIN32
	int fd = open(path.c_str(), O_RDONLY);
	if (fd < 0 || fsync(fd) != 0) fail(path.string() + " をディスクに書き込めません");
	close(fd);
#endif
}

struct progress {
	int unit = 0;       //次に調べる search_small の番号
	uint64_t p = 0;     //次に調べる大きい素数
	uint64_t bytes = 0; //found.txt のうち有効な長さ
	uint64_t count = 0; //見つけた個数
	double seconds = 0; //探索にかけた時間の合計
	string best_val = "0", best = "-"; //最大の合成数
};

void save(const filesystem::path &path, const string &key, const progress &s) {
	filesystem::path tmp = path;
	tmp += ".tmp";
	{
		ofstream f(tmp);
		f << "primeqk-composite-1 " << key << "\n"
		  << s.unit << " " << s.p << " " << s.bytes << " " << s.count << " " << s.seconds << "\n"
		  << s.best_val << " " << s.best << "\n";
		f.close();
		if (!f) fail(tmp.string() + " に書き込めません");
	}
	sync_file(tmp);
	filesystem::rename(tmp, path); //書きかけの checkpoint が残らないように置き換える
}

progress load(const filesystem::path &path, const string &key) {
	ifstream f(path);
	string version, k;
	progress s;
	f >> version >> k >> s.unit >> s.p >> s.bytes >> s.count >> s.seconds >> s.best_val >> s.best;
	if (!f || version != "primeqk-composite-1") fail(path.string() + " を読めません");
	if (k != key) fail(path.string() + " は別の条件 (" + k + ") の途中経過です");
	return s;
}

// 並列に調べる1単位の結果
struct chunk_result {
	string text;
	uint64_t count = 0;
	expression best = EXP0;
	string best_str;

	void add(const expression &c, const string &s) {
		text += s;
		text += '\n';
		count++;
		if (best.val < c.val) {
			best = c;
			best_str = s;
		}
	}
};

int main(int argc, char **argv) {
	if (argc < 2 || argc > 4) {
		cerr << "使い方: " << argv[0] << " <手札 (0-9,T,J,Q,K,X)> [素因数場の桁数の上限] [出力先フォルダ]" << endl;
		return 1;
	}

	string cards = argv[1];
	for (char c : cards) if (string("0123456789TJQKX").find(c) == string::npos) fail("手札に使えない文字があります");
	sort(cards.begin(), cards.end(), [](char a, char b) { return char_to_int(a) < char_to_int(b); });
	for (char c : cards) if (count(cards.begin(), cards.end(), c) > 15) fail("同じカードは15枚までです");
	hand h(cards);
	int max_d = h.max_natural().second;
	if (max_d < 3) fail("手札が少なすぎます");

	int d = max_d - 1;
	if (argc > 2) {
		string t = argv[2];
		if (t.empty() || t.size() > 3 || t.find_first_not_of("0123456789") != string::npos) fail("桁数の上限は整数で指定してください");
		d = min(d, stoi(t));
	}
	if (d < 2) fail("桁数の上限は2以上にしてください");
	if (min(d - 1, (max_d - 1) / 2) > 18) fail("手札が多すぎます (桁数の上限を19以下にしてください)");

	string key = cards + "_d" + to_string(d);
	filesystem::path dir = argc > 3 ? filesystem::path(argv[3]) : filesystem::path("work/composite") / key;
	filesystem::path found_path = dir / "found.txt", check_path = dir / "checkpoint.txt";
	filesystem::create_directories(dir);

#ifndef _WIN32
	//同じ出力先への二重起動を防ぐ (終了時に自動で外れる)
	int lock = open((dir / "lock").c_str(), O_CREAT | O_RDWR, 0644);
	if (lock < 0 || flock(lock, LOCK_EX | LOCK_NB) != 0) fail(dir.string() + " は別のプロセスが使用中です");
#endif

	progress now;
	bool resumed = filesystem::exists(check_path);
	if (resumed) {
		now = load(check_path, key);
		if (!filesystem::exists(found_path) || filesystem::file_size(found_path) < now.bytes) fail(found_path.string() + " が途中経過より短いため再開できません");
		filesystem::resize_file(found_path, now.bytes); //保存後に書いた分は調べ直す
	}
	else if (filesystem::exists(found_path) && filesystem::file_size(found_path) > 0) {
		fail(found_path.string() + " があるのに checkpoint.txt がありません．上書きを避けるため中止します");
	}

	signal(SIGINT, on_signal);
	signal(SIGTERM, on_signal);

	cout << "手札 " << cards << " (" << max_d << "桁), 素因数場 " << d << "桁以下, 出力先 " << dir.string() << endl;
	composite_search search(h, d);
	if (!resumed) now.p = search.large_begin();
	else cout << "再開: " << now.count << "個発見済み, small " << now.unit << "/" << search.small_units() << ", p = " << now.p << endl;

	ofstream found(found_path, ios::binary | ios::app);
	if (!found) fail(found_path.string() + " を開けません");

	bigint best_val(now.best_val);
	double base_seconds = now.seconds;
	int64_t t_start = get_time_ns();
	double last_save = 0;
	auto elapsed = [&] { return (get_time_ns() - t_start) / 1e9; };

	auto checkpoint = [&] {
		found.flush();
		if (!found) fail(found_path.string() + " に書き込めません");
		sync_file(found_path);
		now.seconds = base_seconds + elapsed();
		save(check_path, key, now);
		last_save = elapsed();
	};
	auto report = [&](const string &phase) {
		cout << fixed << setprecision(1) << "[" << base_seconds + elapsed() << "s] " << phase << ", " << now.count << "個, 最大 " << now.best << endl;
	};
	//結果は調べた順に書くので，出力はスレッド数や中断の有無によらない
	auto commit = [&](vector<chunk_result> &results) {
		for (chunk_result &r : results) {
			found << r.text;
			now.bytes += r.text.size();
			now.count += r.count;
			if (best_val < r.best.val) {
				best_val = r.best.val;
				now.best_val = int_to_str(best_val);
				now.best = r.best_str;
			}
		}
	};
	auto after_batch = [&](const string &phase) {
		if (elapsed() - last_save < SAVE_INTERVAL) return;
		checkpoint();
		report(phase);
	};

	checkpoint();

	int threads = omp_get_max_threads();
	while (now.unit < search.small_units() && !stop_requested) {
		int n = min(threads, search.small_units() - now.unit);
		vector<chunk_result> results(n);
#pragma omp parallel for schedule(dynamic, 1)
		for (int i = 0; i < n; i++) {
			search.search_small(now.unit + i, [&](const expression &c, const string &s) { results[i].add(c, s); });
		}
		commit(results);
		now.unit += n;
		after_batch("small " + to_string(now.unit) + "/" + to_string(search.small_units()));
	}

	uint64_t width = 64; //1単位で調べる p の範囲．1バッチが BATCH_TIME 程度になるように調整する
	while (now.p < search.large_end() && !stop_requested) {
		double t = elapsed();
		uint64_t rest = search.large_end() - now.p;
		int n = min<uint64_t>(threads * 16, (rest + width - 1) / width);
		vector<chunk_result> results(n);
#pragma omp parallel for schedule(dynamic, 1)
		for (int i = 0; i < n; i++) {
			uint64_t lo = now.p + width * i;
			uint64_t hi = lo + min(width, search.large_end() - lo);
			search.search_large(lo, hi, [&](const expression &c, const string &s) { results[i].add(c, s); });
		}
		commit(results);
		now.p += min(rest, width * n);

		t = elapsed() - t;
		if (t < BATCH_TIME / 2 && width < (uint64_t(1) << 40)) width *= 2;
		else if (t > BATCH_TIME * 2 && width > 2) width /= 2;

		after_batch("p = " + to_string(now.p) + "/" + to_string(search.large_end()));
	}

	checkpoint();
	bool finished = now.unit >= search.small_units() && now.p >= search.large_end();
	report(finished ? "完了" : "中断 (同じ引数で再開できます)");
	return finished ? 0 : 130;
}
