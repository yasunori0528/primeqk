// 長時間の探索プログラムに共通の処理 (停止要求，安全なファイル保存，二重起動の防止)
// core/ のヘッダーをすべて include したあとに include する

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

// 一時ファイルに書いてから置き換える (書きかけのファイルが残らないようにする)
void replace_file(const filesystem::path &path, const string &text) {
	filesystem::path tmp = path;
	tmp += ".tmp";
	{
		ofstream f(tmp);
		f << text;
		f.close();
		if (!f) fail(tmp.string() + " に書き込めません");
	}
	sync_file(tmp);
	filesystem::rename(tmp, path);
}

// 同じ出力先への二重起動を防ぐ (終了時に自動で外れる)
void lock_directory(const filesystem::path &dir) {
#ifndef _WIN32
	int lock = open((dir / "lock").c_str(), O_CREAT | O_RDWR, 0644);
	if (lock < 0 || flock(lock, LOCK_EX | LOCK_NB) != 0) fail(dir.string() + " は別のプロセスが使用中です");
#endif
}

// 手札の文字列を確認し，カードの順に並べる
string normalize_hand(string cards) {
	for (char c : cards) if (string("0123456789TJQKX").find(c) == string::npos) fail("手札に使えない文字があります");
	sort(cards.begin(), cards.end(), [](char a, char b) { return char_to_int(a) < char_to_int(b); });
	for (char c : cards) if (count(cards.begin(), cards.end(), c) > 15) fail("同じカードは15枚までです");
	return cards;
}
