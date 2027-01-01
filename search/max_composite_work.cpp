// 素因数場の桁数ごとに，max_composite が調べる組み合わせ (葉) の数を，合成数の値ごとに見積もる
// publish_progress.py は，今の桁の速さ (葉1つあたりの時間) とこの見積もりから，今後の桁の探索時間を予想する
//
// 使い方: max_composite_work [手札] [出力先フォルダ]
//   手札と出力先の既定値は max_composite と同じ．出力先に work_model.txt を書く
//   手札だけで決まるので，1回作れば探索の途中で最大が変わっても作り直さなくてよい (山札全体では16スレッドで約1分半)
//
// 葉は，素因数場が d 桁の積 (単独で出せる素数の冪の多重集合) のうち，値が [今の最大, 10^(手札の桁数-d)) にあるもの．
// max_composite の探索時間は葉の数にほぼ比例する (山札全体の13〜15桁では，葉1つあたりの時間の差が5%以内)．
// - 篩で求める範囲 (d/2 桁以下の素数．10^10 未満) の素数は，単独で出せる冪 p^a を指数の書き方ごとにすべて数える
// - それより大きい素数 (大きい素数の部分で1つだけ使う) は，素数の密度と，無作為に選んだ素数のうち出せるものの割合から数える
// - 積の数は多重集合の母関数 (Euler 変換) で求める．積の中ではカードの枚数の制限をかけないので，少し多めになる
//   (山札全体で，表の項目数は13〜16桁で実際の値と有効数字2桁で一致し，11桁の search_small の葉の数は 6.89e9 個 (実際は 6.9e9 個))
// 値は log10 を BPD 等分したビンごとに数える．素因数場は MAX_MODEL_DIGITS 桁まで．
//
// work_model.txt の形式:
//   primeqk-max-composite-work-1 <手札>
//   <BPD>
//   <d> <最初のビン> <ビンの数> <個数> ...   (素因数場の桁数 d ごとに1行．ビン b は log10(値) が [b/BPD, (b+1)/BPD))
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

#include "common.h"

const int BPD = 20;               //log10 の1あたりのビンの数
const int MAX_MODEL_DIGITS = 21;  //見積もる素因数場の桁数の上限 (d/2 桁以下の素数が 10^10 未満で足りる範囲)
const int MAX_SIEVE_DIGITS = 10;  //篩で求める素数の桁数の上限
const int MAX_PRIME_DIGITS = 19;  //数える素数の桁数の上限 (64bit で素数判定できる範囲)
const int SAMPLES = 20000;        //出せる割合を求めるのに使う素数の数 (桁数ごと)

using hist = vector<double>; //ビンごとの個数

// x と y の積の値のビン．ビンの中で値が一様なら，和は2つのビンに半分ずつ入る
void add_product(hist &out, const hist &x, const hist &y) {
	int n = out.size();
	for (int a = 0; a < n; a++) {
		if (x[a] == 0) continue;
		double h = x[a] * 0.5;
		for (int b = 0; a + b + 1 < n; b++) {
			out[a + b] += h * y[b];
			out[a + b + 1] += h * y[b];
		}
	}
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
	if (max_d > 73) fail("手札が多すぎます (73桁まで)");
	filesystem::path dir = argc > 2 ? filesystem::path(argv[2]) : filesystem::path("work/max_composite") / (is_deck ? "deck" : cards);
	filesystem::create_directories(dir);

	int last_d = min(MAX_MODEL_DIGITS, max_d - 1);
	//d/2 桁以下の j 桁の素数を使う合成数は，10^(j-1) 以上 10^(max_d-d) 未満 (d >= 2j) なので，3j <= max_d のものだけ要る
	int sieve_digits = min({MAX_SIEVE_DIGITS, last_d / 2, max_d / 3});
	int large_digits = min(MAX_PRIME_DIGITS, last_d - 1);
	int nb = (max_d + 1) * BPD;
	auto bin = [&](double lv) { return min(nb - 1, int(lv * BPD)); };
	vector<vector<expression>> exp_list = calc_exp_list(max_d * 4);
	double t0 = omp_get_wtime();
	cout << "手札 " << cards << " (" << max_d << "桁), 素因数場 " << last_d << "桁まで, 出力先 " << dir.string() << endl;

	// 素数の冪 p^a の数 (p の桁数 j，素因数場の桁数 k ごと)．one は a = 1，power は a >= 2
	vector<vector<hist>> one(large_digits + 1, vector<hist>(last_d + 1, hist(nb)));
	vector<vector<hist>> power = one;
	// Euler 変換に使う和 sum_m (1/m) [同じ項 m 個: 素因数場 m*k 桁，値 v^m] (篩で求める素数の分)
	vector<vector<hist>> sums(sieve_digits + 1, vector<hist>(last_d + 1, hist(nb)));

	// 1. 篩で求める素数 (10^sieve_digits 未満)
	{
		uint64_t end = 1;
		for (int i = 0; i < sieve_digits; i++) end *= 10;
		vector<uint32_t> small;
		{
			uint64_t r = sqrtl(end) + 1;
			vector<char> c(r + 1);
			for (uint64_t i = 3; i <= r; i += 2) {
				if (c[i]) continue;
				small.push_back(i);
				for (uint64_t k = i * i; k <= r; k += 2 * i) c[k] = 1;
			}
		}
		const uint64_t SEG = 1 << 24;
		uint64_t segments = (end + SEG - 1) / SEG;
		int threads = omp_get_max_threads();
		vector<vector<hist>> zero(sieve_digits + 1, vector<hist>(last_d + 1, hist(nb)));
		vector<vector<vector<hist>>> l_one(threads, zero), l_power(threads, zero), l_sums(threads, zero);
#pragma omp parallel num_threads(threads)
		{
			int th = omp_get_thread_num();
			hand g = h;
			vector<char> composite(SEG / 2);
			auto add_sums = [&](int j, int k, double lv) {
				for (int m = 1; m * k <= last_d && m * lv < max_d; m++) l_sums[th][j][m * k][bin(m * lv)] += 1.0 / m;
			};
			auto add_prime = [&](uint64_t p) {
				string s = to_string(p);
				int j = s.size();
				if (!g.pqkable(s)) return;
				double lp = log10((double)p);
				l_one[th][j][j][bin(lp)] += 1;
				add_sums(j, j, lp);
				for (int a = 2; a < int(exp_list.size()) && a * lp < max_d; a++) {
					for (const expression &e : exp_list[a]) {
						int k = j + e.d;
						if (k > last_d || !g.pqkable(s + "^" + e.s)) continue;
						l_power[th][j][k][bin(a * lp)] += 1;
						add_sums(j, k, a * lp);
					}
				}
			};
#pragma omp for schedule(dynamic, 1)
			for (uint64_t seg = 0; seg < segments; seg++) {
				//composite[i] : lo + 2i + 1
				uint64_t lo = seg * SEG, hi = min(end, lo + SEG);
				fill(composite.begin(), composite.end(), 0);
				for (uint32_t q : small) {
					uint64_t q2 = uint64_t(q) * q;
					if (q2 >= hi) break;
					uint64_t st = max(q2, (lo + q - 1) / q * q);
					if (st % 2 == 0) st += q;
					for (uint64_t x = st; x < hi; x += 2 * q) composite[(x - lo) / 2] = 1;
				}
				if (seg == 0) {
					composite[0] = 1; //1 は素数でない
					if (end > 2) add_prime(2);
				}
				for (uint64_t i = 0; lo + 2 * i + 1 < hi; i++) if (!composite[i]) add_prime(lo + 2 * i + 1);
			}
		}
		for (int th = 0; th < threads; th++) {
			for (int j = 0; j <= sieve_digits; j++) {
				for (int k = 0; k <= last_d; k++) {
					for (int b = 0; b < nb; b++) {
						one[j][k][b] += l_one[th][j][k][b];
						power[j][k][b] += l_power[th][j][k][b];
						sums[j][k][b] += l_sums[th][j][k][b];
					}
				}
			}
		}
		cout << "篩: 10^" << sieve_digits << " 未満 (" << fixed << setprecision(1) << omp_get_wtime() - t0 << "秒)" << endl;
	}

	// 2. それより大きい素数: 出せる割合を標本から求め，素数の密度 1/ln(p) で数える
	{
		mt19937_64 rnd(1);
		hand g = h;
		for (int j = sieve_digits + 1; j <= large_digits; j++) {
			uint64_t lo = 1;
			for (int i = 0; i < j - 1; i++) lo *= 10;
			vector<string> sample;
			while (sample.size() < SAMPLES) {
				uint64_t p = lo + rnd() % (9 * lo);
				if (is_prime_64(p)) sample.push_back(to_string(p));
			}
			for (int a = 1; a < int(exp_list.size()) && a * (j - 1) < max_d; a++) {
				vector<expression> es = a == 1 ? vector<expression>{expression(1, "", 0)} : exp_list[a];
				for (const expression &e : es) {
					int k = j + e.d;
					if (k > last_d) continue;
					int ok = 0;
					for (const string &s : sample) ok += g.pqkable(a == 1 ? s : s + "^" + e.s);
					if (ok == 0) continue;
					double rate = double(ok) / SAMPLES;
					hist &out = (a == 1 ? one : power)[j][k];
					const int STEPS = 4000; //log10(p) の1あたり
					for (int s = 0; s < STEPS; s++) {
						double l0 = j - 1 + double(s) / STEPS, l1 = j - 1 + double(s + 1) / STEPS, lm = (l0 + l1) / 2;
						if (a * lm >= max_d) break;
						out[bin(a * lm)] += (pow(10, l1) - pow(10, l0)) / (lm * log(10)) * rate;
					}
				}
			}
		}
	}

	// 3. 素因数場の桁数 d ごとに，d/2 桁以下の素数の冪の積と，それに大きい素数の冪を1つ掛けたものを数える
	map<int, vector<hist>> products; //products[J][n] : J 桁以下の素数の冪の多重集合で，素因数場が n 桁のもの
	auto small_products = [&](int J) -> const vector<hist> & {
		if (products.count(J)) return products[J];
		vector<hist> g(last_d + 1, hist(nb)), f(last_d + 1, hist(nb));
		//sieve_digits より大きい素数は，d/2 桁以下でも合成数が 10^(max_d-d) 未満に収まらないので使わない (sieve_digits の計算を参照)
		for (int j = 1; j <= min(J, sieve_digits); j++) for (int n = 1; n <= last_d; n++) for (int b = 0; b < nb; b++) g[n][b] += sums[j][n][b];
		//n f_n = sum_{k=1}^{n} k g_k f_{n-k}
		f[0][0] = 1;
		for (int n = 1; n <= last_d; n++) {
			hist acc(nb);
			for (int k = 1; k <= n; k++) {
				hist x = g[k];
				for (double &v : x) v *= k;
				if (k == n) for (int b = 0; b < nb; b++) acc[b] += x[b];
				else add_product(acc, x, f[n - k]);
			}
			for (int b = 0; b < nb; b++) f[n][b] = acc[b] / n;
		}
		return products[J] = f;
	};
	ostringstream text;
	text << "primeqk-max-composite-work-1 " << cards << "\n" << BPD << "\n";
	vector<hist> leaves(last_d + 1);
	for (int d = 2; d <= last_d; d++) {
		const vector<hist> &f = small_products(d / 2);
		hist r = f[d];
		for (int j = d / 2 + 1; j <= min(large_digits, d - 1); j++) {
			for (int k = j; k <= d; k++) {
				int rest = d - k;
				if (rest == 0) { //素数だけのものは合成数でない
					for (int b = 0; b < nb; b++) r[b] += power[j][k][b];
					continue;
				}
				add_product(r, one[j][k], f[rest]);
				add_product(r, power[j][k], f[rest]);
			}
		}
		int first = 0, end = nb;
		while (first < end && r[first] <= 0) first++;
		while (end > first && r[end - 1] <= 0) end--;
		text << d << " " << first << " " << end - first;
		text << setprecision(6) << defaultfloat;
		for (int b = first; b < end; b++) text << " " << r[b];
		text << "\n";
		leaves[d] = r;
	}
	replace_file(dir / "work_model.txt", text.str());

	// 今の最大 (best.txt の最後の行) での，桁ごとの葉の数
	double best_log = 0;
	{
		ifstream f(dir / "best.txt");
		string line, last;
		while (getline(f, line)) if (!line.empty()) last = line;
		if (!last.empty()) {
			string v = last.substr(last.find(' ') + 1);
			v = v.substr(0, v.find('='));
			best_log = v.size() - 1 + log10(stod("0." + v.substr(0, 15)) * 10);
		}
	}
	cout << "今の最大 10^" << fixed << setprecision(2) << best_log << " より大きいものの数 (見積もり):" << endl;
	for (int d = 2; d <= last_d; d++) {
		double s = 0;
		for (int b = 0; b < nb; b++) {
			double ov = min(double(b + 1) / BPD, double(max_d - d)) - max(double(b) / BPD, best_log);
			if (ov > 0) s += leaves[d][b] * ov * BPD;
		}
		cout << "  素因数場 " << setw(2) << d << "桁: " << scientific << setprecision(3) << s << fixed << endl;
	}
	cout << "完了 (" << setprecision(1) << omp_get_wtime() - t0 << "秒)" << endl;
}
