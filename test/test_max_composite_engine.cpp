// max_composite_search の葉の判定をエンジン (max_composite_engine.h) で行ったときに，CPU で調べたときと結果が同じかを確かめるテスト
// 使い方: test_max_composite_engine [シード] [手札の数] [gpu]   (不一致があれば終了コード 1)
//   gpu を付けると GPU のエンジン (PRIMEQK_CUDA でビルドしたとき) を，付けなければ CPU のエンジンを使う
//
// 1. ランダムな小さい手札 (test_max_composite と同じ作り方)．すべての d で，範囲をランダムに区切って比べる
// 2. 山札から40〜54枚を選んだ手札．合成数が30桁以上になり，下位18桁と上位12桁の前判定が働く
// 3. 山札全体の素因数場9〜11桁．最大を低く固定し，区間ごとに見つかる最大 (文字列まで) を比べる．大きい素数は区間を抜き出す
#include "../core/head.h"

mt19937 engine(1);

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

using result = max_composite_search::result;

int bad = 0;
int64_t compared = 0, updated = 0; //比べた区間の数と，そのうち最大が更新された区間の数 (テストが意味のある比較をしているかの目安)

void check(const string &what, const result &x, const result &y) {
	if (x.val.to_str() == y.val.to_str() && x.s == y.s) return;
	if (bad++ < 10) cout << "不一致 " << what << ": cpu=" << x.s << " engine=" << y.s << endl;
}

// search (エンジンなし) と es (エンジンあり) で，unit ごとに範囲を区切って比べる．大きい素数は [lo, hi) の区間 large を調べる
// keep : 小さい素数の積の区間のうち，調べる割合
void compare(const string &name, const max_composite_search &search, const max_composite_search &es, const result &start, mt19937 &rnd, int cuts, const vector<pair<uint64_t, uint64_t>> &large, double keep = 1) {
	vector<tuple<int, uint64_t, uint64_t>> jobs;
	for (int u = 0; u < search.small_units(); u++) {
		uint64_t size = search.small_size(u);
		vector<uint64_t> cut = {0, size};
		for (int j = 0; j < cuts; j++) cut.push_back(rnd() % (size + 1));
		sort(cut.begin(), cut.end());
		for (size_t j = 0; j + 1 < cut.size(); j++) {
			if (cut[j] < cut[j + 1] && rnd() % 1000000 < keep * 1000000) jobs.push_back({u, cut[j], cut[j + 1]});
		}
	}
	for (auto [lo, hi] : large) jobs.push_back({-1, lo, hi});
#pragma omp parallel for schedule(dynamic, 1)
	for (size_t i = 0; i < jobs.size(); i++) {
		auto [u, lo, hi] = jobs[i];
		result x = start, y = start;
		if (u >= 0) {
			search.search_small(u, lo, hi, x);
			es.search_small(u, lo, hi, y);
		} else {
			search.search_large(lo, hi, x);
			es.search_large(lo, hi, y);
		}
#pragma omp critical(check)
		{
			check(name + (u >= 0 ? " unit " + to_string(u) : string(" large")) + " [" + to_string(lo) + ", " + to_string(hi) + ")", x, y);
			compared++;
			if (x.s != start.s) updated++;
		}
	}
}

int main(int argc, char **argv) {
	mt19937 rnd(argc > 1 ? atoi(argv[1]) : 1);
	int n = argc > 2 ? atoi(argv[2]) : 100;
	bool use_gpu = argc > 3 && string(argv[3]) == "gpu";

	auto make_engine = [&]() -> max_composite_engine * {
		if (!use_gpu) return new max_composite_cpu_engine();
#ifdef PRIMEQK_CUDA
		string error;
		max_composite_engine *e = create_max_composite_gpu_engine(0, error);
		if (!e) {
			cout << "GPU のエンジンを使えません: " << error << endl;
			exit(2);
		}
		return e;
#else
		cout << "GPU のエンジンを使うには，PRIMEQK_CUDA を ON にしてビルドしてください" << endl;
		exit(2);
#endif
	};
	unique_ptr<max_composite_engine> eng(make_engine());
	cout << "エンジン: " << eng->name() << endl;

	//1. ランダムな小さい手札
	int checked = 0;
	for (int t = 0; t < n; t++) {
		int max_digit = rnd() % 11 + 3;
		string cards = rnd() % 2 ? "0123456789TJQKX" : "1234567892357111JX";
		string hs;
		while (true) {
			hs.push_back(cards[rnd() % cards.size()]);
			if (hand(hs).max_natural().second > max_digit) break;
		}
		hs.pop_back();
		int digit = hand(hs).max_natural().second;
		if (digit < 3) continue;
		result best;
		for (int d = 2; d < digit; d++) {
			int small_digits = d / 2 + rnd() % (min(d - 1, max(d / 2, 7)) - d / 2 + 1);
			int stored_digits = 1 + rnd() % small_digits;
			fixed_decimal lower = rnd() % 2 ? best.val : fixed_decimal();
			double work = pow(10, rnd() % 7);
			max_composite_search search(hand(hs), d, work, lower, stored_digits, small_digits);
			max_composite_search es(hand(hs), d, work, lower, stored_digits, small_digits);
			es.use_engine(eng.get());
			uint64_t lo = search.large_begin(), hi = search.large_end(), mid = lo + (hi - lo) / 3;
			compare("hand=" + hs + " d=" + to_string(d), search, es, best, rnd, 3, {{lo, mid}, {mid, hi}});
			//次の d に進む前に，この d の最大を求めておく
			for (int u = 0; u < search.small_units(); u++) search.search_small(u, 0, search.small_size(u), best);
			search.search_large(lo, hi, best);
			checked++;
		}
	}
	cout << "1. 小さい手札: " << checked << " 通り (区間 " << compared << "，うち最大が更新された区間 " << updated << ")" << endl;
	compared = updated = 0;

	//2. 山札から40〜54枚
	const string DECK = "111122223333444455556666777788889999TTTTJJJJQQQQKKKKXX";
	checked = 0;
	for (int t = 0; t < max(1, n / 20); t++) {
		string deck = DECK;
		shuffle(deck.begin(), deck.end(), rnd);
		string hs = deck.substr(0, 40 + rnd() % 15);
		sort(hs.begin(), hs.end());
		result best;
		for (int d = 2; d <= 8; d++) {
			max_composite_search search(hand(hs), d, 3e7, best.val);
			max_composite_search es(hand(hs), d, 3e7, best.val);
			es.use_engine(eng.get());
			uint64_t lo = search.large_begin(), hi = search.large_end();
			compare("hand=" + hs + " d=" + to_string(d), search, es, best, rnd, 3, {{lo, hi}});
			for (int u = 0; u < search.small_units(); u++) search.search_small(u, 0, search.small_size(u), best);
			search.search_large(lo, hi, best);
			checked++;
		}
	}
	cout << "2. 山札から40〜54枚: " << checked << " 通り (区間 " << compared << "，うち最大が更新された区間 " << updated << ")" << endl;
	compared = updated = 0;

	//3. 山札全体．最大を40桁 (10^39) に固定すると，正確な判定まで進む葉が多い
	result low;
	low.val = fixed_decimal(1);
	for (int i = 0; i < 39; i++) low.val = low.val * fixed_decimal(10);
	low.s = "10^39";
	for (int d : {9, 10, 11}) {
		max_composite_search search(hand(DECK), d, 3e7, low.val);
		max_composite_search es(hand(DECK), d, 3e7, low.val);
		es.use_engine(eng.get());
		vector<pair<uint64_t, uint64_t>> large;
		for (uint64_t p = search.large_begin(); p < search.large_end(); p *= 10) {
			for (int k = 0; k < 4; k++) {
				uint64_t lo = p + rnd() % (9 * p), w = min<uint64_t>(1 << 20, 10 * p - lo);
				large.push_back({lo, lo + w});
			}
		}
		compare("deck d=" + to_string(d), search, es, low, rnd, 8, large, d <= 10 ? 1 : 0.1);
		cout << "3. 山札全体 d=" << d << " (区間 " << compared << "，うち最大が更新された区間 " << updated << ")" << endl;
		compared = updated = 0;
	}

	cout << "不一致 " << bad << endl;
	return bad > 0;
}
