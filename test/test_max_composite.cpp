// max_composite_search を，全列挙 (composite_search) で求めた最大値と比較するテスト (表の持ち方などの設定もランダムに変える)
// 使い方: test_max_composite [シード] [手札の数]   (不一致があれば終了コード 1)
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

int main(int argc, char **argv) {
	mt19937 rnd(argc > 1 ? atoi(argv[1]) : 1);
	int n = argc > 2 ? atoi(argv[2]) : 200;
	int bad = 0, found = 0;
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

		//d 桁以下での最大を，すべての d について比較する (途中で打ち切らずに調べる)
		vector<bigint> expected(digit, 0);
		composite_search all(hand(hs), digit - 1);
		auto out = [&](const expression &c, const string &) { chmax(expected[c.d], c.val); };
		for (int i = 0; i < all.small_units(); i++) all.search_small(i, out);
		all.search_large(all.large_begin(), all.large_end(), out);

		max_composite_search::result best;
		for (int d = 2; d < digit; d++) {
			expected[d] = max(expected[d], expected[d - 1]);
			//分割の段数，冪を表に持つ素数の桁数 (それより大きいものはビット配列から作る)，小さい素数の桁数，
			//rests を絞るか (それまでの最大を渡すか) を変えながら，範囲をランダムに区切って調べる
			int small_digits = d / 2 + rnd() % (min(d - 1, max(d / 2, 7)) - d / 2 + 1);
			int stored_digits = 1 + rnd() % small_digits;
			fixed_decimal lower = rnd() % 2 ? best.val : fixed_decimal();
			max_composite_search search(hand(hs), d, pow(10, rnd() % 7), lower, stored_digits, small_digits);
			for (int i = 0; i < search.small_units(); i++) {
				uint64_t size = search.small_size(i);
				vector<uint64_t> cut = {0, size};
				for (int j = 0; j < 5; j++) cut.push_back(rnd() % (size + 1));
				sort(cut.begin(), cut.end());
				for (size_t j = 0; j + 1 < cut.size(); j++) search.search_small(i, cut[j], cut[j + 1], best);
			}
			uint64_t lo = search.large_begin(), hi = search.large_end(), mid = lo + (hi - lo) / 3;
			search.search_large(lo, mid, best);
			search.search_large(mid, hi, best);
			if (best.val.to_str() != expected[d].get_str()) {
				if (bad++ < 5) cout << "hand=" << hs << " d=" << d << " ans=" << best.s << " expected=" << expected[d] << endl;
			}
		}
		if (expected[digit - 1] > 0) found++;
	}
	cout << n << " hands (" << found << " with composites), mismatch " << bad << endl;
	return bad > 0;
}
