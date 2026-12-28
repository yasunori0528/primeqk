// search_composite と hand::pqkable を，定義どおりの総当たりと比較するテスト
// 使い方: test_search_composite [シード] [手札の数]   (不一致があれば終了コード 1)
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

// カードを1枚ずつ置いていく全探索で，s を出せるかどうかを調べる
bool simple_pqkable(const string &s, vector<int> &cnt, size_t i = 0) {
	while (i < s.size() && !isdigit(s[i])) i++;
	if (i == s.size()) return true;
	for (int len = 1; len <= 2; len++) {
		if (i + len > s.size() || !isdigit(s[i + len - 1])) break;
		int x = stoi(s.substr(i, len));
		if (len == 2 && (x < 10 || x > 13)) break;
		for (int card : {x, 14}) {
			if (cnt[card] == 0) continue;
			cnt[card]--;
			bool ok = simple_pqkable(s, cnt, i + len);
			cnt[card]++;
			if (ok) return true;
		}
	}
	return false;
}

vector<int> card_count(hand h) {
	vector<int> cnt(NUM_CARD_TYPES);
	for (int i = 0; i < NUM_CARD_TYPES; i++) cnt[i] = h.count(i);
	return cnt;
}

string random_hand(mt19937 &rnd, int max_digit) {
	// 分割の仕方が問題になりやすい 0~3, 10~13, X を多めにする
	const string cards = "0123456789TJQKX" "0123TJQKX" "111JX" "2357";
	string s;
	while (true) {
		s.push_back(cards[rnd() % cards.size()]);
		if (hand(s).max_natural().second > max_digit) break;
	}
	s.pop_back();
	return s;
}

int test_pqkable(mt19937 &rnd, int n) {
	int bad = 0, yes = 0;
	for (int t = 0; t < n; t++) {
		string hs = random_hand(rnd, 9);
		string s;
		int len = rnd() % 8 + 1;
		for (int i = 0; i < len; i++) s.push_back("011112233456789*"[rnd() % 16]);
		vector<int> cnt = card_count(hand(hs));
		bool expected = simple_pqkable(s, cnt);
		string u = s;
		bool ans = hand(hs).pqkable(u);
		yes += expected;
		if (ans != expected || u != s) {
			if (bad++ < 5) cout << "pqkable: hand=" << hs << " s=" << s << " ans=" << ans << " expected=" << expected << " s_after=" << u << endl;
		}
	}
	cout << "pqkable: " << n << " cases (" << yes << " playable), mismatch " << bad << endl;
	return bad;
}

// e を表す指数の書き方 ("8", "2^3" など) を全列挙
vector<string> simple_exp(int e) {
	vector<string> rtn = {to_string(e)};
	for (int a = 2; a * a <= e; a++) {
		int b = 1;
		int x = a;
		while (x < e) {
			x *= a;
			b++;
		}
		if (x != e) continue;
		for (string &t : simple_exp(b)) rtn.push_back(to_string(a) + "^" + t);
	}
	return rtn;
}

// n の素因数分解 (素数, 個数) の i 番目以降の書き方を全列挙し，出せるものを ans に入れる
void simple_rec(int n, vector<pair<int, int>> &fac, size_t i, int max_e, vector<string> &terms, vector<int> &cnt, int max_digit, multiset<string> &ans) {
	string s;
	for (string &t : terms) s += (s.empty() ? "" : "*") + t;
	int digits = to_string(n).size() + count_if(s.begin(), s.end(), [](char c) { return isdigit(c); });
	if (digits > max_digit) return;
	if (i == fac.size()) {
		if (s != to_string(n) && simple_pqkable(to_string(n) + "=" + s, cnt)) {
			vector<string> v = terms;
			sort(v.begin(), v.end());
			string key = to_string(n);
			for (string &t : v) key += " " + t;
			ans.insert(key);
		}
		return;
	}
	auto [p, e] = fac[i];
	if (e == 0) {
		simple_rec(n, fac, i + 1, 100, terms, cnt, max_digit, ans);
		return;
	}
	for (int a = min(e, max_e); a >= 1; a--) {
		fac[i].second -= a;
		// 同じ素数の同じ指数で書き方が違うものは，多重集合として重複しないように ans 側で除く
		for (string &t : simple_exp(a)) {
			terms.push_back(a == 1 ? to_string(p) : to_string(p) + "^" + t);
			simple_rec(n, fac, i, a, terms, cnt, max_digit, ans);
			terms.pop_back();
		}
		fac[i].second += a;
	}
}

int test_search(mt19937 &rnd, int n, int max_digit) {
	int bad = 0;
	int64_t total = 0;
	for (int t = 0; t < n; t++) {
		string hs = random_hand(rnd, max_digit);
		int digit = hand(hs).max_natural().second;
		vector<int> cnt = card_count(hand(hs));

		int limit = 1;
		for (int i = 0; i < digit - 2; i++) limit *= 10;
		multiset<string> found;
		for (int x = 4; x < limit; x++) {
			vector<pair<int, int>> fac;
			int y = x;
			for (int p = 2; p * p <= y; p++) {
				int e = 0;
				while (y % p == 0) {
					y /= p;
					e++;
				}
				if (e) fac.push_back({p, e});
			}
			if (y > 1) fac.push_back({y, 1});
			vector<string> terms;
			simple_rec(x, fac, 0, 100, terms, cnt, digit, found);
		}
		set<string> expected(found.begin(), found.end());

		// 重複も検出するため multiset で比較
		multiset<string> ans;
		composite_search search(hand(hs), 100);
		auto out = [&](const expression &c, const string &s) {
			size_t eq = s.find('=');
			vector<string> v;
			stringstream ss(s.substr(eq + 1));
			string term;
			while (getline(ss, term, '*')) v.push_back(term);
			sort(v.begin(), v.end());
			string key = s.substr(0, eq);
			for (string &u : v) key += " " + u;
			ans.insert(key);
		};
		for (int i = 0; i < search.small_units(); i++) search.search_small(i, out);
		search.search_large(search.large_begin(), search.large_end(), out);

		total += expected.size();
		if (ans != multiset<string>(expected.begin(), expected.end())) {
			if (bad++ < 5) {
				cout << "search: hand=" << hs << " ans=" << ans.size() << " expected=" << expected.size() << endl;
				int shown = 0;
				for (const string &k : expected) if (!ans.count(k) && shown++ < 3) cout << "  missing " << k << endl;
				for (const string &k : ans) if (!expected.count(k) || ans.count(k) > 1) if (shown++ < 6) cout << "  extra " << k << endl;
			}
		}
	}
	cout << "search: " << n << " hands (<= " << max_digit << " digits, " << total << " composites), mismatch " << bad << endl;
	return bad;
}

#ifndef NO_MAIN
int main(int argc, char **argv) {
	mt19937 rnd(argc > 1 ? atoi(argv[1]) : 1);
	int n = argc > 2 ? atoi(argv[2]) : 100;
	int bad = test_pqkable(rnd, 200000);
	bad += test_search(rnd, n, 6);
	bad += test_search(rnd, n, 7);
	bad += test_search(rnd, n / 10, 8);
	return bad > 0;
}
#endif
