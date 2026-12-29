#include "head.h"

// 手札から出せる最大の合成数を，素因数場の桁数 d を固定して探す．(search_composite.h が必要．128bit整数を使うのでMSVC不可)
//
// 素因数場が d 桁なら合成数は (手札の桁数 - d) 桁以下なので，d を小さい順に調べていき，
// 見つかった最大値が次の d の上限以上になれば，それが全体での最大だとわかる．

// 256bit符号なし整数．10^77 未満の値だけを扱う
struct uint256 {
    uint64_t v[4] = {0, 0, 0, 0};

    uint256(uint64_t x = 0) { v[0] = x; }

    bool operator<(const uint256 &y) const {
        for(int i = 3; i >= 0; i--) if(v[i] != y.v[i]) return v[i] < y.v[i];
        return false;
    }

    uint256 operator*(const uint256 &y) const {
        uint256 r;
        for(int i = 0; i < 4; i++) {
            if(v[i] == 0) continue;
            uint64_t carry = 0;
            for(int j = 0; i + j < 4; j++) {
                unsigned __int128 t = (unsigned __int128)v[i] * y.v[j] + r.v[i + j] + carry;
                r.v[i + j] = t;
                carry = t >> 64;
            }
        }
        return r;
    }

    // m で割り，余りを返す
    uint64_t divide(uint64_t m) {
        uint64_t r = 0;
        for(int i = 3; i >= 0; i--) {
            if(r == 0 && v[i] < m) {
                r = v[i];
                v[i] = 0;
                continue;
            }
#ifdef __x86_64__
            uint64_t q;
            __asm__("divq %4" : "=a"(q), "=d"(r) : "a"(v[i]), "d"(r), "r"(m) : "cc");
            v[i] = q;
#else
            unsigned __int128 t = ((unsigned __int128)r << 64) | v[i];
            v[i] = t / m;
            r = t % m;
#endif
        }
        return r;
    }

    bool is_zero() const { return !(v[0] | v[1] | v[2] | v[3]); }

    double to_double() const {
        return ((v[3] * 0x1p64 + v[2]) * 0x1p64 + v[1]) * 0x1p64 + v[0];
    }

    string to_str() const {
        uint256 x = *this;
        string s;
        while(!x.is_zero()) s.push_back('0' + x.divide(10));
        reverse(s.begin(), s.end());
        return s.empty() ? "0" : s;
    }

    static uint256 from_str(const string &s) {
        uint256 x;
        for(char c : s) {
            x = x * uint256(10);
            uint64_t carry = c - '0';
            for(int i = 0; i < 4 && carry; i++) {
                x.v[i] += carry;
                carry = x.v[i] < carry;
            }
        }
        return x;
    }
};

// 数字ごとの個数．数字 x の個数を 6x bit目から 6bit に入れる (合計63個まで足し合わせられる)
const int COUNT_WIDTH = 6;
uint64_t digit_count(uint64_t x) {
    uint64_t r = 0;
    for(; x > 0; x /= 10) r += uint64_t(1) << (x % 10 * COUNT_WIDTH);
    return r;
}
uint64_t digit_count(const string &s) {
    uint64_t r = 0;
    for(char c : s) if('0' <= c && c <= '9') r += uint64_t(1) << ((c - '0') * COUNT_WIDTH);
    return r;
}

class max_composite_search {
public:
    struct result {
        uint256 val;
        string s; //"91=7*13" の形
    };

    // work : small_width の範囲で調べる組み合わせの数の上限の目安
    max_composite_search(hand h_, int d_, double work_ = 3e7) : h(h_), d(d_), work(work_) {
        max_d = h.max_natural().second;
        assert(2 <= d && d < max_d && d <= 19 && max_d <= 76);

        limit = 1;
        for(int i = 0; i < max_d - d; i++) limit = limit * uint256(10);
        limit_f = limit.to_double() * (1 + EPS);

        //数字 x を何個まで使えるか (Xを除く)
        for(int x = 0; x < 10; x++) cap[x] = h.count(x);
        cap[0] += h.count(10);
        cap[2] += h.count(12);
        cap[3] += h.count(13);
        joker = h.count(14);

        for(int i = 0; i < 1000; i++) {
            table[i] = uint64_t(1) << (i % 10 * COUNT_WIDTH);
            table[i] += uint64_t(1) << (i / 10 % 10 * COUNT_WIDTH);
            table[i] += uint64_t(1) << (i / 100 * COUNT_WIDTH);
        }

        exp_list = calc_exp_list(max_d * 4);
        calc_terms();
        vector<int> v;
        partitions(d, d, v, units);
        calc_rests();

        for(uint32_t p = 3; p < 65536; p += 2) if(is_prime_64(p)) sieve_primes.push_back(p);
    }

    // この桁数で出せる合成数は upper_limit() 未満
    const uint256 &upper_limit() const { return limit; }

    // 小さい素数 (d/2 桁以下) だけの積．unit ごとに 0 <= i < small_size(unit) を分割して調べる
    // i は，選ぶ冪の番号を先頭から何段か並べたもの．計算量の多い unit ほど段数を増やして細かく分ける
    int small_units() const { return units.size(); }
    uint64_t small_size(int unit) const {
        uint64_t r = 1;
        for(int k = 0; k < split_depth(unit); k++) r *= terms[units[unit][k + 1]].size();
        return r;
    }

    // 一度に調べる i の個数の目安
    uint64_t small_width(int unit) const {
        return max(1.0, min(work / rest_work(unit, split_depth(unit)), 1e18));
    }

    // 先頭の1段だけで表した位置 (以前の checkpoint.txt の形式) を i に直す
    uint64_t small_position(int unit, uint64_t first) const {
        if(units[unit].size() == 1) return first;
        uint64_t size = terms[units[unit][1]].size();
        return size == 0 ? 0 : first * (small_size(unit) / size);
    }

    void search_small(int unit, uint64_t lo, uint64_t hi, result &best) const {
        //u は降順．2番目に大きいものを最初に，最大のものを最後に選ぶ (最後だけは範囲を絞ってまとめて調べる)
        const vector<int> &u = units[unit];
        small_state st;
        st.n = u.size();
        for(int i = 1; i < st.n; i++) st.digits.push_back(u[i]);
        st.digits.push_back(u[0]);
        st.index.assign(st.n, 0);
        st.rest_min.assign(st.n, 1);
        st.rest_max.assign(st.n, 1);
        for(int k = 0; k < st.n; k++) if(terms[st.digits[k]].empty()) return;
        for(int k = st.n - 2; k >= 0; k--) {
            const vector<double> &a = terms[st.digits[k + 1]].approx;
            st.rest_min[k] = st.rest_min[k + 1] * a[0];
            st.rest_max[k] = st.rest_max[k + 1] * a.back();
        }
        st.stride.assign(split_depth(unit), 1);
        for(int k = int(st.stride.size()) - 2; k >= 0; k--) st.stride[k] = st.stride[k + 1] * terms[st.digits[k + 1]].size();
        if(lo < hi) small_sub(st, 0, lo, hi, uint256(1), 1, 0, best);
    }

    // 大きい素数 (d/2+1 桁以上) を1つだけ使うもの
    uint64_t large_begin() const { return power10(d / 2); }
    uint64_t large_end() const { return power10(d - 1); }

    void search_large(uint64_t lo, uint64_t hi, result &best) const {
        while(lo < hi) {
            int k = 1;
            while(power10(k) <= lo) k++;
            uint64_t end = min(hi, power10(k)); //[lo, end) はすべて k 桁
            if(!shapes(k, lo, end, best).empty()) {
                for(uint64_t l = lo; l < end; l += min(BLOCK, end - l)) {
                    large_block(k, l, l + min(BLOCK, end - l), best);
                }
            }
            lo = end;
        }
    }

private:
    static constexpr double EPS = 1e-9; //doubleで範囲を絞るときの余裕．最後は必ず正確に比べる
    static constexpr uint64_t BLOCK = 1 << 18;

    // 冪や積の昇順の一覧
    struct table_type {
        struct item {
            uint256 val;
            uint64_t cnt;
            string s;
        };
        vector<item> items;
        vector<double> approx;

        size_t size() const { return items.size(); }
        bool empty() const { return items.empty(); }
        void add(const uint256 &val, const string &s) { items.push_back({val, digit_count(s), s}); }
        void finish() {
            sort(items.begin(), items.end(), [](const item &a, const item &b) {
                if(a.val < b.val || b.val < a.val) return a.val < b.val;
                return a.s < b.s;
            });
            items.shrink_to_fit();
            for(const item &i : items) approx.push_back(i.val.to_double());
        }
    };

    struct small_state {
        int n;
        vector<int> digits;
        vector<size_t> index;
        vector<double> rest_min, rest_max; //残りの積の最小と最大
        vector<uint64_t> stride; //分割する段について，番号を1進めたときの位置の差
    };

    // 大きい素数 p の使い方 : p^a (指数の書き方 e) と，素因数場が rest 桁の積
    struct shape {
        int a, rest;
        string e;
        uint64_t cnt;
    };

    hand h;
    int d, max_d;
    double work;
    uint256 limit;
    double limit_f;
    int cap[10], joker;
    uint64_t table[1000];
    vector<vector<expression>> exp_list;
    vector<table_type> terms; //terms[i] : 小さい素数の冪で i 桁のもの
    vector<table_type> rests; //rests[i] : 小さい素数の積で i 桁のもの (大きい素数に掛ける)
    vector<vector<int>> units;
    vector<uint32_t> sieve_primes;

    // 先頭の depth 段を決めたあとの組み合わせの数の上限
    double rest_work(int unit, int depth) const {
        const vector<int> &u = units[unit];
        double r = max<size_t>(1, terms[u[0]].size());
        for(int k = depth; k + 1 < int(u.size()); k++) r *= max<size_t>(1, terms[u[k + 1]].size());
        return r;
    }

    // 位置を表すのに使う段数．最後に選ぶもの (u[0]) は分割しない
    int split_depth(int unit) const {
        int n = int(units[unit].size()) - 1, k = min(n, 1);
        while(k < n && rest_work(unit, k) > work) k++;
        return k;
    }

    static uint64_t power10(int n) {
        uint64_t r = 1;
        while(n--) r *= 10;
        return r;
    }

    // 降順の分割を全列挙
    static void partitions(int n, int hi, vector<int> &v, vector<vector<int>> &list) {
        if(n == 0) {
            list.push_back(v);
            return;
        }
        for(int i = min(n, hi); i >= 1; i--) {
            v.push_back(i);
            partitions(n - i, i, v, list);
            v.pop_back();
        }
    }

    void calc_terms() {
        terms.resize(d + 1);
        for(uint64_t p = 2; p < large_begin(); p++) {
            if(!is_prime_64(p)) continue;
            string p_str = to_string(p);
            if(!h.pqkable(p_str)) continue;
            uint256 pa = 1;
            double pa_f = 1;
            for(int a = 1; a < int(exp_list.size()); a++) {
                pa_f *= p;
                if(pa_f > limit_f) break;
                pa = pa * uint256(p);
                if(!(pa < limit)) break;
                for(const expression &e : exp_list[a]) {
                    int digits = p_str.size() + e.d;
                    if(digits > d) continue;
                    string s = a == 1 ? p_str : p_str + "^" + e.s;
                    if(h.pqkable(s)) terms[digits].add(pa, s);
                }
            }
        }
        for(table_type &t : terms) t.finish();
    }

    void calc_rests() {
        rests.resize((d - 1) / 2 + 1);
        rests[0].add(uint256(1), "");
        for(int i = 1; i < int(rests.size()); i++) {
            vector<vector<int>> list;
            vector<int> v;
            partitions(i, i, v, list);
            for(const vector<int> &u : list) rest_sub(u, 0, 0, uint256(1), 1, "", rests[i]);
        }
        for(table_type &t : rests) t.finish();
    }

    void rest_sub(const vector<int> &u, size_t k, size_t start, const uint256 &val, double f, const string &s, table_type &out) {
        if(k == u.size()) {
            if(val < limit) out.add(val, s);
            return;
        }
        const table_type &t = terms[u[k]];
        for(size_t i = start; i < t.size(); i++) {
            if(f * t.approx[i] > limit_f) break;
            string next = k == 0 ? t.items[i].s : s + "*" + t.items[i].s;
            if(k > 0 && !h.pqkable(next)) continue;
            bool same = k + 1 < u.size() && u[k] == u[k + 1];
            rest_sub(u, k + 1, same ? i : 0, val * t.items[i].val, f * t.approx[i], next, out);
        }
    }

    // 数字の個数だけを見て，出せないと確定するなら false
    bool possible(uint64_t cnt) const {
        int need = 0; //0,2~9 で足りない分はXが1枚ずつ必要
        for(int x = 0; x < 10; x++) {
            if(x == 1) continue;
            int c = cnt >> (x * COUNT_WIDTH) & 63;
            if(c > cap[x]) need += c - cap[x];
        }
        return need <= joker;
    }

    // val と，素因数場の数字の個数 cnt を合わせて possible か．下の桁から数え，だめなら途中でやめる
    bool possible(uint256 val, uint64_t cnt) const {
        while(true) {
            uint64_t r = val.divide(1000000000000000000);
            if(val.is_zero()) return possible(cnt + digit_count(r));
            for(int i = 0; i < 6; i++) {
                cnt += table[r % 1000];
                r /= 1000;
            }
            if(!possible(cnt)) return false;
        }
    }

    bool in_range(const uint256 &val, const result &best) const {
        return best.val < val && val < limit;
    }

    // 正確に判定し，出せるなら最大値を更新
    void update(const uint256 &val, const string &s, result &best) const {
        string t = val.to_str() + "=" + s;
        if(hand(h).pqkable(t)) best = {val, t};
    }

    // k 段目以降を調べる．[lo, hi) は分割する段だけで使う，残りの段の位置の範囲
    void small_sub(small_state &st, int k, uint64_t lo, uint64_t hi, const uint256 &val, double f, uint64_t cnt, result &best) const {
        const table_type &t = terms[st.digits[k]];
        double best_f = best.val.to_double() * (1 - EPS);

        if(k == st.n - 1) {
            lo = 0;
            for(int j = 0; j < k; j++) if(st.digits[j] == st.digits[k]) lo = max<size_t>(lo, st.index[j]);
            lo = max<size_t>(lo, lower_bound(t.approx.begin(), t.approx.end(), best_f / f) - t.approx.begin());
            for(size_t i = lo; i < t.size() && f * t.approx[i] <= limit_f; i++) {
                uint256 next = val * t.items[i].val;
                if(!in_range(next, best) || !possible(next, cnt + t.items[i].cnt)) continue;
                string s;
                for(int j = 0; j < k; j++) s += terms[st.digits[j]].items[st.index[j]].s + "*";
                update(next, s + t.items[i].s, best);
            }
            return;
        }

        bool split = k < int(st.stride.size());
        uint64_t stride = split ? st.stride[k] : 1;
        uint64_t first = 0, last = t.size() - 1, first_lo = 0, last_hi = stride;
        if(split) {
            first = lo / stride;
            first_lo = lo % stride;
            last = (hi - 1) / stride;
            last_hi = (hi - 1) % stride + 1;
        }
        lo = first;
        hi = min<uint64_t>(last + 1, t.size());

        //同じ桁数の冪は昇順に選び，重複を防ぐ
        for(int j = 0; j < k; j++) if(st.digits[j] == st.digits[k]) lo = max<size_t>(lo, st.index[j]);
        lo = max<size_t>(lo, lower_bound(t.approx.begin(), t.approx.end(), best_f / f / st.rest_max[k]) - t.approx.begin());
        for(size_t i = lo; i < hi; i++) {
            double g = f * t.approx[i];
            if(g * st.rest_min[k] > limit_f) break;
            uint64_t next_cnt = cnt + t.items[i].cnt;
            if(!possible(next_cnt)) continue;
            st.index[k] = i;
            small_sub(st, k + 1, i == first ? first_lo : 0, i == last ? last_hi : stride, val * t.items[i].val, g, next_cnt, best);
        }
    }

    // lo <= p < hi (k桁) の範囲で，最大値を更新する可能性のある p の使い方
    vector<shape> shapes(int k, uint64_t lo, uint64_t hi, const result &best) const {
        vector<shape> r;
        double best_f = best.val.to_double() * (1 - EPS);
        double lo_a = 1, hi_a = 1;
        for(int a = 1; a < int(exp_list.size()); a++) {
            lo_a *= lo;
            hi_a *= hi;
            if(lo_a > limit_f) break;
            for(const expression &e : exp_list[a]) {
                int rest = d - k - e.d;
                if(rest < 0 || (a == 1 && rest == 0) || rests[rest].empty()) continue;
                const vector<double> &f = rests[rest].approx;
                if(lo_a * f[0] > limit_f || hi_a * f.back() < best_f) continue;
                r.push_back({a, rest, e.s, digit_count(e.s)});
            }
        }
        return r;
    }

    void large_block(int k, uint64_t lo, uint64_t hi, result &best) const {
        vector<shape> list = shapes(k, lo, hi, best);
        if(list.empty()) return;

        if(lo <= 2) {
            large_prime(2, list, best);
            lo = 3;
        }
        lo |= 1;
        if(lo >= hi) return;
        vector<char> composite((hi - lo + 1) / 2); //composite[i] : lo+2i
        for(uint64_t p : sieve_primes) {
            if(p * p >= hi) break;
            uint64_t q = max(p * p, (lo + p - 1) / p * p);
            if(q % 2 == 0) q += p;
            for(uint64_t i = (q - lo) / 2; i < composite.size(); i += p) composite[i] = 1;
        }
        for(size_t i = 0; i < composite.size(); i++) if(!composite[i]) large_prime(lo + 2 * i, list, best);
    }

    // p は小さい素因数を持たないことだけ確認済み．素数判定は重いので最後に行う
    void large_prime(uint64_t p, const vector<shape> &list, result &best) const {
        uint64_t p_cnt = digit_count(p);
        if(!possible(p_cnt)) return;

        uint256 pa = 1;
        double pa_f = 1;
        int a = 0;
        for(const shape &sh : list) {
            while(a < sh.a) {
                pa_f *= p;
                if(pa_f > limit_f) return;
                pa = pa * uint256(p);
                a++;
            }
            const table_type &t = rests[sh.rest];
            double lo_f = best.val.to_double() * (1 - EPS) / pa_f;
            size_t i = t.size() == 1 ? 0 : lower_bound(t.approx.begin(), t.approx.end(), lo_f) - t.approx.begin();
            for(; i < t.size() && pa_f * t.approx[i] <= limit_f; i++) {
                uint256 val = pa * t.items[i].val;
                if(!in_range(val, best) || !possible(val, p_cnt + sh.cnt + t.items[i].cnt)) continue;
                if(!is_prime_64(p)) return;
                string s = t.items[i].s + (sh.rest ? "*" : "") + to_string(p) + (sh.a > 1 ? "^" + sh.e : "");
                update(val, s, best);
            }
        }
    }
};
