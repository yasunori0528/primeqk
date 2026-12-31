#include "head.h"
#include <omp.h>
#include <parallel/algorithm>
#ifdef __GLIBC__
#include <malloc.h>
#endif

// 手札から出せる最大の合成数を，素因数場の桁数 d を固定して探す．(search_composite.h が必要．表の構築に OpenMP と g++ の並列ソートを使う)
//
// 素因数場が d 桁なら合成数は (手札の桁数 - d) 桁以下なので，d を小さい順に調べていき，
// 見つかった最大値が次の d の上限以上になれば，それが全体での最大だとわかる．

// 10^9 進の固定長の符号なし整数 (下の桁から8つ)．10^72 未満の値だけを扱う
// 10進の数字を割り算なしで取り出せるので，数字の個数を速く数えられる
const uint32_t DEC_BASE = 1000000000;
const int DEC_LIMBS = 8;
struct fixed_decimal {
    uint32_t v[DEC_LIMBS] = {};

    fixed_decimal(uint64_t x = 0) {
        for(int i = 0; x > 0; i++) {
            v[i] = x % DEC_BASE;
            x /= DEC_BASE;
        }
    }

    bool operator<(const fixed_decimal &y) const {
        for(int i = DEC_LIMBS - 1; i >= 0; i--) if(v[i] != y.v[i]) return v[i] < y.v[i];
        return false;
    }

    // 0 でない一番上の桁 (10^9 進) までの個数
    int size() const {
        int n = DEC_LIMBS;
        while(n > 0 && v[n - 1] == 0) n--;
        return n;
    }

    // 10進の桁数 (0 は 0桁)
    int digits() const {
        int n = size();
        if(n == 0) return 0;
        int k = 1;
        for(uint32_t p = 10; k < 9 && v[n - 1] >= p; p *= 10) k++;
        return (n - 1) * 9 + k;
    }

    // 積が 10^72 未満になるときだけ使う
    fixed_decimal operator*(const fixed_decimal &y) const {
        fixed_decimal r;
        int n = size(), m = y.size();
        uint64_t carry = 0;
        for(int k = 0; k < n + m && k < DEC_LIMBS; k++) {
            uint64_t s = carry; //8個の積 (各 10^18 未満) と繰り上がりの和は 2^64 未満
            for(int i = max(0, k - m + 1); i <= min(k, n - 1); i++) s += uint64_t(v[i]) * y.v[k - i];
            r.v[k] = s % DEC_BASE;
            carry = s / DEC_BASE;
        }
        return r;
    }

    // 10^18 未満の x を掛ける．積が 10^72 未満になるときだけ使う
    fixed_decimal mul_small(uint64_t x) const {
        uint64_t x0 = x % DEC_BASE, x1 = x / DEC_BASE;
        fixed_decimal r;
        int n = size();
        uint64_t carry = 0;
        for(int k = 0; k < n + 2 && k < DEC_LIMBS; k++) {
            uint64_t s = carry;
            if(k < n) s += uint64_t(v[k]) * x0;
            if(k >= 1 && k <= n) s += uint64_t(v[k - 1]) * x1;
            r.v[k] = s % DEC_BASE;
            carry = s / DEC_BASE;
        }
        return r;
    }

    bool is_zero() const { return size() == 0; }

    // 上の3つの桁 (27桁) から計算する．誤差は double の丸め1回分程度
    double to_double() const {
        int n = size();
        long double r = 0;
        for(int i = n - 1; i >= max(0, n - 3); i--) r = r * DEC_BASE + v[i];
        for(int i = n - 3; i > 0; i--) r *= DEC_BASE;
        return (double)r;
    }

    string to_str() const {
        int n = size();
        if(n == 0) return "0";
        string s = to_string(v[n - 1]);
        for(int i = n - 2; i >= 0; i--) {
            string t = to_string(v[i]);
            s += string(9 - t.size(), '0') + t;
        }
        return s;
    }

    static fixed_decimal from_str(const string &s) {
        fixed_decimal x;
        for(int i = 0, end = s.size(); end > 0; i++, end -= 9) {
            int begin = max(0, end - 9);
            x.v[i] = stoul(s.substr(begin, end - begin));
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
        fixed_decimal val;
        string s; //"91=7*13" の形
    };

    // work : small_width の範囲で調べる組み合わせの数の上限の目安
    max_composite_search(hand h_, int d_, double work_ = 3e7) : h(h_), d(d_), work(work_) {
        max_d = h.max_natural().second;
        assert(2 <= d && d < max_d && d <= 19 && max_d <= 73);

        limit = 1;
        for(int i = 0; i < max_d - d; i++) limit = limit * fixed_decimal(10);
        limit_f = limit.to_double() * (1 + EPS);
        for(int i = 0; i < 80; i++) {
            p10[i] = stod("1e" + to_string(i));
            p10_inv[i] = stod("1e-" + to_string(i));
        }

        //数字 x を何個まで使えるか (Xを除く)
        for(int x = 0; x < 10; x++) cap[x] = h.count(x);
        cap[0] += h.count(10);
        cap[2] += h.count(12);
        cap[3] += h.count(13);
        joker = h.count(14);
        for(int x = 0; x < 10; x++) {
            if(x == 1) continue;
            uint64_t b = 2048 - cap[x];
            if(x % 2 == 0) bias_even += b << (x / 2 * 12);
            else bias_odd += b << ((x - 1) / 2 * 12);
        }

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
    const fixed_decimal &upper_limit() const { return limit; }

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
        if(lo < hi) small_sub(st, 0, lo, hi, fixed_decimal(1), 1, 0, best);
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
    static constexpr double REL = 1e-13; //近似値 (double) の相対誤差の上限として使う値．実際は 10^-14 未満
    static constexpr uint64_t BLOCK = 1 << 18;

    // 冪や積の昇順の一覧
    // 表示用の文字列 ("12345^6" など) は項目ごとに string で持つとメモリが多いので，text に '\0' で区切って並べ，項目には位置だけを持つ
    struct table_type {
        struct item {
            fixed_decimal val;
            uint64_t cnt;
            uint64_t pos; //文字列の text での位置
        };
        vector<item> items;
        vector<double> approx;
        string text;

        size_t size() const { return items.size(); }
        bool empty() const { return items.empty(); }
        const char *str(size_t i) const { return text.data() + items[i].pos; }
        void add(const fixed_decimal &val, const string &s) {
            items.push_back({val, digit_count(s), text.size()});
            text += s;
            text.push_back('\0');
        }
        // o の項目を後ろに足し，o を空にする
        void append(table_type &o) {
            uint64_t offset = text.size();
            for(item &x : o.items) x.pos += offset;
            items.insert(items.end(), o.items.begin(), o.items.end());
            text += o.text;
            o = table_type();
#ifdef __GLIBC__
            malloc_trim(0); //スレッドごとに確保して解放したメモリを OS に返し，構築時のメモリの山を下げる
#endif
        }
        // parts をまとめる (parts は空になる)
        void merge(vector<table_type *> parts) {
            size_t n = 0, m = 0;
            for(table_type *o : parts) {
                n += o->items.size();
                m += o->text.size();
            }
            items.reserve(items.size() + n);
            text.reserve(text.size() + m);
            for(table_type *o : parts) append(*o);
        }
        void finish() {
            //値が同じなら文字列の順 (string の比較と同じ順)．すべての項目の順が決まるので，結果は並べ替えの方法によらない
            //並列ソートは，作業領域を使わない (メモリが増えない) クイックソートにする
            __gnu_parallel::sort(items.begin(), items.end(), [&](const item &a, const item &b) {
                if(a.val < b.val || b.val < a.val) return a.val < b.val;
                return strcmp(text.data() + a.pos, text.data() + b.pos) < 0;
            }, __gnu_parallel::balanced_quicksort_tag());
            items.shrink_to_fit();
            text.shrink_to_fit();
            approx.resize(items.size());
            for(size_t i = 0; i < items.size(); i++) approx[i] = items[i].val.to_double();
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
    fixed_decimal limit;
    double limit_f;
    double p10[80], p10_inv[80];
    int cap[10], joker;
    //possible で使う．数字 x の個数は 6x bit目からの欄にあり，x が偶数なら 12(x/2) bit目，奇数 (3,5,7,9) なら 6 bit ずらして 12((x-1)/2) bit目からの欄に置く
    static constexpr uint64_t LANE_EVEN = 0x3F03F03F03F03Full; //x = 0,2,4,6,8
    static constexpr uint64_t LANE_ODD = 0x3F03F03F03F000ull; //x = 3,5,7,9 (1 を除く)
    static constexpr uint64_t LANE_ONE = 0x001001001001001ull;
    static constexpr uint64_t LANE_SUM = 0x001001001001001ull;
    uint64_t bias_even = 0, bias_odd = 0; //欄ごとに 2048 - cap[x] (欄の 11 bit目は，個数が cap[x] 以上なら立つ)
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
        //end 未満の素数をエラトステネスの篩で求める．奇数だけを持ち，composite[i] は 2i+1 (i = 0 は 2 として使う)
        uint64_t end = large_begin();
        vector<bool> composite((end + 1) / 2);
        for(uint64_t q = 3; q * q < end; q += 2) {
            if(composite[q / 2]) continue;
            for(uint64_t j = q * q; j < end; j += 2 * q) composite[j / 2] = true;
        }
        //素数ごとに独立なので，スレッドごとに作ってからまとめる
        int threads = omp_get_max_threads();
        vector<vector<table_type>> local(threads, vector<table_type>(d + 1));
#pragma omp parallel num_threads(threads)
        {
            vector<table_type> &out = local[omp_get_thread_num()];
            hand g = h;
#pragma omp for schedule(dynamic, 1 << 12)
            for(uint64_t i = 0; i < composite.size(); i++) {
                if(i > 0 && composite[i]) continue;
                uint64_t p = i == 0 ? 2 : 2 * i + 1;
                string p_str = to_string(p);
                if(!g.pqkable(p_str)) continue;
                fixed_decimal pa = 1;
                double pa_f = 1;
                for(int a = 1; a < int(exp_list.size()); a++) {
                    pa_f *= p;
                    if(pa_f > limit_f) break;
                    pa = pa.mul_small(p);
                    if(!(pa < limit)) break;
                    for(const expression &e : exp_list[a]) {
                        int digits = p_str.size() + e.d;
                        if(digits > d) continue;
                        string s = a == 1 ? p_str : p_str + "^" + e.s;
                        if(g.pqkable(s)) out[digits].add(pa, s);
                    }
                }
            }
        }
        for(int k = 0; k <= d; k++) {
            vector<table_type *> parts;
            for(auto &l : local) parts.push_back(&l[k]);
            terms[k].merge(parts);
            terms[k].finish();
        }
    }

    void calc_rests() {
        rests.resize((d - 1) / 2 + 1);
        rests[0].add(fixed_decimal(1), "");
        rests[0].finish();
        int threads = omp_get_max_threads();
        for(int i = 1; i < int(rests.size()); i++) {
            vector<vector<int>> list;
            vector<int> v;
            partitions(i, i, v, list);
            //最初の項ごとに独立なので，スレッドごとに作ってからまとめる
            vector<table_type> local(threads);
            for(const vector<int> &u : list) {
                const table_type &t = terms[u[0]];
                size_t m = upper_bound(t.approx.begin(), t.approx.end(), limit_f) - t.approx.begin();
                bool same = u.size() > 1 && u[0] == u[1];
#pragma omp parallel num_threads(threads)
                {
                    hand g = h;
#pragma omp for schedule(dynamic, 64)
                    for(size_t j = 0; j < m; j++) rest_sub(g, u, 1, same ? j : 0, t.items[j].val, t.approx[j], t.str(j), local[omp_get_thread_num()]);
                }
            }
            vector<table_type *> parts;
            for(table_type &l : local) parts.push_back(&l);
            rests[i].merge(parts);
            rests[i].finish();
        }
    }

    // 積を u[k] 桁, u[k+1] 桁, ... の項の順に選ぶ (val と s は選んだ分の積と文字列)
    void rest_sub(hand &g, const vector<int> &u, size_t k, size_t start, const fixed_decimal &val, double f, const string &s, table_type &out) const {
        if(k == u.size()) {
            if(val < limit) out.add(val, s);
            return;
        }
        const table_type &t = terms[u[k]];
        for(size_t i = start; i < t.size(); i++) {
            if(f * t.approx[i] > limit_f) break;
            string next = s + "*" + t.str(i);
            if(!g.pqkable(next)) continue;
            bool same = k + 1 < u.size() && u[k] == u[k + 1];
            rest_sub(g, u, k + 1, same ? i : 0, val * t.items[i].val, f * t.approx[i], next, out);
        }
    }

    // 数字の個数だけを見て，出せないと確定するなら false
    bool possible(uint64_t cnt) const {
        //0,2~9 で足りない分はXが1枚ずつ必要．数字を偶数と奇数に分けて12bit ずつの欄に置き，分岐なしで足りない分の合計を求める
        uint64_t even = (cnt & LANE_EVEN) + bias_even, odd = ((cnt >> COUNT_WIDTH) & LANE_ODD) + bias_odd;
        uint64_t over_e = (even >> 11 & LANE_ONE) * 0x7FF, over_o = (odd >> 11 & LANE_ONE) * 0x7FF;
        uint64_t need = ((even & over_e) + (odd & over_o)) * LANE_SUM >> 48 & 0xFFF;
        return int(need) <= joker;
    }

    // 9桁 (先頭の 0 も数える) の数字の個数
    uint64_t count9(uint32_t x) const {
        return table[x % 1000] + table[x / 1000 % 1000] + table[x / 1000000];
    }

    bool in_range(const fixed_decimal &val, const result &best) const {
        return best.val < val && val < limit;
    }

    // a * t.items[i] (i = lo, lo+1, ...) のうち，窓に入り，数字の判定を通るものごとに pass(i, 積) を呼ぶ
    // a0, a1 は a の下の2つの桁 (10^9 進)，get_a() は a を返す (必要になったときだけ呼ぶ)．
    // f は a の近似値．cnt は素因数場の数字の個数．pass が false を返したらやめる
    // best_digits は best の桁数 (それより前の，小さい best の桁数でもよい．判定が弱くなるだけで，結果は変わらない)
    //
    // ほとんどの積は数字の判定で落ちるので，安く求まる下位18桁 (10^9 進の下の2つ) と上位12桁 (近似値から) で先に判定し，
    // 通ったものだけ残りの桁を下から計算する
    template<typename G, typename F>
    void scan(uint32_t a0, uint32_t a1, G get_a, double f, uint64_t cnt, const table_type &t, size_t lo, const result &best, int best_digits, F pass) const {
        //窓に入る積は best より大きいので，下から full 個の桁 (10^9 進) は9桁すべてが数字
        int full = max(0, best_digits - 1) / 9;
        //積が30桁以上なら，下位18桁と上位12桁は重ならない
        bool pre = best_digits >= 30;
        int n = 0; //積の近似値の桁数 (i とともに増える)
        for(size_t i = lo; i < t.size(); i++) {
            double nf = f * t.approx[i];
            if(nf > limit_f) break;
            if(n == 0) {
                int e;
                frexp(nf, &e);
                n = max(1, int((e - 1) * 0.30102999566398120));
                while(n > 1 && nf < p10[n - 1]) n--;
            }
            const uint32_t *b = t.items[i].val.v;
            uint64_t c = cnt + t.items[i].cnt;
            uint32_t r[DEC_LIMBS];
            uint64_t s = uint64_t(a0) * b[0];
            r[0] = s % DEC_BASE;
            s = s / DEC_BASE + uint64_t(a0) * b[1] + uint64_t(a1) * b[0];
            r[1] = s % DEC_BASE;
            uint64_t carry = s / DEC_BASE;
            if(pre) {
                uint64_t cc = c + count9(r[0]) + count9(r[1]);
                while(n < 79 && nf >= p10[n]) n++;
                //桁数と上位12桁が近似値の誤差で変わらないときだけ使う
                if(n >= 30 && nf > p10[n - 1] * (1 + REL) && nf < p10[n] * (1 - REL)) {
                    double x = nf * p10_inv[n - 12];
                    uint64_t top = x;
                    double frac = x - double(top);
                    if(0.02 < frac && frac < 0.98) {
                        cc += table[top % 1000] + table[top / 1000 % 1000] + table[top / 1000000 % 1000] + table[top / 1000000000];
                    }
                }
                if(!possible(cc)) continue;
            }

            //残りの桁を下から計算し，必ず9桁ある桁は18桁ごとに判定する
            const fixed_decimal &a = get_a();
            int na = a.size(), nr = min(DEC_LIMBS, na + t.items[i].val.size());
            bool ok = true;
            for(int k = 0; k < nr; k++) {
                if(k >= 2) {
                    s = carry;
                    for(int j = max(0, k - DEC_LIMBS + 1); j <= min(k, na - 1); j++) s += uint64_t(a.v[j]) * b[k - j];
                    r[k] = s % DEC_BASE;
                    carry = s / DEC_BASE;
                }
                if(k < full) {
                    c += count9(r[k]);
                    if(k % 2 == 1 && !possible(c)) {
                        ok = false;
                        break;
                    }
                }
            }
            if(!ok) continue;
            int top = nr - 1;
            while(top > 0 && r[top] == 0) top--;
            for(int k = full; k < top; k++) c += count9(r[k]);
            if(top >= full) c += digit_count(uint64_t(r[top]));
            if(!possible(c)) continue;
            fixed_decimal next;
            for(int k = 0; k < nr; k++) next.v[k] = r[k];
            if(!in_range(next, best)) continue;
            if(!pass(i, next)) return;
        }
    }

    // 正確に判定し，出せるなら最大値を更新
    void update(const fixed_decimal &val, const string &s, result &best) const {
        string t = val.to_str() + "=" + s;
        if(hand(h).pqkable(t)) best = {val, t};
    }

    // k 段目以降を調べる．[lo, hi) は分割する段だけで使う，残りの段の位置の範囲
    void small_sub(small_state &st, int k, uint64_t lo, uint64_t hi, const fixed_decimal &val, double f, uint64_t cnt, result &best) const {
        const table_type &t = terms[st.digits[k]];
        double best_f = best.val.to_double() * (1 - EPS);

        if(k == st.n - 1) {
            lo = 0;
            for(int j = 0; j < k; j++) if(st.digits[j] == st.digits[k]) lo = max<size_t>(lo, st.index[j]);
            lo = max<size_t>(lo, lower_bound(t.approx.begin(), t.approx.end(), best_f / f) - t.approx.begin());
            auto get_a = [&]() -> const fixed_decimal & { return val; };
            scan(val.v[0], val.v[1], get_a, f, cnt, t, lo, best, best.val.digits(), [&](size_t i, const fixed_decimal &next) {
                string s;
                for(int j = 0; j < k; j++) s += string(terms[st.digits[j]].str(st.index[j])) + "*";
                update(next, s + t.str(i), best);
                return true;
            });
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
            large_prime(2, list, best.val.to_double() * (1 - EPS), best.val.digits(), best);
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
        //best の近似値と桁数はブロックごとに1回だけ求める．途中で best が上がっても，範囲が広くなるだけで正しい
        double best_f = best.val.to_double() * (1 - EPS);
        int best_digits = best.val.digits();
        for(size_t i = 0; i < composite.size(); i++) if(!composite[i]) large_prime(lo + 2 * i, list, best_f, best_digits, best);
    }

    // p は小さい素因数を持たないことだけ確認済み．素数判定は重いので最後に行う
    // best_f と best_digits は，best (それより前の小さい best でもよい) の近似値 (1 - EPS 倍) と桁数
    void large_prime(uint64_t p, const vector<shape> &list, double best_f, int best_digits, result &best) const {
        uint64_t p_cnt = p < DEC_BASE ? digit_count(p) : count9(p % DEC_BASE) + digit_count(p / DEC_BASE);
        if(!possible(p_cnt)) return;

        //p^a は，ほとんどの場合に前判定で使う下位18桁 (pl0, pl1) だけを計算し，全桁は必要になったときに計算する
        uint64_t p0 = p % DEC_BASE, p1 = p / DEC_BASE;
        uint32_t pl0 = 1, pl1 = 0;
        fixed_decimal pa;
        double pa_f = 1;
        int a = 0, pa_a = -1; //pa は p^pa_a
        auto get_pa = [&]() -> const fixed_decimal & {
            if(pa_a != a) {
                pa = 1;
                for(int k = 0; k < a; k++) pa = pa.mul_small(p);
                pa_a = a;
            }
            return pa;
        };
        bool prime_checked = false, composite = false;
        for(const shape &sh : list) {
            while(a < sh.a) {
                pa_f *= p;
                if(pa_f > limit_f) return;
                uint64_t s = pl0 * p0;
                uint64_t s1 = s / DEC_BASE + pl0 * p1 + pl1 * p0;
                pl0 = s % DEC_BASE;
                pl1 = s1 % DEC_BASE;
                a++;
            }
            //pa_f の相対誤差は丸め a 回分 (a は70以下) で，REL より十分小さい
            const table_type &t = rests[sh.rest];
            double lo_f = best_f / pa_f;
            size_t i = t.size() == 1 ? 0 : lower_bound(t.approx.begin(), t.approx.end(), lo_f) - t.approx.begin();
            scan(pl0, pl1, get_pa, pa_f, p_cnt + sh.cnt, t, i, best, best_digits, [&](size_t j, const fixed_decimal &val) {
                if(!prime_checked) {
                    prime_checked = true;
                    composite = !is_prime_64(p);
                }
                if(composite) return false;
                string s = string(t.str(j)) + (sh.rest ? "*" : "") + to_string(p) + (sh.a > 1 ? "^" + sh.e : "");
                update(val, s, best);
                return true;
            });
            if(composite) return;
        }
    }
};
