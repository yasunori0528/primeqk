#include "head.h"
#include <omp.h>
#include <parallel/algorithm>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include "max_composite_leaf.h"
#include "max_composite_engine.h"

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
    // lower : これ以下の合成数は調べなくてよい．rests を窓に届く値の範囲だけにし，窓に届かない unit を除くのに使う
    //         unit の番号が変わらないように，桁の途中で再開するときも同じ値 (この桁を始めたときの最大) を渡す
    // stored_digits : 冪を表に持つ素数の桁数の上限．小さい素数のうちこれより大きいものの冪は，表に持たず，素数のビット配列からその場で作る
    // small_digits : 小さい素数の桁数の上限．0 なら d/2 (21桁は 11)．テストで変える
    max_composite_search(hand h_, int d_, double work_ = 3e7, const fixed_decimal &lower_ = fixed_decimal(), int stored_digits = 8, int small_digits = 0)
        : h(h_), d(d_), work(work_), lower(lower_) {
        max_d = h.max_natural().second;
        assert(2 <= d && d < max_d && d <= 21 && max_d <= 73);
        J = small_digits > 0 ? small_digits : d / 2 + (d >= 21 ? 1 : 0);
        assert(d / 2 <= J && J < d && J <= 11);
        B = max(1, min(stored_digits, J));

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
        //エンジン (GPU など) に渡す，同じ値
        for(int i = 0; i < 1000; i++) lc.table[i] = table[i];
        for(int i = 0; i < 80; i++) {
            lc.p10[i] = p10[i];
            lc.p10_inv[i] = p10_inv[i];
        }
        lc.bias_even = bias_even;
        lc.bias_odd = bias_odd;
        lc.limit_f = limit_f;
        lc.joker = joker;

        exp_list = calc_exp_list(max_d * 4);
        calc_terms();
        calc_units();
        calc_rests();

        for(uint32_t p = 3; p < 65536; p += 2) if(is_prime_64(p)) sieve_primes.push_back(p);
    }

    // この桁数で出せる合成数は upper_limit() 未満
    const fixed_decimal &upper_limit() const { return limit; }

    // 小さい素数の積の最後の段 (表から選ぶもの) と大きい素数の部分の葉の判定を，エンジン e (GPU など) で行う．nullptr なら CPU で調べる
    // 表をエンジンに渡すので，桁ごとに1回呼ぶ．見つかる合成数は変わらない
    void use_engine(max_composite_engine *e) {
        engine = e;
        if(!e) return;
        e->begin(lc, d + 1 + rests.size(), sieve_primes);
        for(int k = 0; k <= d; k++) {
            max_composite_engine_table t = engine_table(terms[k].table);
            e->load_table(k, t);
        }
        for(size_t i = 0; i < rests.size(); i++) {
            max_composite_engine_table t = engine_table(rests[i]);
            e->load_table(d + 1 + i, t);
        }
    }

    // 大きい素数は 2^64 未満 (19桁以下) だけを調べる．20桁以上の素数を使う合成数が lower を超えうるなら false (その場合は探索できない)
    bool large_complete() const {
        double lower_f = lower.to_double();
        for(int j = 20; j <= d - 1; j++) {
            double lo_a = 1, hi_a = 1;
            for(int a = 1; a < int(exp_list.size()); a++) {
                lo_a *= p10[j - 1];
                hi_a *= p10[j];
                if(lo_a > limit_f) break;
                for(const expression &e : exp_list[a]) {
                    int rest = d - j - e.d;
                    if(rest < 0 || (a == 1 && rest == 0)) continue;
                    //d <= 21 なので rest は1以下．素因数場が1桁の積は1桁の素数
                    if(rest > 1 || hi_a * (rest == 1 ? 10 : 1) > lower_f) return false;
                }
            }
        }
        return true;
    }

    // 表の大きさ (表示用)
    string summary() const {
        size_t n = 0, m = 0;
        for(const term_list &t : terms) n += t.table.size();
        for(const table_type &t : rests) m += t.size();
        ostringstream s;
        s << "小さい素数 " << J << "桁以下 (表は " << B << "桁以下), 表の項目 " << n << " + " << m << ", 素数のビット配列 " << fixed << setprecision(2) << prime_bits.size() * 8 / 1e9 << "GB";
        return s.str();
    }

    // 小さい素数 (small_digits 桁以下) だけの積．unit ごとに 0 <= i < small_size(unit) を分割して調べる
    // i は，選ぶ冪の番号を先頭から何段か並べたもの．計算量の多い unit ほど段数を増やして細かく分ける
    int small_units() const { return units.size(); }
    uint64_t small_size(int unit) const {
        uint64_t r = 1;
        for(int k = 0; k < split_depth(unit); k++) {
            bool overflow = __builtin_mul_overflow(r, level_size(units[unit][k]), &r);
            assert(!overflow && r < (uint64_t(1) << 62));
        }
        return r;
    }

    // 一度に調べる i の個数の目安
    uint64_t small_width(int unit) const {
        return max<double>(small_min_width(unit), min(work / rest_work(unit, split_depth(unit)), 1e18));
    }

    // 一度に調べる i の個数の下限．最後の段が列で，その1つ前の段を1つずつに分けているときは，
    // 最後の段をまとめて調べられるように (flush を参照)，1つ前の段で何個か (最大 BATCH 個) 選べる幅にする
    // 1回の組み合わせの数が work の10倍程度までになるようにする
    uint64_t small_min_width(int unit) const {
        const vector<level_t> &u = units[unit];
        int n = u.size();
        if(n < 2 || u[n - 1].src < 0 || split_depth(unit) != n - 1) return 1;
        double m = max(1.0, min<double>(BATCH, work * 10 / window_work(u[n - 1])));
        const level_t &l = u[n - 2];
        //列なら，番号 (奇数) のうち素数は 2/ln(p) 程度
        return l.src < 0 ? uint64_t(m) : uint64_t(m * log(double(terms[l.k].big[l.src].p_hi)) / 2);
    }

    // 先頭の1段だけで表した位置 (以前の checkpoint.txt の形式) を i に直す
    uint64_t small_position(int unit, uint64_t first) const {
        if(units[unit].size() == 1) return first;
        uint64_t size = level_size(units[unit][0]);
        return size == 0 ? 0 : first * (small_size(unit) / size);
    }

    void search_small(int unit, uint64_t lo, uint64_t hi, result &best) const {
        const vector<level_t> &u = units[unit];
        small_state st;
        st.n = u.size();
        st.levels = u;
        st.index.assign(st.n, 0);
        st.rest_min.assign(st.n, 1);
        st.rest_max.assign(st.n, 1);
        for(int k = 0; k < st.n; k++) if(level_size(u[k]) == 0) return;
        for(int k = st.n - 2; k >= 0; k--) {
            st.rest_min[k] = st.rest_min[k + 1] * level_min(u[k + 1]);
            st.rest_max[k] = st.rest_max[k + 1] * level_max(u[k + 1]);
        }
        st.stride.assign(split_depth(unit), 1);
        for(int k = int(st.stride.size()) - 2; k >= 0; k--) st.stride[k] = st.stride[k + 1] * level_size(u[k + 1]);
        if(lo < hi) small_sub(st, 0, lo, hi, fixed_decimal(1), 1, 0, best);
        if(engine) flush_tasks(st, best);
    }

    // 大きい素数 (small_digits+1 桁以上) を1つだけ使うもの
    uint64_t large_begin() const { return power10(J); }
    uint64_t large_end() const { return power10(large_digits()); }

    void search_large(uint64_t lo, uint64_t hi, result &best) const {
        if(engine) {
            search_large_engine(lo, hi, best);
            return;
        }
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

    // 表に持たない冪の列 : j 桁の素数 p の p^a (指数の書き方 e)．p は素数のビット配列から取り出す
    // 番号は p_lo からの奇数の番号 (p = p_lo + 2 * 番号)．素数でない番号は空いている．p の順なので値の順
    struct series {
        int j, a;
        string e; //a = 1 なら空
        uint64_t e_cnt;
        uint64_t p_lo, p_hi; //p_lo <= p < p_hi (p_lo は奇数)
        uint64_t offset = 0; //term_list の中での先頭の番号
        uint64_t count() const { return (p_hi - p_lo + 1) / 2; }
    };

    // 素因数場が k 桁の，小さい素数の冪 (表と列)
    // search_small は unit の段ごとに表か列の1つから選ぶ．rests を作るときはまとめて扱い，番号を表 (table) の項目に続けて列 (big) ごとに振る
    // 同じ桁数の冪を番号の順に選んで重複を防ぐので，番号の順は値の順でなくてよい
    struct term_list {
        table_type table;
        vector<series> big;
        uint64_t total = 0;
        double min_f = 0, max_f = 0; //近似値の下限と上限 (上限は窓に届くものについて)
        uint64_t size() const { return total; }
        bool empty() const { return total == 0; }
    };

    // 最後の段の列をまとめて調べるために，最後の1つ前までで選んだものをためる (flush を参照)
    struct batch_entry {
        fixed_decimal val; //選んだ分の積
        double f;
        uint64_t cnt;
        uint64_t index; //最後の1つ前の段の番号
        uint64_t start; //最後の段で選べる番号の下限
        uint64_t p_lo = 0, p_hi = 0; //列の中で，まだ調べていない p の範囲
        int n = 0; //scan の n
    };

    // 列の素数 p について，p^a の近似値，下の2つの桁，p^a の素因数場の数字の個数
    struct power_info {
        uint64_t p;
        double f;
        uint32_t b0, b1;
        uint64_t cnt;
        bool full; //small_state::pa に p^a の全体を計算したか
    };

    // unit の1段 : 素因数場が k 桁の冪を，表 (src < 0) または列 terms[k].big[src] から選ぶ
    struct level_t {
        int k, src;
        bool operator==(const level_t &o) const { return k == o.k && src == o.src; }
    };

    struct small_state {
        int n;
        vector<level_t> levels;
        vector<uint64_t> index;
        vector<double> rest_min, rest_max; //残りの積の最小と最大
        vector<uint64_t> stride; //分割する段について，番号を1進めたときの位置の差
        vector<batch_entry> batch;
        vector<power_info> buf;
        vector<fixed_decimal> pa; //pa[i] : buf[i] の p^a (必要になったときに計算する)
        vector<mcl::leaf_task> tasks; //エンジンで調べる最後の段 (flush_tasks を参照)
        vector<uint64_t> paths; //tasks ごとの，最後の1つ前の段までの番号 (st.index)
    };

    // 大きい素数 p の使い方 : p^a (指数の書き方 e) と，素因数場が rest 桁の積
    struct shape {
        int a, rest;
        string e;
        uint64_t cnt;
    };

    hand h;
    int d, max_d;
    int J, B; //小さい素数の桁数の上限，冪を表に持つ素数の桁数の上限
    double work;
    fixed_decimal lower;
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
    vector<term_list> terms; //terms[i] : 小さい素数の冪で i 桁のもの
    vector<table_type> rests; //rests[i] : 小さい素数の積で i 桁のもの (大きい素数に掛ける)
    vector<vector<level_t>> units; //unit ごとの，冪を選ぶ段 (選ぶ順)
    vector<uint32_t> sieve_primes;
    //[bits_base, bits_end) の奇数が，素数で単独で出せるか．ビット i は bits_base + 2i + 1
    uint64_t bits_base = 0, bits_end = 0;
    vector<uint64_t> prime_bits;
    //エンジン (GPU など) で葉を判定するとき (use_engine を参照)．CPU の探索の速さが変わらないように，メンバーの最後に置く
    mcl::consts lc; //数字の判定に使う値 (p10, table などと同じ)
    max_composite_engine *engine = nullptr;

    // 先頭の depth 段を決めたあとの組み合わせの数の上限 (の目安)
    double rest_work(int unit, int depth) const {
        const vector<level_t> &u = units[unit];
        int n = u.size();
        double r = max(1.0, level_work(u[n - 1]));
        for(int k = depth; k < n - 1; k++) r *= max(1.0, level_work(u[k]));
        return r;
    }

    // 段で選べる冪の数 (の目安)．列は，番号 (奇数) のうち素数は 2/ln(p) 程度
    double level_work(const level_t &l) const {
        if(l.src < 0) return terms[l.k].table.size();
        const series &s = terms[l.k].big[l.src];
        return s.count() * 2 / log(double(s.p_hi));
    }

    // 最後の段が列 l のとき，1つ前までの選び方1つあたりに調べる冪の数 (の目安)
    // 積が窓 [lower, limit) に入る p は，p^a の範囲が limit / lower 倍の区間にあるもの
    double window_work(const level_t &l) const {
        const series &s = terms[l.k].big[l.src];
        double lower_f = lower.to_double();
        if(!(lower_f > 0)) return level_work(l);
        double ratio = pow(limit_f / lower_f, 1.0 / s.a);
        return min(level_work(l), double(s.p_hi) * (1 - 1 / ratio) / log(double(s.p_hi)));
    }

    uint64_t level_size(const level_t &l) const {
        return l.src < 0 ? terms[l.k].table.size() : terms[l.k].big[l.src].count();
    }

    // 段で選べる冪の近似値の下限と上限 (上限は窓に届くものについて)
    double level_min(const level_t &l) const {
        const table_type &t = terms[l.k].table;
        if(l.src < 0) return t.empty() ? HUGE_VAL : t.approx[0];
        const series &s = terms[l.k].big[l.src];
        return pow_f(s.p_lo - 1, s.a);
    }
    double level_max(const level_t &l) const {
        const table_type &t = terms[l.k].table;
        if(l.src < 0) return t.empty() ? 0 : t.approx.back();
        const series &s = terms[l.k].big[l.src];
        return min(limit_f, pow_f(s.p_hi, s.a));
    }

    string level_str(const level_t &l, uint64_t i) const {
        if(l.src < 0) return terms[l.k].table.str(i);
        const series &s = terms[l.k].big[l.src];
        uint64_t p = s.p_lo + 2 * i;
        return s.a == 1 ? to_string(p) : to_string(p) + "^" + s.e;
    }

    // unit を作る．素因数場の桁数の分け方ごとに，各部分の冪を表から選ぶか，どの列から選ぶかを決める
    // 表から選ぶ部分は今まで通り，2番目に大きいものから選び，最大のものを最後に範囲を絞ってまとめて調べる
    // 列から選ぶ部分は先に選ぶ．列の p ごとに，表の範囲をまとめて調べることになり，p^a の計算が葉の数より少なくて済む
    // すべて列から選ぶなら，1つ前までの選び方1つあたりに調べる p の数が最も少ない列を最後に選ぶ
    // 列がなければ (17桁以下の山札)，unit は素因数場の分け方と同じ順に並ぶ
    void calc_units() {
        vector<vector<int>> list;
        vector<int> v;
        partitions(d, d, v, list);
        vector<level_t> chosen;
        for(const vector<int> &u : list) choose_sources(u, chosen);
    }

    // 同じ桁数の部分には，源 (表を -1，列を番号) を昇順に選ぶ (重複を許す)
    void choose_sources(const vector<int> &u, vector<level_t> &chosen) {
        size_t i = chosen.size();
        if(i == u.size()) {
            add_unit(chosen);
            return;
        }
        int k = u[i], from = i > 0 && u[i - 1] == k ? chosen.back().src : -1;
        for(int src = from; src < int(terms[k].big.size()); src++) {
            chosen.push_back({k, src});
            choose_sources(u, chosen);
            chosen.pop_back();
        }
    }

    void add_unit(const vector<level_t> &chosen) {
        vector<level_t> big, stored;
        for(const level_t &l : chosen) (l.src < 0 ? stored : big).push_back(l);
        if(!big.empty()) {
            //列を使うもののうち，積が窓に届かないものは除く (unit の番号が変わらないように，lower は桁の途中で変えない)
            double lo = 1, hi = 1;
            for(const level_t &l : chosen) {
                lo *= level_min(l);
                hi *= level_max(l);
            }
            if(lo > limit_f || hi < lower.to_double() * (1 - EPS)) return;
        }
        vector<level_t> order = big;
        if(stored.empty()) {
            //すべて列なら，1つ前までの選び方1つあたりに調べる p の数が最も少ないものを最後に選ぶ
            size_t last = 0;
            for(size_t i = 1; i < big.size(); i++) if(window_work(big[i]) < window_work(big[last])) last = i;
            order.erase(order.begin() + last);
            order.push_back(big[last]);
        } else {
            for(size_t i = 1; i < stored.size(); i++) order.push_back(stored[i]);
            order.push_back(stored[0]);
        }
        units.push_back(order);
    }

    // 位置を表すのに使う段数．最後に選ぶものは分割しない．位置の数は 2^62 未満にする
    int split_depth(int unit) const {
        const vector<level_t> &u = units[unit];
        int n = int(u.size()) - 1, k = min(n, 1);
        double positions = n >= 1 ? level_size(u[0]) : 1;
        while(k < n && rest_work(unit, k) > work && positions * level_size(u[k]) < 4e18) positions *= level_size(u[k++]);
        return k;
    }

    static uint64_t power10(int n) {
        uint64_t r = 1;
        while(n--) r *= 10;
        return r;
    }

    // 大きい素数の桁数の上限 (2^64 未満)
    int large_digits() const { return min(d - 1, 19); }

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

    static fixed_decimal pow_fd(uint64_t p, int a) {
        fixed_decimal r = 1;
        for(int k = 0; k < a; k++) r = r.mul_small(p);
        return r;
    }

    static double pow_f(uint64_t p, int a) {
        double r = 1;
        for(int k = 0; k < a; k++) r *= p;
        return r;
    }

    // p^a の下の2つの桁 (10^9 進)．p < 10^18
    static void low_power(uint64_t p, int a, uint32_t &l0, uint32_t &l1) {
        uint64_t p0 = p % DEC_BASE, p1 = p / DEC_BASE, x0 = 1, x1 = 0;
        for(int k = 0; k < a; k++) {
            uint64_t s = x0 * p0;
            uint64_t s1 = s / DEC_BASE + x0 * p1 + x1 * p0;
            x0 = s % DEC_BASE;
            x1 = s1 % DEC_BASE;
        }
        l0 = x0;
        l1 = x1;
    }

    // p^a >= x となる p の下限 (これ以上から調べれば足りる値．小さめに丸める)
    static uint64_t root_floor(double x, int a) {
        if(!(x > 1)) return 0;
        double r = pow(x, 1.0 / a) * (1 - 1e-9);
        return r >= 1.8e19 ? UINT64_MAX / 2 : uint64_t(r);
    }

    // p^a <= x となる p の上限より大きい値 (大きめに丸める)
    static uint64_t root_ceil(double x, int a) {
        double r = pow(x, 1.0 / a) * (1 + 1e-9) + 2;
        return r >= 1.8e19 ? UINT64_MAX / 2 : uint64_t(r);
    }

    // p の数字の個数 (p < 10^18)
    uint64_t p_count(uint64_t p) const {
        if(p >= DEC_BASE) return count9(p % DEC_BASE) + count_upto9(p / DEC_BASE);
        return count_upto9(p);
    }

    // 9桁以下の x の数字の個数 (先頭の 0 は数えない)
    uint64_t count_upto9(uint32_t x) const {
        if(x >= 100000000) return count9(x);
        uint64_t r = 0;
        for(; x >= 1000; x /= 1000) r += table[x % 1000];
        return r + digit_count(uint64_t(x));
    }

    void calc_terms() {
        terms.resize(d + 1);
        //表に持つ冪 : 10^B 未満の素数をエラトステネスの篩で求める．奇数だけを持ち，composite[i] は 2i+1 (i = 0 は 2 として使う)
        uint64_t end = power10(B);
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
            terms[k].table.merge(parts);
            terms[k].table.finish();
        }

        //B+1 桁から J 桁の素数の冪は，列として持つ (最小の p^a が limit 未満になるもの)
        for(int j = B + 1; j <= J; j++) {
            double lo_a = 1;
            for(int a = 1; a < int(exp_list.size()); a++) {
                lo_a *= p10[j - 1];
                if(lo_a > limit_f) break;
                for(const expression &e : exp_list[a]) {
                    int k = j + e.d;
                    if(k <= d) terms[k].big.push_back({j, a, e.s, digit_count(e.s), power10(j - 1) + 1, power10(j)});
                }
            }
        }
        for(term_list &t : terms) {
            t.total = t.table.size();
            t.min_f = t.table.empty() ? HUGE_VAL : t.table.approx[0];
            t.max_f = t.table.empty() ? 0 : t.table.approx.back();
            for(series &s : t.big) {
                s.offset = t.total;
                t.total += s.count();
                t.min_f = min(t.min_f, pow_f(s.p_lo - 1, s.a));
                t.max_f = max(t.max_f, min(limit_f, pow_f(s.p_hi, s.a)));
            }
        }
        if(B < J) calc_prime_bits();
    }

    // [10^B, 10^J) の奇数の素数のうち，単独で出せるもののビット配列を作る (区間ごとに並列に篩う)
    void calc_prime_bits() {
        bits_base = power10(B);
        bits_end = power10(J);
        uint64_t n = (bits_end - bits_base) / 2;
        prime_bits.assign((n + 63) / 64, 0);
        uint64_t root = 1;
        while(root * root < bits_end) root++;
        vector<uint32_t> base;
        {
            vector<char> c(root + 1);
            for(uint64_t q = 3; q <= root; q += 2) {
                if(c[q]) continue;
                base.push_back(q);
                for(uint64_t m = q * q; m <= root; m += 2 * q) c[m] = 1;
            }
        }
        const uint64_t SEG = 1 << 14; //区間の語 (64bit) の数
        uint64_t words = prime_bits.size();
#pragma omp parallel
        {
            hand g = h;
#pragma omp for schedule(dynamic, 1)
            for(uint64_t w0 = 0; w0 < words; w0 += SEG) {
                uint64_t w1 = min(words, w0 + SEG), i0 = w0 * 64, i1 = min(n, w1 * 64);
                uint64_t *seg = prime_bits.data() + w0;
                for(uint64_t w = w0; w < w1; w++) seg[w - w0] = ~uint64_t(0);
                if(i1 < w1 * 64) seg[w1 - 1 - w0] = (uint64_t(1) << (i1 - (w1 - 1) * 64)) - 1;
                uint64_t x_lo = bits_base + 2 * i0 + 1, x_hi = bits_base + 2 * i1; //[x_lo, x_hi) の奇数
                for(uint64_t q : base) {
                    if(q * q >= x_hi) break;
                    uint64_t x = max(q * q, (x_lo + q - 1) / q * q);
                    if(x % 2 == 0) x += q;
                    for(uint64_t i = (x - bits_base - 1) / 2 - i0; i < i1 - i0; i += q) seg[i >> 6] &= ~(uint64_t(1) << (i & 63));
                }
                for(uint64_t w = w0; w < w1; w++) {
                    for(uint64_t m = seg[w - w0]; m; m &= m - 1) {
                        int b = __builtin_ctzll(m);
                        uint64_t p = bits_base + 2 * (w * 64 + b) + 1;
                        if(!possible(p_count(p)) || !g.pqkable(to_string(p))) seg[w - w0] &= ~(uint64_t(1) << b);
                    }
                }
            }
        }
    }

    // ビット配列の素数 p (lo <= p < hi) ごとに f(p) を呼ぶ．f が false を返したらやめる
    template<typename F>
    void for_primes(uint64_t lo, uint64_t hi, F f) const {
        lo = max(lo, bits_base + 1);
        hi = min(hi, bits_end);
        if(lo >= hi) return;
        uint64_t i = (lo - bits_base) / 2, e = (hi - bits_base) / 2; //ビットの番号 [i, e)
        for(uint64_t w = i >> 6; w << 6 < e; w++) {
            uint64_t m = prime_bits[w];
            if(w == i >> 6) m &= ~uint64_t(0) << (i & 63);
            uint64_t rest = e - (w << 6);
            if(rest < 64) m &= (uint64_t(1) << rest) - 1;
            for(; m; m &= m - 1) {
                if(!f(bits_base + 2 * ((w << 6) + __builtin_ctzll(m)) + 1)) return;
            }
        }
    }

    // 番号 i の冪の文字列
    string term_str(const term_list &t, uint64_t i) const {
        if(i < t.table.size()) return t.table.str(i);
        for(const series &s : t.big) {
            if(i >= s.offset + s.count()) continue;
            uint64_t p = s.p_lo + 2 * (i - s.offset);
            return s.a == 1 ? to_string(p) : to_string(p) + "^" + s.e;
        }
        assert(false);
        return "";
    }

    // 番号が [lo, hi) で，近似値が [lo_v, hi_v] に入りうる冪ごとに，番号の順に f(番号, 値, 近似値) を呼ぶ
    template<typename F>
    void for_each_term(const term_list &tl, uint64_t lo, uint64_t hi, double lo_v, double hi_v, F f) const {
        const table_type &t = tl.table;
        if(lo < t.size()) {
            size_t i = max<size_t>(lo, lower_bound(t.approx.begin(), t.approx.end(), lo_v) - t.approx.begin());
            for(; i < min<uint64_t>(hi, t.size()); i++) {
                if(t.approx[i] > hi_v) break;
                f(i, t.items[i].val, t.approx[i]);
            }
        }
        for(const series &s : tl.big) {
            uint64_t b = max(lo, s.offset), e = min(hi, s.offset + s.count());
            if(b >= e) continue;
            for_primes(max(s.p_lo + 2 * (b - s.offset), root_floor(lo_v, s.a)), s.p_lo + 2 * (e - s.offset), [&](uint64_t p) {
                double v = pow_f(p, s.a);
                if(v > hi_v) return false;
                f(s.offset + (p - s.p_lo) / 2, pow_fd(p, s.a), v);
                return true;
            });
        }
    }

    void calc_rests() {
        int max_rest = max(0, d - J - 1);
        rests.assign(max_rest + 1, table_type());
        rests[0].add(fixed_decimal(1), "");
        rests[0].finish();

        //j 桁の大きい素数 p の p^a に掛ける積 r は，[lower / (10^j)^a, limit / (10^(j-1))^a) に入るものだけを使う
        //r の素因数場の桁数ごとに，形ごとの範囲の和集合を求める
        double lower_f = lower.to_double() * (1 - EPS);
        vector<vector<pair<double, double>>> range(max_rest + 1);
        for(int j = J + 1; j <= large_digits(); j++) {
            double lo_a = 1, hi_a = 1;
            for(int a = 1; a < int(exp_list.size()); a++) {
                lo_a *= p10[j - 1];
                hi_a *= p10[j];
                if(lo_a > limit_f) break;
                for(const expression &e : exp_list[a]) {
                    int i = d - j - e.d;
                    if(1 <= i && i <= max_rest) range[i].push_back({lower_f / hi_a * (1 - EPS), limit_f / lo_a * (1 + EPS)});
                }
            }
        }

        int threads = omp_get_max_threads();
        for(int i = 1; i <= max_rest; i++) {
            sort(range[i].begin(), range[i].end());
            vector<pair<double, double>> iv;
            for(auto &x : range[i]) {
                if(!iv.empty() && x.first <= iv.back().second) iv.back().second = max(iv.back().second, x.second);
                else iv.push_back(x);
            }
            if(!iv.empty()) {
                vector<vector<int>> list;
                vector<int> v;
                partitions(i, i, v, list);
                vector<table_type> local(threads);
                for(const vector<int> &u : list) rest_products(u, iv, local);
                vector<table_type *> parts;
                for(table_type &l : local) parts.push_back(&l);
                rests[i].merge(parts);
            }
            rests[i].finish();
        }
    }

    // 素因数場が u[0] 桁, u[1] 桁, ... の冪の積のうち，値が iv に入るものを local (スレッドごと) に加える
    void rest_products(const vector<int> &u, const vector<pair<double, double>> &iv, vector<table_type> &local) const {
        int n = u.size();
        for(int k : u) if(terms[k].empty()) return;
        vector<double> rmin(n, 1), rmax(n, 1); //rmin[k], rmax[k] : k 番目より後の冪の積の最小と最大
        for(int k = n - 1; k >= 1; k--) {
            rmin[k - 1] = rmin[k] * terms[u[k]].min_f;
            rmax[k - 1] = rmax[k] * terms[u[k]].max_f;
        }
        const term_list &t = terms[u[0]];
        double lo = iv.front().first / rmax[0], hi = min(iv.back().second, limit_f) / rmin[0];
        //最初の冪の番号の範囲を区切り，並列に調べる
        vector<pair<uint64_t, uint64_t>> blocks;
        auto add = [&](uint64_t b, uint64_t e) {
            for(; b < e; b += 256) blocks.push_back({b, min(e, b + 256)});
        };
        {
            const vector<double> &a = t.table.approx;
            add(lower_bound(a.begin(), a.end(), lo) - a.begin(), upper_bound(a.begin(), a.end(), hi) - a.begin());
        }
        for(const series &s : t.big) {
            uint64_t pb = max(s.p_lo, root_floor(lo, s.a)), pe = min(s.p_hi, root_ceil(hi, s.a));
            if(pb < pe) add(s.offset + (pb - s.p_lo) / 2, s.offset + (pe - s.p_lo + 1) / 2);
        }
        bool same = n > 1 && u[0] == u[1];
#pragma omp parallel num_threads(local.size())
        {
            hand g = h;
            table_type &out = local[omp_get_thread_num()];
#pragma omp for schedule(dynamic, 1)
            for(size_t b = 0; b < blocks.size(); b++) {
                for_each_term(t, blocks[b].first, blocks[b].second, lo, hi, [&](uint64_t i, const fixed_decimal &val, double f) {
                    rest_sub(g, u, rmin, rmax, iv, 1, same ? i : 0, val, f, term_str(t, i), out);
                });
            }
        }
    }

    // 積を u[k] 桁, u[k+1] 桁, ... の冪の順に選ぶ (val, f, s は選んだ分の積，近似値，文字列)．start は選べる番号の下限
    void rest_sub(hand &g, const vector<int> &u, const vector<double> &rmin, const vector<double> &rmax, const vector<pair<double, double>> &iv, size_t k, uint64_t start, const fixed_decimal &val, double f, const string &s, table_type &out) const {
        if(k == u.size()) {
            if(!(val < limit)) return;
            for(const auto &x : iv) {
                if(x.first <= f && f <= x.second) {
                    out.add(val, s);
                    return;
                }
            }
            return;
        }
        const term_list &t = terms[u[k]];
        bool same = k + 1 < u.size() && u[k] == u[k + 1];
        double lo = iv.front().first / f / rmax[k], hi = min(iv.back().second, limit_f) / f / rmin[k];
        for_each_term(t, start, t.size(), lo, hi, [&](uint64_t i, const fixed_decimal &v, double vf) {
            string next = s + "*" + term_str(t, i);
            if(!g.pqkable(next)) return;
            rest_sub(g, u, rmin, rmax, iv, k + 1, same ? i : 0, val * v, f * vf, next, out);
        });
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

    // 近似値 nf の桁数 (の推定．leaf で nf が増えるにつれて直す)
    int digits_estimate(double nf) const {
        int e;
        frexp(nf, &e);
        int n = max(1, int((e - 1) * 0.30102999566398120));
        while(n > 1 && nf < p10[n - 1]) n--;
        return n;
    }

    // 積 a * b の判定．a0, a1 と b0, b1 は下の2つの桁 (10^9 進)，get_a(), get_b() は全体を返す (必要になったときだけ呼ぶ)
    // nf は積の近似値，n は桁数の推定 (nf の昇順に呼ぶと，呼ぶたびに直す)，c は素因数場の数字の個数
    // full は必ず9桁ある桁 (10^9 進) の個数，pre は上下の桁で先に判定するか (scan を参照)
    // 窓に入り，数字の判定を通るなら，next に積を入れて true を返す
    // 判定の方法は scan と同じ．flush で使う
    //
    // エンジン (GPU など) は同じ内容の mcl::leaf (max_composite_leaf.h) を使う．CPU の探索は，速さのため (共通にすると大きい素数の部分が約4%遅くなった) こちらと scan を使う．
    // 変えるときは3つとも変え，test_max_composite_engine で結果が同じか確かめる
    template<typename GA, typename GB>
    __attribute__((always_inline)) inline bool leaf(uint32_t a0, uint32_t a1, GA get_a, uint32_t b0, uint32_t b1, GB get_b, double nf, int &n, uint64_t c, int full, bool pre, const result &best, fixed_decimal &next) const {
        uint32_t r[DEC_LIMBS];
        uint64_t s = uint64_t(a0) * b0;
        r[0] = s % DEC_BASE;
        s = s / DEC_BASE + uint64_t(a0) * b1 + uint64_t(a1) * b0;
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
            if(!possible(cc)) return false;
        }

        //残りの桁を下から計算し，必ず9桁ある桁は18桁ごとに判定する
        const fixed_decimal &a = get_a();
        const fixed_decimal &bv = get_b();
        const uint32_t *b = bv.v;
        int na = a.size(), nr = min(DEC_LIMBS, na + bv.size());
        for(int k = 0; k < nr; k++) {
            if(k >= 2) {
                s = carry;
                for(int j = max(0, k - DEC_LIMBS + 1); j <= min(k, na - 1); j++) s += uint64_t(a.v[j]) * b[k - j];
                r[k] = s % DEC_BASE;
                carry = s / DEC_BASE;
            }
            if(k < full) {
                c += count9(r[k]);
                if(k % 2 == 1 && !possible(c)) return false;
            }
        }
        int top = nr - 1;
        while(top > 0 && r[top] == 0) top--;
        for(int k = full; k < top; k++) c += count9(r[k]);
        if(top >= full) c += digit_count(uint64_t(r[top]));
        if(!possible(c)) return false;
        for(int k = 0; k < DEC_LIMBS; k++) next.v[k] = k < nr ? r[k] : 0;
        return in_range(next, best);
    }

    // a * t.items[i] (i = lo, lo+1, ...) のうち，窓に入り，数字の判定を通るものごとに pass(i, 積) を呼ぶ
    // a0, a1 は a の下の2つの桁 (10^9 進)，get_a() は a を返す (必要になったときだけ呼ぶ)．
    // f は a の近似値．cnt は素因数場の数字の個数．pass が false を返したらやめる
    // best_digits は best の桁数 (それより前の，小さい best の桁数でもよい．判定が弱くなるだけで，結果は変わらない)
    //
    // ほとんどの積は数字の判定で落ちるので，安く求まる下位18桁 (10^9 進の下の2つ) と上位12桁 (近似値から) で先に判定し，
    // 通ったものだけ残りの桁を下から計算する
    // (leaf と同じ処理だが，leaf を呼ぶ形にすると大きい素数の部分が約4%遅くなったので，ここに直接書く)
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

    // 最後の段で選べる番号の下限 (同じ桁数の冪は番号の順に選び，重複を防ぐ)
    uint64_t last_start(const small_state &st) const {
        int k = st.n - 1;
        uint64_t start = 0;
        for(int j = 0; j < k; j++) if(st.levels[j] == st.levels[k]) start = max(start, st.index[j]);
        return start;
    }

    // 最後の段で番号 i の冪を選んだ積 next が，数字の判定を通ったとき (st.index は最後の1つ前の段までの番号)
    void found(const small_state &st, uint64_t i, const fixed_decimal &next, result &best) const {
        int k = st.n - 1;
        string s;
        for(int j = 0; j < k; j++) s += level_str(st.levels[j], st.index[j]) + "*";
        update(next, s + level_str(st.levels[k], i), best);
    }

    // 最後の段のうち，表の部分を調べる (val, f, cnt は最後の1つ前までで選んだ分)
    void last_table(small_state &st, const fixed_decimal &val, double f, uint64_t cnt, result &best) const {
        const table_type &t = terms[st.levels[st.n - 1].k].table;
        uint64_t start = last_start(st);
        if(start >= t.size()) return;
        double best_f = best.val.to_double() * (1 - EPS);
        size_t i = max<size_t>(start, lower_bound(t.approx.begin(), t.approx.end(), best_f / f) - t.approx.begin());
        if(engine) {
            add_task(st, val, f, cnt, i, best);
            return;
        }
        auto get_a = [&]() -> const fixed_decimal & { return val; };
        scan(val.v[0], val.v[1], get_a, f, cnt, t, i, best, best.val.digits(), [&](uint64_t j, const fixed_decimal &next) {
            found(st, j, next, best);
            return true;
        });
    }

    static constexpr size_t TASK_BATCH = 1 << 16; //エンジンに一度に渡す最後の段の数の上限

    // 最後の段 (表の i 番目から) をエンジンで調べる task としてためる
    void add_task(small_state &st, const fixed_decimal &val, double f, uint64_t cnt, size_t i, result &best) const {
        int k = st.n - 1;
        const table_type &t = terms[st.levels[k].k].table;
        //積が limit_f を超えない範囲まで (少し広めにとり，超えるものはエンジンが除く)
        size_t e = upper_bound(t.approx.begin(), t.approx.end(), limit_f / f * (1 + 1e-12)) - t.approx.begin();
        if(i >= e) return;
        mcl::leaf_task task;
        for(int j = 0; j < DEC_LIMBS; j++) task.a[j] = val.v[j];
        task.f = f;
        task.cnt = cnt;
        task.lo = i;
        task.hi = e;
        task.table = st.levels[k].k;
        task.pad = 0;
        st.tasks.push_back(task);
        st.paths.insert(st.paths.end(), st.index.begin(), st.index.begin() + k);
        if(st.tasks.size() >= TASK_BATCH) flush_tasks(st, best);
    }

    // st.tasks (エンジンで調べる最後の段) を調べる．数字の判定を通った葉を，CPU で調べたときと同じ順に正確に判定する
    // 今の最大は tasks を作ったときより上がっているかもしれないが，そのときは判定が弱くなるだけで，結果は変わらない
    void flush_tasks(small_state &st, result &best) const {
        if(st.tasks.empty()) return;
        int best_digits = best.val.digits(), full = max(0, best_digits - 1) / 9;
        bool pre = best_digits >= 30;
        vector<mcl::leaf_hit> hits;
        engine->run_tasks(st.tasks.data(), st.tasks.size(), full, pre, hits);
        sort(hits.begin(), hits.end(), [](const mcl::leaf_hit &x, const mcl::leaf_hit &y) { return x.task != y.task ? x.task < y.task : x.i < y.i; });
        int k = st.n - 1;
        const table_type &t = terms[st.levels[k].k].table;
        vector<uint64_t> index = st.index;
        for(const mcl::leaf_hit &h : hits) {
            fixed_decimal a;
            for(int j = 0; j < DEC_LIMBS; j++) a.v[j] = st.tasks[h.task].a[j];
            fixed_decimal next = a * t.items[h.i].val;
            if(!in_range(next, best)) continue;
            for(int j = 0; j < k; j++) st.index[j] = st.paths[h.task * k + j];
            found(st, h.i, next, best);
        }
        st.index = index;
        st.tasks.clear();
        st.paths.clear();
    }

    // エンジンに渡す表 (欄ごとの配列)
    static max_composite_engine_table engine_table(const table_type &t) {
        max_composite_engine_table r;
        size_t n = t.size();
        r.low.resize(n);
        r.limbs.resize(n * DEC_LIMBS);
        r.cnt.resize(n);
        r.approx = t.approx;
        for(size_t i = 0; i < n; i++) {
            const fixed_decimal &v = t.items[i].val;
            r.low[i] = v.v[0] | uint64_t(v.v[1]) << 32;
            for(int j = 0; j < DEC_LIMBS; j++) r.limbs[i * DEC_LIMBS + j] = v.v[j];
            r.cnt[i] = t.items[i].cnt;
        }
        return r;
    }

    static constexpr size_t BATCH = 32; //まとめる数
    static constexpr uint64_t SERIES_BLOCK = 1 << 14; //p を取り出すブロックの幅

    // 最後の段が列のとき，st.batch にためた，最後の1つ前の段までの選び方についてまとめて調べる
    // 近い値のものをまとめると，調べる p の範囲がほぼ重なるので，p をブロックごとに取り出し，p^a の下位の桁などを1回だけ計算して，すべてに使う
    void flush(small_state &st, result &best) const {
        int k = st.n - 1;
        const series &s = terms[st.levels[k].k].big[st.levels[k].src];
        double best_f = best.val.to_double() * (1 - EPS);
        int best_digits = best.val.digits(), full = max(0, best_digits - 1) / 9;
        bool pre = best_digits >= 30;
        fixed_decimal next;
        for(batch_entry &e : st.batch) {
            e.n = 0;
            e.p_lo = max(s.p_lo + 2 * e.start, root_floor(best_f / e.f, s.a));
            e.p_hi = min(s.p_hi, root_ceil(limit_f / e.f, s.a));
        }
        while(true) {
            //残っている範囲の先頭の最小から，ブロックを取る
            uint64_t b = UINT64_MAX, hi = 0;
            for(const batch_entry &e : st.batch) {
                if(e.p_lo >= e.p_hi) continue;
                b = min(b, e.p_lo);
                hi = max(hi, e.p_hi);
            }
            if(b == UINT64_MAX) break;
            uint64_t be = min(hi, b + SERIES_BLOCK);
            st.buf.clear();
            if(s.a == 1) {
                for_primes(b, be, [&](uint64_t p) {
                    st.buf.push_back({p, double(p), uint32_t(p % DEC_BASE), uint32_t(p / DEC_BASE), p_count(p), false});
                    return true;
                });
            } else {
                for_primes(b, be, [&](uint64_t p) {
                    power_info x{p, pow_f(p, s.a), 0, 0, s.e_cnt + p_count(p), false};
                    low_power(p, s.a, x.b0, x.b1);
                    st.buf.push_back(x);
                    return true;
                });
            }
            if(st.pa.size() < st.buf.size()) st.pa.resize(st.buf.size());
            for(batch_entry &e : st.batch) {
                if(e.p_lo >= e.p_hi || e.p_lo >= be) continue;
                auto get_a = [&]() -> const fixed_decimal & { return e.val; };
                size_t i = lower_bound(st.buf.begin(), st.buf.end(), e.p_lo, [](const power_info &x, uint64_t p) { return x.p < p; }) - st.buf.begin();
                for(; i < st.buf.size() && st.buf[i].p < e.p_hi; i++) {
                    power_info &x = st.buf[i];
                    double nf = e.f * x.f;
                    if(nf > limit_f) {
                        e.p_hi = 0;
                        break;
                    }
                    if(nf < best_f) continue;
                    if(e.n == 0) e.n = digits_estimate(nf);
                    auto get_b = [&]() -> const fixed_decimal & {
                        if(!x.full) {
                            st.pa[i] = pow_fd(x.p, s.a);
                            x.full = true;
                        }
                        return st.pa[i];
                    };
                    if(!leaf(e.val.v[0], e.val.v[1], get_a, x.b0, x.b1, get_b, nf, e.n, e.cnt + x.cnt, full, pre, best, next)) continue;
                    if(k > 0) st.index[k - 1] = e.index;
                    found(st, (x.p - s.p_lo) / 2, next, best);
                }
                e.p_lo = max(e.p_lo, be);
            }
        }
        st.batch.clear();
    }

    // k 段目以降を調べる．[lo, hi) は分割する段だけで使う，残りの段の位置の範囲
    void small_sub(small_state &st, int k, uint64_t lo, uint64_t hi, const fixed_decimal &val, double f, uint64_t cnt, result &best) const {
        const level_t &l = st.levels[k];

        if(k == st.n - 1) {
            if(l.src < 0) last_table(st, val, f, cnt, best);
            else {
                st.batch.push_back({val, f, cnt, 0, last_start(st)});
                flush(st, best);
            }
            return;
        }

        double best_f = best.val.to_double() * (1 - EPS);
        bool split = k < int(st.stride.size());
        uint64_t stride = split ? st.stride[k] : 1;
        uint64_t first = 0, last = level_size(l) - 1, first_lo = 0, last_hi = stride;
        if(split) {
            first = lo / stride;
            first_lo = lo % stride;
            last = (hi - 1) / stride;
            last_hi = (hi - 1) % stride + 1;
        }
        uint64_t begin = first, end = min<uint64_t>(last + 1, level_size(l));
        //最後の段が列なら，この段で選んだものをためてまとめて調べる
        bool batch = k == st.n - 2 && st.levels[k + 1].src >= 0;
        auto child = [&](uint64_t i, const fixed_decimal &next, double g, uint64_t next_cnt) {
            st.index[k] = i;
            if(!batch) {
                small_sub(st, k + 1, i == first ? first_lo : 0, i == last ? last_hi : stride, next, g, next_cnt, best);
                return;
            }
            st.batch.push_back({next, g, next_cnt, i, last_start(st)});
            if(st.batch.size() >= BATCH) flush(st, best);
        };

        //同じ段 (同じ桁数で同じ源) からは番号の順に選び，重複を防ぐ
        for(int j = 0; j < k; j++) if(st.levels[j] == l) begin = max(begin, st.index[j]);
        double lo_v = best_f / f / st.rest_max[k];
        if(l.src < 0) {
            const table_type &t = terms[l.k].table;
            for(size_t i = max<size_t>(begin, lower_bound(t.approx.begin(), t.approx.end(), lo_v) - t.approx.begin()); i < end; i++) {
                double g = f * t.approx[i];
                if(g * st.rest_min[k] > limit_f) break;
                uint64_t next_cnt = cnt + t.items[i].cnt;
                if(!possible(next_cnt)) continue;
                child(i, val * t.items[i].val, g, next_cnt);
            }
        } else if(begin < end) {
            const series &s = terms[l.k].big[l.src];
            for_primes(max(s.p_lo + 2 * begin, root_floor(lo_v, s.a)), s.p_lo + 2 * end, [&](uint64_t p) {
                double g = f * pow_f(p, s.a);
                if(g * st.rest_min[k] > limit_f) return false;
                uint64_t next_cnt = cnt + s.e_cnt + p_count(p);
                if(!possible(next_cnt)) return true;
                child((p - s.p_lo) / 2, val * pow_fd(p, s.a), g, next_cnt);
                return true;
            });
        }
        if(batch && !st.batch.empty()) flush(st, best);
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

    // search_large をエンジンで行う．p の桁ごとの区間をまとめて渡す (2 は CPU で調べる)
    void search_large_engine(uint64_t lo, uint64_t hi, result &best) const {
        while(lo < hi) {
            int k = 1;
            while(power10(k) <= lo) k++;
            uint64_t end = min(hi, power10(k)); //[lo, end) はすべて k 桁
            if(lo <= 2 && !shapes(k, lo, end, best).empty()) large_block(k, lo, min<uint64_t>(end, 3), best);
            if(max<uint64_t>(lo, 3) < end) large_engine(k, max<uint64_t>(lo, 3), end, best);
            lo = end;
        }
    }

    // [lo, hi) (k桁，3以上) の大きい素数をエンジンで調べ，数字の判定を通った葉を，CPU で調べたときと同じ順に正確に判定する
    void large_engine(int k, uint64_t lo, uint64_t hi, result &best) const {
        vector<shape> list = shapes(k, lo, hi, best);
        lo |= 1;
        if(list.empty() || lo >= hi) return;
        vector<mcl::large_shape> ls;
        for(const shape &sh : list) ls.push_back({uint32_t(sh.a), uint32_t(d + 1 + sh.rest), sh.cnt});
        double best_f = best.val.to_double() * (1 - EPS);
        int best_digits = best.val.digits(), full = max(0, best_digits - 1) / 9;
        bool pre = best_digits >= 30;
        vector<mcl::large_hit> hits;
        engine->run_large(lo, hi, ls.data(), ls.size(), best_f, full, pre, hits);
        sort(hits.begin(), hits.end(), [](const mcl::large_hit &x, const mcl::large_hit &y) {
            if(x.p != y.p) return x.p < y.p;
            return x.shape != y.shape ? x.shape < y.shape : x.j < y.j;
        });
        //素数判定は重いので，p ごとに，窓に入る葉が初めて見つかったときだけ行う (large_prime と同じ)
        uint64_t checked = 0;
        bool composite = false;
        for(const mcl::large_hit &h : hits) {
            const shape &sh = list[h.shape];
            const table_type &t = rests[sh.rest];
            fixed_decimal val = pow_fd(h.p, sh.a) * t.items[h.j].val;
            if(!in_range(val, best)) continue;
            if(checked != h.p) {
                checked = h.p;
                composite = !is_prime_64(h.p);
            }
            if(composite) continue;
            update(val, string(t.str(h.j)) + (sh.rest ? "*" : "") + to_string(h.p) + (sh.a > 1 ? "^" + sh.e : ""), best);
        }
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
        //19桁の p (素因数場20桁以上) は mul_small の前提 (10^18 未満) を超える．p^a < 10^72 から a は3以下で，
        //そのとき積は mul_small が計算する桁に収まるので正しい (a が10以上だと最上位の桁が落ちうる)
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
