// max_composite.h の，数字の個数による判定と，葉 (因数をすべて選び終えた候補) の判定
//
// GPU (CUDA) のカーネルからも同じ関数を使うので，標準ライブラリやほかの core のヘッダに頼らない関数と値だけを置く．
// max_composite.h と gpu/max_composite_gpu.cu が含む (そのため，このファイルにはインクルードガードがある)
//
// leaf は max_composite.h の max_composite_search::scan, leaf と同じ内容．CPU の探索は速さのためにそちらを使う．変えるときは3つとも変える
#ifndef PRIMEQK_MAX_COMPOSITE_LEAF_H
#define PRIMEQK_MAX_COMPOSITE_LEAF_H

#include <cstdint>
#include <cmath>

// PQK_HD_FORCE は必ずインライン展開する (葉の判定)
#ifdef __CUDACC__
#define PQK_HD __host__ __device__ inline
#define PQK_HD_FORCE __host__ __device__ __forceinline__
#else
#define PQK_HD inline
#define PQK_HD_FORCE inline __attribute__((always_inline))
#endif

namespace mcl {

// 数は 10^9 進の固定長 (下の桁から8つ，10^72 未満)
constexpr uint32_t DEC_BASE = 1000000000;
constexpr int DEC_LIMBS = 8;

// 数字ごとの個数．数字 x の個数を 6x bit目から 6bit に入れる (合計63個まで足し合わせられる)
constexpr int COUNT_WIDTH = 6;

// 近似値 (double) の相対誤差の上限として使う値．実際は 10^-14 未満
constexpr double REL = 1e-13;

// possible で使う．数字 x の個数は 6x bit目からの欄にあり，x が偶数なら 12(x/2) bit目，奇数 (3,5,7,9) なら 6 bit ずらして 12((x-1)/2) bit目からの欄に置く
constexpr uint64_t LANE_EVEN = 0x3F03F03F03F03Full; //x = 0,2,4,6,8
constexpr uint64_t LANE_ODD = 0x3F03F03F03F000ull; //x = 3,5,7,9 (1 を除く)
constexpr uint64_t LANE_ONE = 0x001001001001001ull;
constexpr uint64_t LANE_SUM = 0x001001001001001ull;

// 手札と素因数場の桁数で決まる，判定に使う値．GPU では共有メモリに写して使う
struct consts {
    uint64_t table[1000]; //3桁 (先頭の 0 も数える) の数字の個数
    double p10[80], p10_inv[80]; //10^i, 10^-i
    uint64_t bias_even, bias_odd; //欄ごとに 2048 - (数字を使える枚数) (欄の 11 bit目は，個数が使える枚数以上なら立つ)
    double limit_f; //合成数の上限の近似値 (少し大きめ)
    int joker;
};

// 数字の個数だけを見て，出せないと確定するなら false
PQK_HD bool possible(const consts &c, uint64_t cnt) {
    //0,2~9 で足りない分はXが1枚ずつ必要．数字を偶数と奇数に分けて12bit ずつの欄に置き，分岐なしで足りない分の合計を求める
    uint64_t even = (cnt & LANE_EVEN) + c.bias_even, odd = ((cnt >> COUNT_WIDTH) & LANE_ODD) + c.bias_odd;
    uint64_t over_e = (even >> 11 & LANE_ONE) * 0x7FF, over_o = (odd >> 11 & LANE_ONE) * 0x7FF;
    uint64_t need = ((even & over_e) + (odd & over_o)) * LANE_SUM >> 48 & 0xFFF;
    return int(need) <= c.joker;
}

// 9桁 (先頭の 0 も数える) の数字の個数
PQK_HD uint64_t count9(const consts &c, uint32_t x) {
    return c.table[x % 1000] + c.table[x / 1000 % 1000] + c.table[x / 1000000];
}

// x の数字の個数 (先頭の 0 は数えない)
PQK_HD uint64_t digit_count(uint64_t x) {
    uint64_t r = 0;
    for(; x > 0; x /= 10) r += uint64_t(1) << (x % 10 * COUNT_WIDTH);
    return r;
}

// 0 でない一番上の桁 (10^9 進) までの個数
PQK_HD int size(const uint32_t *v) {
    int n = DEC_LIMBS;
    while(n > 0 && v[n - 1] == 0) n--;
    return n;
}

// 近似値 nf の桁数 (の推定．leaf の中で nf が増えるにつれて直す)
PQK_HD int digits_estimate(const consts &c, double nf) {
    int e;
    frexp(nf, &e);
    int n = int((e - 1) * 0.30102999566398120);
    if(n < 1) n = 1;
    while(n > 1 && nf < c.p10[n - 1]) n--;
    return n;
}

// 積 a * b の判定．a0, a1 と b0, b1 は下の2つの桁 (10^9 進)，get_a(), get_b() は全体 (DEC_LIMBS 個の桁の配列) を返す (必要になったときだけ呼ぶ)
// nf は積の近似値，n は桁数の推定 (0 なら求める．nf の昇順に呼ぶと，呼ぶたびに直す)，cnt は素因数場の数字の個数
// full は必ず9桁ある桁 (10^9 進) の個数，pre は上下の桁で先に判定するか (積が30桁以上のとき)
// 数字の判定を通るなら，out に積 (DEC_LIMBS 個の桁) を入れて true を返す．窓に入るかは呼び出し側で確かめる
//
// ほとんどの積は数字の判定で落ちるので，安く求まる下位18桁 (10^9 進の下の2つ) と上位12桁 (近似値から) で先に判定し，
// 通ったものだけ残りの桁を下から計算する
template<typename GA, typename GB>
PQK_HD_FORCE bool leaf(const consts &c, uint32_t a0, uint32_t a1, GA get_a, uint32_t b0, uint32_t b1, GB get_b, double nf, int &n, uint64_t cnt, int full, bool pre, uint32_t *out) {
    uint32_t r[DEC_LIMBS]; //out に直接書くと，a や b と重なりうるとみなされて遅くなる
    uint64_t s = uint64_t(a0) * b0;
    r[0] = s % DEC_BASE;
    s = s / DEC_BASE + uint64_t(a0) * b1 + uint64_t(a1) * b0;
    r[1] = s % DEC_BASE;
    uint64_t carry = s / DEC_BASE;
    if(pre) {
        uint64_t cc = cnt + count9(c, r[0]) + count9(c, r[1]);
        if(n == 0) n = digits_estimate(c, nf);
        while(n < 79 && nf >= c.p10[n]) n++;
        //桁数と上位12桁が近似値の誤差で変わらないときだけ使う
        if(n >= 30 && nf > c.p10[n - 1] * (1 + REL) && nf < c.p10[n] * (1 - REL)) {
            double x = nf * c.p10_inv[n - 12];
            uint64_t top = x;
            double frac = x - double(top);
            if(0.02 < frac && frac < 0.98) {
                cc += c.table[top % 1000] + c.table[top / 1000 % 1000] + c.table[top / 1000000 % 1000] + c.table[top / 1000000000];
            }
        }
        if(!possible(c, cc)) return false;
    }

    //残りの桁を下から計算し，必ず9桁ある桁は18桁ごとに判定する
    const uint32_t *a = get_a();
    const uint32_t *b = get_b();
    int na = size(a), nr = na + size(b);
    if(nr > DEC_LIMBS) nr = DEC_LIMBS;
    for(int k = 0; k < nr; k++) {
        if(k >= 2) {
            s = carry;
            int j0 = k - DEC_LIMBS + 1 > 0 ? k - DEC_LIMBS + 1 : 0, j1 = k < na - 1 ? k : na - 1;
            for(int j = j0; j <= j1; j++) s += uint64_t(a[j]) * b[k - j];
            r[k] = s % DEC_BASE;
            carry = s / DEC_BASE;
        }
        if(k < full) {
            cnt += count9(c, r[k]);
            if(k % 2 == 1 && !possible(c, cnt)) return false;
        }
    }
    int top = nr - 1;
    while(top > 0 && r[top] == 0) top--;
    for(int k = full; k < top; k++) cnt += count9(c, r[k]);
    if(top >= full) cnt += digit_count(uint64_t(r[top]));
    if(!possible(c, cnt)) return false;
    for(int k = 0; k < DEC_LIMBS; k++) out[k] = k < nr ? r[k] : 0;
    return true;
}

// r = v * x (x < 10^18，積が 10^72 未満のときだけ使う)．r は v と別の配列
PQK_HD void mul_small(const uint32_t *v, uint64_t x, uint32_t *r) {
    uint64_t x0 = x % DEC_BASE, x1 = x / DEC_BASE;
    int n = size(v);
    uint64_t carry = 0;
    for(int k = 0; k < DEC_LIMBS; k++) {
        uint64_t s = carry;
        if(k < n) s += uint64_t(v[k]) * x0;
        if(k >= 1 && k <= n) s += uint64_t(v[k - 1]) * x1;
        r[k] = s % DEC_BASE;
        carry = s / DEC_BASE;
    }
}

// r = p^a (p < 10^18，p^a が 10^72 未満のときだけ使う)
PQK_HD void pow_limbs(uint64_t p, int a, uint32_t *r) {
    uint32_t t[DEC_LIMBS];
    for(int k = 0; k < DEC_LIMBS; k++) r[k] = k == 0;
    for(int i = 0; i < a; i++) {
        mul_small(r, p, t);
        for(int k = 0; k < DEC_LIMBS; k++) r[k] = t[k];
    }
}

// 昇順の a[0..n) で，x 以上の最初の位置
PQK_HD uint64_t lower_bound_f(const double *a, uint64_t n, double x) {
    uint64_t lo = 0;
    while(n > 0) {
        uint64_t h = n / 2;
        if(a[lo + h] < x) {
            lo += h + 1;
            n -= h + 1;
        } else n = h;
    }
    return lo;
}

// ---- GPU などにまとめて渡す単位 (max_composite_engine.h を参照) ----

// 冪や積の昇順の表を，欄ごとの配列にしたもの
struct table_view {
    const uint64_t *low; //下の2つの桁 (10^9 進)．下位32bit が一番下の桁
    const uint32_t *limbs; //全体 (項目ごとに DEC_LIMBS 個)
    const uint64_t *cnt; //素因数場の数字の個数
    const double *approx; //近似値
    uint64_t size;
};

// 小さい素数の積の最後の段 : a * (表 table の lo 番目から hi 番目の手前まで)
struct leaf_task {
    uint32_t a[DEC_LIMBS]; //最後の1つ前の段までに選んだ積
    double f; //a の近似値
    uint64_t cnt; //a の素因数場の数字の個数
    uint64_t lo, hi;
    uint32_t table;
    uint32_t pad;
};

// 数字の判定を通った葉 : task 番目の task の，表の i 番目
struct leaf_hit {
    uint64_t task, i;
};

// task の表の i 番目の葉を判定する．数字の判定を通れば r に積を入れて true
PQK_HD bool task_leaf(const consts &c, const leaf_task &t, const table_view &tb, uint64_t i, int full, bool pre, uint32_t *r) {
    double nf = t.f * tb.approx[i];
    if(nf > c.limit_f) return false;
    int n = 0;
    uint64_t low = tb.low[i];
    const uint32_t *b = tb.limbs + i * DEC_LIMBS;
    return leaf(c, t.a[0], t.a[1], [&]() -> const uint32_t * { return t.a; }, uint32_t(low), uint32_t(low >> 32), [&]() -> const uint32_t * { return b; }, nf, n, t.cnt + tb.cnt[i], full, pre, r);
}

// 大きい素数 p の使い方 : p^a (指数の書き方の数字の個数 cnt) に，表 table の積を掛ける．a の昇順に並べる
struct large_shape {
    uint32_t a, table;
    uint64_t cnt;
};

// 数字の判定を通った葉 : p^a * (表の j 番目)．a と表は shapes[shape]．p は素数とは限らない
struct large_hit {
    uint64_t p;
    uint32_t shape, pad;
    uint64_t j;
};

// 大きい素数の部分で，1つの区間 (segment) で調べる奇数の個数と，GPU でそれを分担するスレッドの数
// CPU で確かめるときも同じ分け方をする
constexpr uint32_t LARGE_SEG = 1 << 15;
constexpr int LARGE_THREADS = 256;

// 奇数 lo, lo+2, ..., lo+2(n-1) のうち，primes (昇順の奇素数) の倍数 (その素数自身を除く) の番号ごとに mark(番号) を呼ぶ
// threads 個のスレッドで分担し，thread はその番号．倍数の多い素数は全員で分け，少ない素数は1つずつ受け持つ
// 残った数は，素数か，sqrt(上限) 未満の primes の倍数でない数 (この篩で除けるのは2つの素数の積まで)
template<typename MARK>
PQK_HD void sieve_marks(uint64_t lo, uint32_t n, const uint32_t *primes, int nprimes, int thread, int threads, MARK mark) {
    uint64_t hi = lo + 2 * uint64_t(n);
    int k = 0;
    for(; k < nprimes; k++) {
        uint64_t q = primes[k];
        if(q * q >= hi) return;
        if(n / q < uint32_t(threads)) break;
        uint64_t x = q * q > lo ? q * q : (lo + q - 1) / q * q;
        if(x % 2 == 0) x += q;
        for(uint64_t i = (x - lo) / 2 + uint64_t(thread) * q; i < n; i += uint64_t(threads) * q) mark(uint32_t(i));
    }
    for(k += thread; k < nprimes; k += threads) {
        uint64_t q = primes[k];
        if(q * q >= hi) return;
        uint64_t x = q * q > lo ? q * q : (lo + q - 1) / q * q;
        if(x % 2 == 0) x += q;
        for(uint64_t i = (x - lo) / 2; i < n; i += q) mark(uint32_t(i));
    }
}

// 篩に残った p (小さい素因数を持たない数．素数かは呼び出し側で最後に確かめる) について，shapes の使い方ごとの葉を調べ，
// 数字の判定を通ったものごとに emit(shape の番号, 表の番号 j) を呼ぶ
// best_f は今の最大の近似値 (1 - EPS 倍)．full と pre は leaf と同じ
template<typename EMIT>
PQK_HD void large_p(const consts &c, uint64_t p, const large_shape *shapes, int nshapes, const table_view *tables, double best_f, int full, bool pre, EMIT emit) {
    uint64_t p_cnt = p < DEC_BASE ? digit_count(p) : count9(c, p % DEC_BASE) + digit_count(p / DEC_BASE);
    if(!possible(c, p_cnt)) return;

    //p^a は，ほとんどの場合に前判定で使う下位18桁 (pl0, pl1) だけを計算し，全桁は必要になったときに計算する
    uint64_t p0 = p % DEC_BASE, p1 = p / DEC_BASE;
    uint32_t pl0 = 1, pl1 = 0;
    uint32_t pa[DEC_LIMBS], r[DEC_LIMBS];
    double pa_f = 1;
    int a = 0, pa_a = -1; //pa は p^pa_a
    for(int s = 0; s < nshapes; s++) {
        const large_shape &sh = shapes[s];
        while(a < int(sh.a)) {
            pa_f *= p;
            if(pa_f > c.limit_f) return;
            uint64_t x = pl0 * p0;
            uint64_t x1 = x / DEC_BASE + pl0 * p1 + pl1 * p0;
            pl0 = x % DEC_BASE;
            pl1 = x1 % DEC_BASE;
            a++;
        }
        const table_view &t = tables[sh.table];
        uint64_t i = t.size == 1 ? 0 : lower_bound_f(t.approx, t.size, best_f / pa_f);
        int n = 0;
        auto get_pa = [&]() -> const uint32_t * {
            if(pa_a != a) {
                pow_limbs(p, a, pa);
                pa_a = a;
            }
            return pa;
        };
        for(; i < t.size; i++) {
            double nf = pa_f * t.approx[i];
            if(nf > c.limit_f) break;
            uint64_t low = t.low[i];
            const uint32_t *b = t.limbs + i * DEC_LIMBS;
            if(leaf(c, pl0, pl1, get_pa, uint32_t(low), uint32_t(low >> 32), [&]() -> const uint32_t * { return b; }, nf, n, p_cnt + sh.cnt + t.cnt[i], full, pre, r)) emit(s, i);
        }
    }
}

} // namespace mcl

#endif
