#include "head.h"

struct expression {
    bigint val;
    string s;
    int d;

    expression() {}

    expression(bigint val_, string s_, int d_) : val(val_), s(s_), d(d_) {}

    void print() {
        cout << val << "=" << s;
    }
};

const expression EXP0(0, "", 0); //積の単位元
const expression EXP1(1, "", 0); //冪の単位元

expression operator*(expression x, expression y) {
    if(y.d == 0) return x;
    if(x.d == 0) return y;
    expression rtn(x.val * y.val, x.s + "*" + y.s, x.d + y.d);
    return rtn;
}
expression operator^(expression x, expression y) {
    if(y.d == 0) return x;
    expression rtn(pow(x.val, y.val), x.s + "^" + y.s, x.d + y.d);
    return rtn;
}
bool operator<(expression x, expression y) {
    return x.val < y.val;
}

// 大きさが max_exp 以下の指数を列挙
vector<vector<expression>> calc_exp_list(int max_exp) {
    vector<vector<expression>> V = {{expression(1, "", 0)}}; //V[i] : "^" を i 個含む指数の列
    int log_max_exp = log2(max_exp);
    while(1) {
        int V_size = V.size();
        vector<expression> next_V;
        for(int i = 2; i <= max_exp; i++) {
            string i_str = int_to_str(i);
            expression a(i, i_str, i_str.size());
            for(expression e : V[V_size-1]) {
                if(e.val > log_max_exp) break;
                expression ae = a ^ e;
                if(ae.val > max_exp) break;
                next_V.push_back(ae);
            }
        }

        if(next_V.size() == 0) break;
        sort(next_V.begin(), next_V.end());
        V.push_back(next_V);
    }

    vector<vector<expression>> rtn(max_exp+1);
    for(auto &vi : V) {
        for(expression &vij : vi) {
            rtn[bigint_to_int(vij.val)].push_back(vij);
        }
    }

    return rtn;
}

// 64bit整数の素数判定 (合成数を素数と誤ることはない)
bool is_prime_64(uint64_t p) {
    for(uint64_t q : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
        if(p == q) return true;
        if(p % q == 0) return false;
    }
    if(p < 41 * 41) return p > 1;
#ifdef __SIZEOF_INT128__
    //この12個の底で 2^64 未満は確定的に判定できる
    uint64_t d = p - 1;
    int s = 0;
    while(d % 2 == 0) {
        d /= 2;
        s++;
    }
    for(uint64_t a : {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37}) {
        uint64_t t = 1, b = a;
        for(uint64_t e = d; e > 0; e >>= 1) {
            if(e & 1) t = (unsigned __int128)t * b % p;
            b = (unsigned __int128)b * b % p;
        }
        if(t == 1 || t == p - 1) continue;
        bool ok = false;
        for(int i = 1; i < s && !ok; i++) {
            t = (unsigned __int128)t * t % p;
            if(t == p - 1) ok = true;
        }
        if(!ok) return false;
    }
    return true;
#else
    bool b;
#pragma omp critical(engine_access)
    b = miller_rabin(bigint(to_string(p)));
    return b;
#endif
}

// 手札 h から出せる合成数のうち，素因数場が d 桁以下のものを列挙する．
//
// 1. 指数の形を全列挙 ("", "2", "3", "4", "2^2", "5", ... , "256", "2^8", "2^2^3", "4^4", "4^2^2", "16^2", ...)
// 2. 小さい素数 (d_big 桁未満) を底にもつ冪を全列挙
// 3. 2.の積で表される合成数を全探索 (search_small)
// 4. 大きい素数 (d_big 桁以上) を使う合成数を全探索 (search_large)
//    大きい素数は1つしか使えないので素数表を持つ必要がない
//
// search_small は 0 <= unit < small_units()，search_large は large_begin() <= p < large_end() を
// 自由に分割して呼べる．どちらも const なので，別々の範囲を複数スレッドから同時に呼んでよい．
// 見つけるたびに out(合成数, "91=7*13" の形の文字列) を呼ぶ．
class composite_search {
public:
    composite_search(hand h_, int d_) : h(h_), d(d_) {
        max_d = h.max_natural().second;
        chmin(d, max_d - 1);
        if(d < 2) return; //合成数の素因数場は2桁以上

        pow10.push_back(1);
        for(int i = 0; i < max_d; i++) pow10.push_back(pow10.back() * 10);

        d_big = min(d / 2 + 1, (max_d + 5) / 4); //1つしか使えない素数の桁数の下限
        int d_small = d - d_big; //大きい素数を使うときの残りの桁数の上限

        exp_list = calc_exp_list(max_d * 4);
        calc_pow_list();
        for(int i = 2; i <= d; i++) {
            vector<int> v;
            calc_units(i, 1, v);
        }

        //大きい素数 (10^(d_big-1) 以上) に掛けられる，素因数場が i 桁の積は，
        //合成数が max_d-d_big-i 桁以下になることから 10^(max_d-d_big*2+1-i) 未満
        small_comp_list.resize(max(d_small, 0) + 1);
        small_comp_list[0].push_back(EXP1);
        for(int i = 1; i <= min(d_small, max_d - d_big * 2); i++) {
            vector<vector<int>> list;
            vector<int> v;
            partitions(i, 1, v, list);
            for(vector<int> &u : list) {
                products(u, pow10[max_d - d_big * 2 + 1 - i], [&](const expression &c) {
                    small_comp_list[i].push_back(c);
                });
            }
            sort(small_comp_list[i].begin(), small_comp_list[i].end());
        }

        //p を使う合成数は (2p 以上) = (p * 1桁以上) なので 2|p|+1 桁以上必要
        int p_digit = min(d - 1, (max_d - 1) / 2);
        //p^2 以上の冪だけのものも 2|p|+1 桁以上なので，この範囲で足りる
        assert(p_digit <= 18);
        p_begin = 1;
        for(int i = 0; i < d_big - 1; i++) p_begin *= 10;
        p_end = 1;
        for(int i = 0; i < p_digit; i++) p_end *= 10;
        chmax(p_end, p_begin);
    }

    int digit_limit() const { return d; }
    int small_units() const { return units.size(); }
    uint64_t large_begin() const { return p_begin; }
    uint64_t large_end() const { return p_end; }

    template<typename F>
    void search_small(int unit, F out) const {
        const vector<int> &u = units[unit];
        products(u, pow10[max_d - accumulate(u.begin(), u.end(), 0)], [&](const expression &c) {
            check(c, out);
        });
    }

    // lo <= p < hi の素数 p を使うもの
    template<typename F>
    void search_large(uint64_t lo, uint64_t hi, F out) const {
        hand g = h;
        for(uint64_t p = lo | 1; p < hi; p += 2) {
            if(p % 3 == 0 || p % 5 == 0 || p % 7 == 0) {
                if(p > 7) continue;
            }
            string p_str = to_string(p);
            if(!g.pqkable(p_str)) continue;
            if(!is_prime_64(p)) continue;

            bigint p_big(p_str), pa = 1;
            for(int a = 1; a < int(exp_list.size()); a++) {
                pa *= p_big;
                if(!fits(pa, p_str.size())) break;
                for(const expression &e : exp_list[a]) {
                    expression pe(pa, p_str, p_str.size() + e.d);
                    if(a > 1) pe.s += "^" + e.s;
                    if(pe.d > d || !fits(pe) || !g.pqkable(pe.s)) continue;

                    for(int i = 0; i <= d - pe.d && i < int(small_comp_list.size()); i++) {
                        for(const expression &c : small_comp_list[i]) {
                            bigint val = c.val * pe.val;
                            if(!fits(val, c.d + pe.d)) break; //大きさの昇順なので以降も出せない
                            check(c * pe, out);
                        }
                    }
                }
            }
        }
    }

private:
    hand h;
    int d, max_d, d_big = 1;
    uint64_t p_begin = 0, p_end = 0;
    vector<bigint> pow10;
    vector<vector<expression>> exp_list; //exp_list[i] : 大きさがiの指数部の列
    vector<vector<expression>> pow_list; //pow_list[i] : 素因数場の桁数がiの冪 (昇順)
    vector<vector<expression>> small_comp_list; //素因数場の桁数がiの，大きい素数を使わない積 (昇順)
    vector<vector<int>> units; //素因数場の桁数の分け方

    // 大きさ val，素因数場 e 桁の合成数が，手札の桁数に収まるか
    bool fits(const bigint &val, int e) const {
        return e < max_d && val < pow10[max_d - e];
    }
    bool fits(const expression &c) const {
        return fits(c.val, c.d);
    }

    template<typename F>
    void check(const expression &c, F &out) const {
        string c_str = int_to_str(c.val);
        if(c_str == c.s) return; //素数そのもの
        string s = c_str + "=" + c.s;
        hand g = h;
        if(g.pqkable(s)) out(c, s);
    }

    void calc_pow_list() {
        pow_list.assign(d + 1, {});
        uint64_t p_max = 1;
        for(int i = 0; i < d_big - 1; i++) p_max *= 10;
        for(uint64_t p = 2; p < p_max; p++) {
            string p_str = to_string(p);
            if(!is_prime_64(p) || !h.pqkable(p_str)) continue;

            bigint p_big(p_str), pa = 1;
            for(int a = 1; a < int(exp_list.size()); a++) {
                pa *= p_big;
                if(!fits(pa, p_str.size())) break;
                for(const expression &e : exp_list[a]) {
                    expression pe(pa, p_str, p_str.size() + e.d);
                    if(a > 1) pe.s += "^" + e.s;
                    if(pe.d <= d && fits(pe) && h.pqkable(pe.s)) pow_list[pe.d].push_back(pe);
                }
            }
        }
        for(auto &v : pow_list) sort(v.begin(), v.end());
    }

    // 和が n で各要素が lo 以上の昇順の列を全列挙
    static void partitions(int n, int lo, vector<int> &v, vector<vector<int>> &list) {
        if(n == 0) {
            list.push_back(v);
            return;
        }
        for(int i = lo; i <= n; i++) {
            v.push_back(i);
            partitions(n - i, i, v, list);
            v.pop_back();
        }
    }

    void calc_units(int n, int lo, vector<int> &v) {
        partitions(n, lo, v, units);
    }

    // d_list の桁数の冪の積のうち，limit 未満で，素因数場を手札から出せるものを全列挙して f を呼ぶ
    template<typename F>
    void products(const vector<int> &d_list, const bigint &limit, const F &f) const {
        //rest_max[k] : k番目まで掛けた積の上限 (残りの冪がすべて最小でも limit 未満になる範囲)
        int n = d_list.size();
        vector<bigint> rest_max(n);
        bigint rest_min = 1;
        for(int k = n - 1; k >= 0; k--) {
            if(pow_list[d_list[k]].empty()) return;
            rest_max[k] = (limit - 1) / rest_min;
            rest_min *= pow_list[d_list[k]][0].val;
        }
        products_sub(d_list, rest_max, 0, 0, EXP1, f);
    }

    template<typename F>
    void products_sub(const vector<int> &d_list, const vector<bigint> &rest_max, int k, int start, const expression &c, const F &f) const {
        int n = d_list.size();
        const vector<expression> &list = pow_list[d_list[k]];
        //同じ桁数の冪は昇順に選び，重複を防ぐ
        bool same = k + 1 < n && d_list[k] == d_list[k + 1];
        hand g = h;
        for(int i = start; i < int(list.size()); i++) {
            bigint val = c.val * list[i].val;
            if(val > rest_max[k]) break; //listは昇順
            expression next = c * list[i];
            if(k > 0 && !g.pqkable(next.s)) continue; //途中で出せなければ，続きを掛けても出せない
            if(k + 1 == n) f(next);
            else products_sub(d_list, rest_max, k + 1, same ? i : 0, next, f);
        }
    }
};

// h から出せる合成数のうち，素因数場が d 桁以下のものを全探索し出力する．
// 最後に，最大のものと個数を出力する．(途中保存と並列化が必要なら search/search_composite.cpp を使う)
void search_composite(hand h, int d) {
    composite_search search(h, d);
    expression best_comp = EXP0;
    int64_t cnt = 0;
    auto out = [&](const expression &c, const string &s) {
        cout << s << "\n";
        chmax(best_comp, c);
        cnt++;
    };
    for(int i = 0; i < search.small_units(); i++) search.search_small(i, out);
    search.search_large(search.large_begin(), search.large_end(), out);

    if(cnt > 0) {
        best_comp.print();
        cout << endl;
    }
    cout << cnt << endl;
}
