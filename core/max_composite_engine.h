// max_composite.h の葉の判定を，まとめて外 (GPU など) で行うためのエンジン
//
// 探索のうち時間のほとんどを占める次の2つを，エンジンに渡してまとめて調べる．見つかった葉の正確な判定と最大の更新は，今まで通り探索の側で行う
// - 小さい素数の積の最後の段 (最後の段が表のもの) : mcl::leaf_task の列
// - 大きい素数の部分 : p の区間 (篩，p ごとの使い方，葉の判定まで)
//
// max_composite_cpu_engine は，GPU のカーネルと同じ関数 (max_composite_leaf.h) を同じ分け方で CPU で順に呼ぶ．
// GPU のないPCで，渡し方と結果の扱いを確かめるために使う (今の CPU の探索より遅い)．
// GPU のエンジンは gpu/max_composite_gpu.cu にある (CMake の PRIMEQK_CUDA で作る)
//
// max_composite.h と gpu/max_composite_gpu.cu が含む (そのため，このファイルにはインクルードガードがある)
#ifndef PRIMEQK_MAX_COMPOSITE_ENGINE_H
#define PRIMEQK_MAX_COMPOSITE_ENGINE_H

#include <cstdint>
#include <string>
#include <vector>
#include "max_composite_leaf.h"

// 表 (host 側．欄ごとの配列)
struct max_composite_engine_table {
    std::vector<uint64_t> low;
    std::vector<uint32_t> limbs;
    std::vector<uint64_t> cnt;
    std::vector<double> approx;

    mcl::table_view view() const {
        return {low.data(), limbs.data(), cnt.data(), approx.data(), approx.size()};
    }
};

class max_composite_engine {
public:
    virtual ~max_composite_engine() {}
    virtual std::string name() const = 0;

    // 桁を始めるときに呼ぶ．tables 個の表を load_table で1つずつ渡す．primes は篩に使う奇素数 (昇順)
    virtual void begin(const mcl::consts &c, int tables, const std::vector<uint32_t> &primes) = 0;
    // 渡したあと，t の中身は捨ててよい (エンジンが持っていく場合がある)
    virtual void load_table(int id, max_composite_engine_table &t) = 0;

    // 以下は，複数のスレッドから同時に呼ばれる
    // tasks[0..n) を調べ，数字の判定を通った葉を hits に足す (順は問わない)
    virtual void run_tasks(const mcl::leaf_task *tasks, size_t n, int full, bool pre, std::vector<mcl::leaf_hit> &hits) = 0;
    // 奇数 p (lo <= p < hi，lo は奇数で3以上) を篩い，残った p を shapes の使い方で調べて，数字の判定を通った葉を hits に足す (順は問わない)
    virtual void run_large(uint64_t lo, uint64_t hi, const mcl::large_shape *shapes, int nshapes, double best_f, int full, bool pre, std::vector<mcl::large_hit> &hits) = 0;
};

// GPU のエンジン (gpu/max_composite_gpu.cu)．使えなければ nullptr を返し，error に理由を入れる
max_composite_engine *create_max_composite_gpu_engine(int device, std::string &error);

// GPU のカーネルと同じ関数を，同じ分け方で CPU で順に呼ぶエンジン (確かめる用．GPU のコードと一緒にはコンパイルしない)
#ifndef __CUDACC__
class max_composite_cpu_engine : public max_composite_engine {
    mcl::consts c;
    std::vector<max_composite_engine_table> tables;
    std::vector<mcl::table_view> views;
    std::vector<uint32_t> primes;

public:
    std::string name() const override { return "cpu"; }

    void begin(const mcl::consts &c_, int n, const std::vector<uint32_t> &primes_) override {
        c = c_;
        tables.assign(n, max_composite_engine_table());
        views.assign(n, mcl::table_view{});
        primes = primes_;
    }

    void load_table(int id, max_composite_engine_table &t) override {
        tables[id] = std::move(t);
        views[id] = tables[id].view();
    }

    void run_tasks(const mcl::leaf_task *tasks, size_t n, int full, bool pre, std::vector<mcl::leaf_hit> &hits) override {
        uint32_t r[mcl::DEC_LIMBS];
        for(size_t t = 0; t < n; t++) {
            const mcl::leaf_task &task = tasks[t];
            for(uint64_t i = task.lo; i < task.hi; i++) {
                if(mcl::task_leaf(c, task, views[task.table], i, full, pre, r)) hits.push_back({t, i});
            }
        }
    }

    void run_large(uint64_t lo, uint64_t hi, const mcl::large_shape *shapes, int nshapes, double best_f, int full, bool pre, std::vector<mcl::large_hit> &hits) override {
        std::vector<uint32_t> bits(mcl::LARGE_SEG / 32);
        for(uint64_t seg = lo; seg < hi; seg += 2 * uint64_t(mcl::LARGE_SEG)) {
            uint32_t n = uint32_t(std::min<uint64_t>(mcl::LARGE_SEG, (hi - seg + 1) / 2));
            std::fill(bits.begin(), bits.end(), 0);
            //GPU のブロックの中のスレッドと同じ分け方で篩う
            for(int th = 0; th < mcl::LARGE_THREADS; th++) {
                mcl::sieve_marks(seg, n, primes.data(), int(primes.size()), th, mcl::LARGE_THREADS, [&](uint32_t i) { bits[i >> 5] |= 1u << (i & 31); });
            }
            for(uint32_t i = 0; i < n; i++) {
                if(bits[i >> 5] >> (i & 31) & 1) continue;
                uint64_t p = seg + 2 * uint64_t(i);
                mcl::large_p(c, p, shapes, nshapes, views.data(), best_f, full, pre, [&](int s, uint64_t j) { hits.push_back({p, uint32_t(s), 0, j}); });
            }
        }
    }
};
#endif

#endif
