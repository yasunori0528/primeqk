// max_composite_engine (core/max_composite_engine.h) の GPU (CUDA) 版
//
// 葉1つ (小さい素数の積) や p 1つ (大きい素数) の判定は core/max_composite_leaf.h の関数をそのまま使い，
// max_composite_cpu_engine と同じ分け方で GPU のスレッドに割り当てる．見つかった葉は順不同で返し，探索の側で並べ替えて正確に判定する
//
// - run_tasks : task ごとの葉の数の累積和を作り，葉を通し番号でスレッドに割り当てる (task の葉の数は 0 から数百万まで偏るので)
// - run_large : ブロックごとに LARGE_SEG 個の奇数を共有メモリで篩い，残った p をブロックのスレッドで分けて調べる
//
// 複数の CPU スレッドから同時に呼ばれる．スレッドごとに stream と作業用のメモリ (context) を割り当てる
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <string>
#include <vector>
#include <cuda_runtime.h>
#include "../core/max_composite_engine.h"

namespace {

#define CUDA_CHECK(x) cuda_check((x), #x, __FILE__, __LINE__)

// GPU の誤りは続けられないので止める (探索は最後の保存から再開できる)
void cuda_check(cudaError_t e, const char *what, const char *file, int line) {
    if(e == cudaSuccess) return;
    fprintf(stderr, "CUDA のエラー: %s (%s, %s:%d)\n", cudaGetErrorString(e), what, file, line);
    abort();
}

constexpr int THREADS = 256; //小さい素数の積のブロックのスレッド数
constexpr int LEAVES_PER_THREAD = 16;
constexpr uint64_t LEAVES_PER_BLOCK = uint64_t(THREADS) * LEAVES_PER_THREAD;
static_assert(sizeof(mcl::consts) % 8 == 0, "consts は8バイト単位で写す");

// 判定に使う値 (9KB ほど) を共有メモリに写す．数字を数える表を，葉ごとにばらばらの位置で引くため
__device__ void load_consts(mcl::consts &dst, const mcl::consts *src) {
    const uint64_t *s = reinterpret_cast<const uint64_t *>(src);
    uint64_t *d = reinterpret_cast<uint64_t *>(&dst);
    for(int i = threadIdx.x; i < int(sizeof(mcl::consts) / 8); i += blockDim.x) d[i] = s[i];
    __syncthreads();
}

// 昇順の a[0..n) で，x より大きい最初の位置
__device__ uint32_t upper_bound_u64(const uint64_t *a, uint32_t n, uint64_t x) {
    uint32_t lo = 0;
    while(n > 0) {
        uint32_t h = n / 2;
        if(a[lo + h] <= x) {
            lo += h + 1;
            n -= h + 1;
        } else n = h;
    }
    return lo;
}

// start[t] は t 番目の task の最初の葉の通し番号 (start[ntasks] は葉の総数)
// ブロックは LEAVES_PER_BLOCK 個の葉を受け持ち，スレッドは blockDim ずつ飛ばして調べる (隣のスレッドが表の隣の項目を読む)
__global__ void tasks_kernel(const mcl::consts *cg, const mcl::table_view *tables, const mcl::leaf_task *tasks, const uint64_t *start, uint32_t ntasks, int full, bool pre,
                             mcl::leaf_hit *hits, uint32_t cap, uint32_t *count) {
    __shared__ mcl::consts c;
    load_consts(c, cg);
    uint64_t total = start[ntasks];
    uint64_t g = uint64_t(blockIdx.x) * LEAVES_PER_BLOCK + threadIdx.x;
    uint64_t end = min(total, uint64_t(blockIdx.x + 1) * LEAVES_PER_BLOCK);
    if(g >= end) return;
    uint32_t t = upper_bound_u64(start, ntasks + 1, g) - 1;
    uint32_t r[mcl::DEC_LIMBS];
    for(; g < end; g += blockDim.x) {
        while(start[t + 1] <= g) t++;
        const mcl::leaf_task &task = tasks[t];
        uint64_t i = task.lo + (g - start[t]);
        if(mcl::task_leaf(c, task, tables[task.table], i, full, pre, r)) {
            uint32_t k = atomicAdd(count, 1u);
            if(k < cap) hits[k] = mcl::leaf_hit{t, i};
        }
    }
}

// ブロック b は奇数 lo + 2 * LARGE_SEG * b から LARGE_SEG 個 (hi の手前まで) を受け持つ
__global__ void large_kernel(const mcl::consts *cg, const mcl::table_view *tables, const uint32_t *primes, int nprimes, uint64_t lo, uint64_t hi, const mcl::large_shape *shapes,
                             int nshapes, double best_f, int full, bool pre, mcl::large_hit *hits, uint32_t cap, uint32_t *count) {
    __shared__ mcl::consts c;
    __shared__ uint32_t bits[mcl::LARGE_SEG / 32];
    load_consts(c, cg);
    uint64_t seg = lo + 2 * uint64_t(mcl::LARGE_SEG) * blockIdx.x;
    if(seg >= hi) return; //ブロック全体で同じ
    uint32_t n = uint32_t(min(uint64_t(mcl::LARGE_SEG), (hi - seg + 1) / 2));
    for(int i = threadIdx.x; i < int(mcl::LARGE_SEG / 32); i += blockDim.x) bits[i] = 0;
    __syncthreads();
    mcl::sieve_marks(seg, n, primes, nprimes, threadIdx.x, blockDim.x, [&](uint32_t i) { atomicOr(&bits[i >> 5], 1u << (i & 31)); });
    __syncthreads();
    for(uint32_t i = threadIdx.x; i < n; i += blockDim.x) {
        if(bits[i >> 5] >> (i & 31) & 1) continue;
        uint64_t p = seg + 2 * uint64_t(i);
        mcl::large_p(c, p, shapes, nshapes, tables, best_f, full, pre, [&](int s, uint64_t j) {
            uint32_t k = atomicAdd(count, 1u);
            if(k < cap) hits[k] = mcl::large_hit{p, uint32_t(s), 0, j};
        });
    }
}

template<typename T>
void ensure(T *&p, size_t &cap, size_t need) {
    if(need <= cap) return;
    if(p) CUDA_CHECK(cudaFree(p));
    cap = std::max(need, cap * 2);
    CUDA_CHECK(cudaMalloc(&p, cap * sizeof(T)));
}

class gpu_engine : public max_composite_engine {
    // スレッドごとの stream と作業用のメモリ
    struct context {
        cudaStream_t stream = nullptr;
        mcl::leaf_task *tasks = nullptr;
        size_t tasks_cap = 0;
        uint64_t *start = nullptr;
        size_t start_cap = 0;
        mcl::leaf_hit *hits = nullptr;
        size_t hits_cap = 0;
        mcl::large_hit *lhits = nullptr;
        size_t lhits_cap = 0;
        mcl::large_shape *shapes = nullptr;
        size_t shapes_cap = 0;
        uint32_t *count = nullptr; //GPU 上
        uint32_t *h_count = nullptr; //CPU 上 (ページ固定)
    };

    int device;
    std::string device_name;
    mcl::consts *d_consts = nullptr;
    std::vector<mcl::table_view> views; //GPU 上のポインタ
    mcl::table_view *d_views = nullptr;
    uint32_t *d_primes = nullptr;
    int nprimes = 0;
    std::mutex mtx;
    std::vector<context *> contexts, free_contexts;

    context *acquire() {
        CUDA_CHECK(cudaSetDevice(device));
        std::lock_guard<std::mutex> lock(mtx);
        if(!free_contexts.empty()) {
            context *x = free_contexts.back();
            free_contexts.pop_back();
            return x;
        }
        context *x = new context();
        CUDA_CHECK(cudaStreamCreateWithFlags(&x->stream, cudaStreamNonBlocking));
        CUDA_CHECK(cudaMalloc(&x->count, sizeof(uint32_t)));
        CUDA_CHECK(cudaMallocHost(&x->h_count, sizeof(uint32_t)));
        contexts.push_back(x);
        return x;
    }

    void release(context *x) {
        std::lock_guard<std::mutex> lock(mtx);
        free_contexts.push_back(x);
    }

    void free_tables() {
        for(mcl::table_view &v : views) {
            CUDA_CHECK(cudaFree(const_cast<uint64_t *>(v.low)));
            CUDA_CHECK(cudaFree(const_cast<uint32_t *>(v.limbs)));
            CUDA_CHECK(cudaFree(const_cast<uint64_t *>(v.cnt)));
            CUDA_CHECK(cudaFree(const_cast<double *>(v.approx)));
        }
        views.clear();
    }

    template<typename T>
    static T *upload(const std::vector<T> &v) {
        T *p = nullptr;
        CUDA_CHECK(cudaMalloc(&p, std::max<size_t>(1, v.size()) * sizeof(T)));
        if(!v.empty()) CUDA_CHECK(cudaMemcpy(p, v.data(), v.size() * sizeof(T), cudaMemcpyHostToDevice));
        return p;
    }

public:
    explicit gpu_engine(int device_) : device(device_) {
        cudaDeviceProp prop;
        CUDA_CHECK(cudaGetDeviceProperties(&prop, device));
        device_name = prop.name;
        CUDA_CHECK(cudaSetDevice(device));
        CUDA_CHECK(cudaMalloc(&d_consts, sizeof(mcl::consts)));
    }

    ~gpu_engine() override {
        cudaSetDevice(device);
        free_tables();
        cudaFree(d_views);
        cudaFree(d_primes);
        cudaFree(d_consts);
        for(context *x : contexts) {
            cudaStreamDestroy(x->stream);
            cudaFree(x->tasks);
            cudaFree(x->start);
            cudaFree(x->hits);
            cudaFree(x->lhits);
            cudaFree(x->shapes);
            cudaFree(x->count);
            cudaFreeHost(x->h_count);
            delete x;
        }
    }

    std::string name() const override { return "gpu (" + device_name + ")"; }

    void begin(const mcl::consts &c, int tables, const std::vector<uint32_t> &primes) override {
        CUDA_CHECK(cudaSetDevice(device));
        CUDA_CHECK(cudaDeviceSynchronize());
        free_tables();
        CUDA_CHECK(cudaMemcpy(d_consts, &c, sizeof(mcl::consts), cudaMemcpyHostToDevice));
        views.assign(tables, mcl::table_view{});
        for(mcl::table_view &v : views) {
            std::vector<uint64_t> none;
            v.low = upload(none);
            v.limbs = upload(std::vector<uint32_t>());
            v.cnt = upload(none);
            v.approx = upload(std::vector<double>());
        }
        cudaFree(d_views);
        CUDA_CHECK(cudaMalloc(&d_views, std::max(1, tables) * sizeof(mcl::table_view)));
        CUDA_CHECK(cudaMemcpy(d_views, views.data(), views.size() * sizeof(mcl::table_view), cudaMemcpyHostToDevice));
        cudaFree(d_primes);
        d_primes = upload(primes);
        nprimes = primes.size();
    }

    void load_table(int id, max_composite_engine_table &t) override {
        CUDA_CHECK(cudaSetDevice(device));
        mcl::table_view &v = views[id];
        CUDA_CHECK(cudaFree(const_cast<uint64_t *>(v.low)));
        CUDA_CHECK(cudaFree(const_cast<uint32_t *>(v.limbs)));
        CUDA_CHECK(cudaFree(const_cast<uint64_t *>(v.cnt)));
        CUDA_CHECK(cudaFree(const_cast<double *>(v.approx)));
        v.low = upload(t.low);
        v.limbs = upload(t.limbs);
        v.cnt = upload(t.cnt);
        v.approx = upload(t.approx);
        v.size = t.approx.size();
        CUDA_CHECK(cudaMemcpy(d_views + id, &v, sizeof(mcl::table_view), cudaMemcpyHostToDevice));
    }

    void run_tasks(const mcl::leaf_task *tasks, size_t n, int full, bool pre, std::vector<mcl::leaf_hit> &hits) override {
        if(n == 0) return;
        std::vector<uint64_t> start(n + 1, 0);
        for(size_t t = 0; t < n; t++) start[t + 1] = start[t] + (tasks[t].hi - tasks[t].lo);
        uint64_t total = start[n];
        if(total == 0) return;
        context *x = acquire();
        ensure(x->tasks, x->tasks_cap, n);
        ensure(x->start, x->start_cap, n + 1);
        ensure(x->hits, x->hits_cap, size_t(1) << 16);
        CUDA_CHECK(cudaMemcpyAsync(x->tasks, tasks, n * sizeof(mcl::leaf_task), cudaMemcpyHostToDevice, x->stream));
        CUDA_CHECK(cudaMemcpyAsync(x->start, start.data(), (n + 1) * sizeof(uint64_t), cudaMemcpyHostToDevice, x->stream));
        uint64_t blocks = (total + LEAVES_PER_BLOCK - 1) / LEAVES_PER_BLOCK;
        while(true) {
            CUDA_CHECK(cudaMemsetAsync(x->count, 0, sizeof(uint32_t), x->stream));
            tasks_kernel<<<unsigned(blocks), THREADS, 0, x->stream>>>(d_consts, d_views, x->tasks, x->start, uint32_t(n), full, pre, x->hits, uint32_t(x->hits_cap), x->count);
            CUDA_CHECK(cudaGetLastError());
            CUDA_CHECK(cudaMemcpyAsync(x->h_count, x->count, sizeof(uint32_t), cudaMemcpyDeviceToHost, x->stream));
            CUDA_CHECK(cudaStreamSynchronize(x->stream));
            if(*x->h_count <= x->hits_cap) break;
            ensure(x->hits, x->hits_cap, *x->h_count); //入りきらなかったので，広げてやり直す
        }
        size_t m = *x->h_count, old = hits.size();
        hits.resize(old + m);
        if(m) CUDA_CHECK(cudaMemcpyAsync(hits.data() + old, x->hits, m * sizeof(mcl::leaf_hit), cudaMemcpyDeviceToHost, x->stream));
        CUDA_CHECK(cudaStreamSynchronize(x->stream));
        release(x);
    }

    void run_large(uint64_t lo, uint64_t hi, const mcl::large_shape *shapes, int nshapes, double best_f, int full, bool pre, std::vector<mcl::large_hit> &hits) override {
        if(lo >= hi || nshapes == 0) return;
        context *x = acquire();
        ensure(x->shapes, x->shapes_cap, nshapes);
        ensure(x->lhits, x->lhits_cap, size_t(1) << 16);
        CUDA_CHECK(cudaMemcpyAsync(x->shapes, shapes, nshapes * sizeof(mcl::large_shape), cudaMemcpyHostToDevice, x->stream));
        uint64_t blocks = ((hi - lo + 1) / 2 + mcl::LARGE_SEG - 1) / mcl::LARGE_SEG;
        while(true) {
            CUDA_CHECK(cudaMemsetAsync(x->count, 0, sizeof(uint32_t), x->stream));
            large_kernel<<<unsigned(blocks), mcl::LARGE_THREADS, 0, x->stream>>>(d_consts, d_views, d_primes, nprimes, lo, hi, x->shapes, nshapes, best_f, full, pre, x->lhits,
                                                                              uint32_t(x->lhits_cap), x->count);
            CUDA_CHECK(cudaGetLastError());
            CUDA_CHECK(cudaMemcpyAsync(x->h_count, x->count, sizeof(uint32_t), cudaMemcpyDeviceToHost, x->stream));
            CUDA_CHECK(cudaStreamSynchronize(x->stream));
            if(*x->h_count <= x->lhits_cap) break;
            ensure(x->lhits, x->lhits_cap, *x->h_count);
        }
        size_t m = *x->h_count, old = hits.size();
        hits.resize(old + m);
        if(m) CUDA_CHECK(cudaMemcpyAsync(hits.data() + old, x->lhits, m * sizeof(mcl::large_hit), cudaMemcpyDeviceToHost, x->stream));
        CUDA_CHECK(cudaStreamSynchronize(x->stream));
        release(x);
    }
};

} // namespace

max_composite_engine *create_max_composite_gpu_engine(int device, std::string &error) {
    int n = 0;
    cudaError_t e = cudaGetDeviceCount(&n);
    if(e != cudaSuccess) {
        error = cudaGetErrorString(e);
        return nullptr;
    }
    if(device < 0 || device >= n) {
        error = "GPU " + std::to_string(device) + " がありません (" + std::to_string(n) + "台)";
        return nullptr;
    }
    return new gpu_engine(device);
}
