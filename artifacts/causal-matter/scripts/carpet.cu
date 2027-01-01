// Exhaustive FP64 reference for Carpet::new(seed, site, levels).exact().
// nvcc -O3 -arch=native --fmad=false scripts/carpet.cu -o carpet
// ./carpet 22 1 1768 >rates.tsv
//
// Each thread visits one prefix and expands all its remaining descendants.
// Reductions replay the parent weights in binary tree order. No atomics,
// area rescaling, floating-point reassociation or cutoff by contribution.
#include <cuda_runtime.h>
#include <algorithm>
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <vector>

using U64 = unsigned long long;
constexpr unsigned tail = 6;
constexpr unsigned tile_bits = 8;
constexpr unsigned tile = 1u << tile_bits;

__host__ __device__ __forceinline__ U64 mix(U64 x) {
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

__device__ __forceinline__ double weight(U64 word) {
    return 0.28125 + (0.4375 / 16777216.0) * unsigned(word & 0xffffff);
}

__device__ __forceinline__ double contrast(U64 word, double radius) {
    const double magnitude =
        0.453125 + (0.4375 / 16777216.0) * unsigned((word >> 24) & 0xffffff);
    return (word >> 63 ? -magnitude : magnitude) * radius;
}

template<unsigned depth>
__device__ __forceinline__ double subtree(U64 key, U64 id, double k, double radius) {
    const U64 word = mix(key ^ id);
    const double w = weight(word);
    const double delta = contrast(word, radius);
    const double a = subtree<depth - 1>(key, 2 * id, k + (1.0 - w) * delta, radius * 0.35);
    const double b = subtree<depth - 1>(key, 2 * id + 1, k - w * delta, radius * 0.35);
    return w * a + (1.0 - w) * b;
}

template<>
__device__ __forceinline__ double subtree<0>(U64, U64, double k, double) {
    return k / (1.0 + k);
}

__device__ __forceinline__ double visit(U64 key, unsigned prefix, unsigned levels, unsigned path) {
    U64 id = 1;
    double k = 1.0, radius = 0.90;
    for (unsigned shift = prefix; shift != 0; --shift) {
        const U64 word = mix(key ^ id);
        const double w = weight(word);
        const double delta = contrast(word, radius);
        const unsigned right = (path >> (shift - 1)) & 1;
        k = right ? k - w * delta : k + (1.0 - w) * delta;
        id = 2 * id + right;
        radius *= 0.35;
    }
    switch (levels - prefix) {
        case 0: return subtree<0>(key, id, k, radius);
        case 1: return subtree<1>(key, id, k, radius);
        case 2: return subtree<2>(key, id, k, radius);
        case 3: return subtree<3>(key, id, k, radius);
        case 4: return subtree<4>(key, id, k, radius);
        case 5: return subtree<5>(key, id, k, radius);
        default: return subtree<6>(key, id, k, radius);
    }
}

// One site per grid row. A block always spans a complete subtree. In later
// passes, each thread reads a previous block's root instead of visiting leaves.
template<bool first>
__global__ void collapse(U64 seed_key, unsigned start, unsigned levels,
                         unsigned prefix, const double* in, double* out) {
    __shared__ double buf[2][tile];
    const unsigned lane = threadIdx.x;
    const unsigned base = blockIdx.x * blockDim.x;
    const U64 key = mix(seed_key ^ (start + blockIdx.y));
    const unsigned path = base + lane;
    buf[0][lane] = first ? visit(key, prefix, levels, path)
                         : in[(size_t(blockIdx.y) << prefix) + path];

    unsigned first_id = (1u << prefix) + base;
    unsigned bank = 0;
    for (unsigned span = blockDim.x / 2; span; span >>= 1) {
        __syncthreads();
        first_id >>= 1;
        if (lane < span) {
            const double w = weight(mix(key ^ (first_id + lane)));
            buf[bank ^ 1][lane] =
                w * buf[bank][2 * lane] + (1.0 - w) * buf[bank][2 * lane + 1];
        }
        bank ^= 1;
    }
    if (lane == 0) out[size_t(blockIdx.y) * gridDim.x + blockIdx.x] = buf[bank][0];
}

static void check(cudaError_t status, const char* operation) {
    if (status != cudaSuccess) {
        std::fprintf(stderr, "%s failed, %s\n", operation, cudaGetErrorString(status));
        std::exit(1);
    }
}
#define CUDA(call) check((call), #call)

static bool parse(const char* text, U64 limit, U64& value) {
    if (!*text) return false;
    for (const char* p = text; *p; ++p) if (*p < '0' || *p > '9') return false;
    errno = 0;
    value = std::strtoull(text, nullptr, 10);
    return errno == 0 && value <= limit;
}

int main(int argc, char** argv) {
    U64 depth, seed, sites;
    if (argc != 4 || !parse(argv[1], 32, depth) || !parse(argv[2], ULLONG_MAX, seed) ||
        !parse(argv[3], UINT_MAX, sites)) {
        std::fprintf(stderr, "usage: %s LEVELS(0..32) SEED(u64) COUNT(u32)\n", argv[0]);
        return 2;
    }
    if (sites == 0) return 0;
    const U64 seed_key = mix(seed ^ 0xc4a79f7d341b84d1ULL);
    const unsigned levels = unsigned(depth), count = unsigned(sites);
    const unsigned prefix = levels > tail ? levels - tail : 0;
    const unsigned blocks = 1u << (prefix - std::min(prefix, tile_bits));
    const unsigned batch = std::min(count, std::min(65535u, (1u << 24) / blocks));
    const unsigned second = std::max(1u, blocks / tile);
    std::vector<double> host(batch);
    double *a = nullptr, *b = nullptr;
    cudaEvent_t begin, end;
    int device;
    cudaDeviceProp prop;
    CUDA(cudaGetDevice(&device));
    CUDA(cudaGetDeviceProperties(&prop, device));
    CUDA(cudaMalloc(reinterpret_cast<void**>(&a), sizeof(double) * batch * blocks));
    CUDA(cudaMalloc(reinterpret_cast<void**>(&b), sizeof(double) * batch * second));
    CUDA(cudaEventCreate(&begin));
    CUDA(cudaEventCreate(&end));

    double total_ms = 0;
    for (unsigned start = 0; start < count;) {
        const unsigned n = std::min(batch, count - start);
        CUDA(cudaEventRecord(begin));
        unsigned p = prefix;
        double* in = b;
        double* out = a;
        do {
            const unsigned bits = std::min(p, tile_bits);
            const dim3 grid(1u << (p - bits), n);
            if (p == prefix)
                collapse<true><<<grid, 1u << bits>>>(seed_key, start, levels, p, in, out);
            else
                collapse<false><<<grid, 1u << bits>>>(seed_key, start, levels, p, in, out);
            CUDA(cudaGetLastError());
            std::swap(in, out);
            p -= bits;
        } while (p);
        CUDA(cudaEventRecord(end));
        CUDA(cudaEventSynchronize(end));
        float ms;
        CUDA(cudaEventElapsedTime(&ms, begin, end));
        total_ms += ms;
        CUDA(cudaMemcpy(host.data(), in, n * sizeof(double), cudaMemcpyDeviceToHost));
        for (unsigned i = 0; i != n; ++i) {
            const double rate = host[i];
            if (!std::isfinite(rate) || rate <= 0 || rate > 0.500000000001) {
                std::fprintf(stderr, "invalid rate at site %u, %.17g\n", start + i, rate);
                return 1;
            }
            std::printf("%u\t%.17g\n", start + i, rate);
        }
        start += n;
    }
    CUDA(cudaEventDestroy(begin));
    CUDA(cudaEventDestroy(end));
    CUDA(cudaFree(a));
    CUDA(cudaFree(b));
    if (std::fflush(stdout) || std::ferror(stdout)) {
        std::fprintf(stderr, "failed to write rates\n");
        return 1;
    }
    std::fprintf(stderr, "%s levels=%u seed=%llu sites=%u leaves=%llu kernels_ms=%.6f\n",
                 prop.name, levels, seed, count, sites << levels, total_ms);
    return 0;
}
