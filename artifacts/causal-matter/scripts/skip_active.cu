// Independent dense FP64 activity check for MINERAL.md, one case per process.
// nvcc -O3 -std=c++17 -arch=sm_90 --fmad=false scripts/skip_active.cu -o skip_active
// c++ -O3 -std=c++17 -ffp-contract=off -DSKIP_HOST -x c++ scripts/skip_active.cu -o skip_active_host
//
// stdin  n seed pulses, then duration j and 24 triples per pulse (-1 -1 -1 reflects)
// j marks the first skipped step (zero-based). The dense solver executes all k steps.
// stdout per pulse, 24 (fresh - spent) triples, mean a, b, t, 4m, then
// 0.5 mean |d - mean d|, mean |d|, mean d for d = 4(m_k - m_j).
// Sum the last three columns separately across pulses. j = k gives three zeros.
// Multiply concentration differences by 0.05 for signed inward amounts.
// Fixed reduction trees permit replay. Their roundoff can differ from linear sums.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

#ifdef SKIP_HOST
#define DEVICE inline
#define BOTH inline
#else
#include <cuda_runtime.h>
#define DEVICE __device__ __forceinline__
#define BOTH __host__ __device__ __forceinline__
void check(cudaError_t result) {
    if (result != cudaSuccess) throw std::runtime_error(cudaGetErrorString(result));
}
#endif

constexpr int patches = 24;
constexpr double bath_volume = 0.05;
constexpr double capacity = 0.25;

struct Water {
    double a, b, t;
    DEVICE Water towards(Water other, double weight) const {
        return {weight * (other.a - a), weight * (other.b - b), weight * (other.t - t)};
    }
    BOTH void add(Water q, double scale = 1.0) {
        a += scale * q.a;
        b += scale * q.b;
        t += scale * q.t;
    }
};

struct Cell {
    Water water;
    double m;
};

// Structure of arrays for contiguous reads by threads in the same row.
struct Fields {
    double *a, *b, *t, *d;
    DEVICE Water at(int i) const { return {a[i], b[i], t[i]}; }
    DEVICE void put(int i, Water w, double diffusivity) const {
        a[i] = w.a;
        b[i] = w.b;
        t[i] = w.t;
        d[i] = diffusivity;
    }
};

struct Cube {
    int n;
    Fields old, next;
    double *g, *m;
    Water *baths, *transfers;
};

struct Initialize {
    Cube cube;
    double coefficients[9];
    Initialize(Cube c, std::uint64_t seed) : cube(c) {
        for (double &k : coefficients) {
            seed += 0x9e3779b97f4a7c15ULL;
            auto z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            k = 0.03 * (double((z ^ (z >> 31)) >> 11) / double(1ULL << 52) - 1.0);
        }
    }
    DEVICE double warp(int j, double u, double v, double w) const {
        const double *k = coefficients + j;
        double shift = k[0] + k[1] * (2 * v - 1) + k[2] * (2 * w - 1);
        return u + 4 * u * (1 - u) * shift;
    }
    DEVICE static double outside(double u, double v) {
        double r2 = (u * u + v * v) / (0.12 * 0.12);
        return 1 - 1 / (1 + r2 * r2);
    }
    DEVICE void operator()(int i) const {
        int n = cube.n;
        double u = (i % n + 0.5) / n;
        double v = (i / n % n + 0.5) / n;
        double w = (i / (n * n) + 0.5) / n;
        double x = warp(0, u, v, w), y = warp(3, v, w, u), z = warp(6, w, u, v);
        double background = outside(y - 0.25, z - 0.35) * outside(y - 0.75, z - 0.65);
        for (int j = 0; j < 2; ++j) {
            double center = 0.25 + 0.5 * j;
            background *= outside(x - center, z - (0.2 + 0.6 * y));
            background *= outside(x - center, y - 0.5);
        }
        double g = 1 - 0.85 * background;
        cube.g[i] = g;
        cube.m[i] = 0;
        cube.old.put(i, {}, g);
    }
};

struct Advance {
    Cube cube;
    double dt, h, interior_weight, surface_weight;

    DEVICE void interior(Water &sum, Water w, double d, int j) const {
        double neighbor = cube.old.d[j];
        double harmonic = 2 * d * neighbor / (d + neighbor);
        sum.add(w.towards(cube.old.at(j), interior_weight * harmonic));
    }
    DEVICE void exterior(Water &sum, Water w, double d, int face, int u, int v) const {
        int half = cube.n / 2;
        int p = 4 * face + u / half + 2 * (v / half);
        Water bath = cube.baths[p];
        if (bath.a < 0) return;
        double conductance = 1 / (0.125 + 0.5 * h / d);
        Water q = w.towards(bath, surface_weight * conductance);
        sum.add(q);
        // One writer per patch slot, even at edges and corners.
        cube.transfers[(p * half + v % half) * half + u % half] = q;
    }
    DEVICE void operator()(int i) const {
        int n = cube.n, x = i % n, y = i / n % n, z = i / (n * n);
        Water w = cube.old.at(i), sum{};
        double d = cube.old.d[i];
        // Gather the same symmetric face weight at both ends. The old fields
        // stay immutable. This order matches the serial forward-face sweep.
        if (z > 0)     interior(sum, w, d, i - n * n);
        if (y > 0)     interior(sum, w, d, i - n);
        if (x > 0)     interior(sum, w, d, i - 1);
        if (x + 1 < n) interior(sum, w, d, i + 1);
        if (y + 1 < n) interior(sum, w, d, i + n);
        if (z + 1 < n) interior(sum, w, d, i + n * n);
        if (x == 0)     exterior(sum, w, d, 0, y, z);
        if (x == n - 1) exterior(sum, w, d, 1, y, z);
        if (y == 0)     exterior(sum, w, d, 2, x, z);
        if (y == n - 1) exterior(sum, w, d, 3, x, z);
        if (z == 0)     exterior(sum, w, d, 4, x, y);
        if (z == n - 1) exterior(sum, w, d, 5, x, y);

        // Only this cell uses m. Its neighbors read the buffered D instead.
        w.add(sum);
        double m = cube.m[i], filled = m / capacity;
        double excess = w.a * w.b - 0.0225;
        double extent = dt * 32 * excess * (excess > 0 ? 1 - filled : filled);
        m += extent;
        w.a -= extent;
        w.b -= extent;
        double free = 1 - m / capacity;
        cube.m[i] = m;
        cube.next.put(i, w, cube.g[i] * (0.01 + 0.99 * free * free * free));
    }
};

constexpr int lanes = 256;
DEVICE Water subtotal(const Water *q, int count, int lane) {
    Water sum{};
    for (int j = lane; j < count; j += lanes) sum.add(q[j]);
    return sum;
}

// Each patch updates only after every cell has used the previous bath.
#ifdef SKIP_HOST
void debit(Cube cube, int count, double scale) {
    for (int p = 0; p < patches; ++p) {
        if (cube.baths[p].a < 0) continue;
        Water part[lanes];
        for (int i = 0; i < lanes; ++i)
            part[i] = subtotal(cube.transfers + p * count, count, i);
        for (int s = lanes / 2; s; s /= 2)
            for (int i = 0; i < s; ++i) part[i].add(part[i + s]);
        cube.baths[p].add(part[0], scale);
    }
}
#else
__global__ void debit(Cube cube, int count, double scale) {
    int p = blockIdx.x, i = threadIdx.x;
    if (cube.baths[p].a < 0) return;
    __shared__ Water part[lanes];
    part[i] = subtotal(cube.transfers + p * count, count, i);
    for (int s = lanes / 2; s; s /= 2) {
        __syncthreads();
        if (i < s) part[i].add(part[i + s]);
    }
    if (i == 0) cube.baths[p].add(part[0], scale);
}

template<class Operation>
__global__ void parallel(int count, Operation op) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < count) op(i);
}
#endif

template<class Operation>
void apply(int count, Operation op) {
#ifdef SKIP_HOST
    for (int i = 0; i < count; ++i) op(i);
#else
    parallel<<<(count + lanes - 1) / lanes, lanes>>>(count, op);
    check(cudaGetLastError());
#endif
}

// Copy only a bounded array of partial inventory sums back after each pulse.
constexpr int groups = 4096;
struct Inventory {
    Cube cube;
    int count;
    Cell *part;
    DEVICE void operator()(int lane) const {
        Cell sum{};
        for (int i = lane; i < count; i += groups) {
            sum.water.add(cube.old.at(i));
            sum.m += cube.m[i];
        }
        part[lane] = sum;
    }
};

// Sample only the solid. Never reset the finite baths or change the step size.
struct Snapshot {
    const double *m;
    double *start;
    DEVICE void operator()(int i) const { start[i] = m[i]; }
};

struct Totals {
    double change, absolute;
};

// Use the same fixed groups as the inventory. Center the second pass at
// the mean of the cellwise changes, avoiding cancellation of two inventories.
struct Measure {
    const double *start, *end;
    int count;
    double center;
    Totals *part;
    DEVICE void operator()(int lane) const {
        Totals sum{};
        for (int i = lane; i < count; i += groups) {
            double d = (end[i] - start[i]) / capacity;
            sum.change += d;
            sum.absolute += std::fabs(d - center);
        }
        part[lane] = sum;
    }
};

template<class T>
struct Buffer {
    T *ptr;
    Buffer(const Buffer &) = delete;
    Buffer &operator=(const Buffer &) = delete;
#ifdef SKIP_HOST
    explicit Buffer(int size) : ptr(new T[size]) {}
    ~Buffer() { delete[] ptr; }
    void put(const T *src, int size) { std::copy_n(src, size, ptr); }
    void get(T *dst, int size) const { std::copy_n(ptr, size, dst); }
#else
    explicit Buffer(int size) { check(cudaMalloc(&ptr, sizeof(T) * size)); }
    ~Buffer() { cudaFree(ptr); }
    void put(const T *src, int size) {
        check(cudaMemcpy(ptr, src, size * sizeof(T), cudaMemcpyHostToDevice));
    }
    void get(T *dst, int size) const {
        check(cudaMemcpy(dst, ptr, size * sizeof(T), cudaMemcpyDeviceToHost));
    }
#endif
};

struct Pulse {
    double duration;
    int steps, skip_start;
    std::array<Water, patches> fresh;
};

void simulate(int n, std::uint64_t seed, const std::vector<Pulse> &pulses) {
    int size = n * n * n;
    double h = 1.0 / n, volume = 1.0 / size;
    Buffer<double> fields(10 * size);
    Buffer<Water> baths(patches), transfers(6 * n * n);
    Buffer<Cell> partial(groups);
    Buffer<double> start(size);
    Buffer<Totals> activity(groups);
    auto field = [size](double *p) { return Fields{p, p + size, p + 2 * size, p + 3 * size}; };
    Cube cube{n, field(fields.ptr), field(fields.ptr + 4 * size),
              fields.ptr + 8 * size, fields.ptr + 9 * size, baths.ptr, transfers.ptr};
    apply(size, Initialize(cube, seed));
    std::cout << std::setprecision(17);
    for (const Pulse &pulse : pulses) {
        baths.put(pulse.fresh.data(), patches);
        int steps = pulse.steps;
        double dt = pulse.duration / steps;
        for (int step = 0; step < steps; ++step) {
            if (step == pulse.skip_start) apply(size, Snapshot{cube.m, start.ptr});
            apply(size, Advance{cube, dt, h, dt / (h * h), dt / h});
#ifdef SKIP_HOST
            debit(cube, n * n / 4, -volume / bath_volume);
#else
            debit<<<patches, lanes>>>(cube, n * n / 4, -volume / bath_volume);
            check(cudaGetLastError());
#endif
            std::swap(cube.old, cube.next);
        }
        apply(groups, Inventory{cube, size, partial.ptr});
        std::array<Cell, groups> buckets;
        std::array<Water, patches> spent;
        partial.get(buckets.data(), groups);
        baths.get(spent.data(), patches);
        Cell total{};
        for (Cell c : buckets) {
            total.water.add(c.water);
            total.m += c.m;
        }
        double witness = 0.0, absolute = 0.0, change = 0.0;
        if (pulse.skip_start < steps) {
            auto measure = [&](double center) {
                apply(groups, Measure{start.ptr, cube.m, size, center, activity.ptr});
                std::array<Totals, groups> parts;
                activity.get(parts.data(), groups);
                Totals sums{};
                for (Totals x : parts) {
                    sums.change += x.change;
                    sums.absolute += x.absolute;
                }
                return sums;
            };
            Totals raw = measure(0.0);
            change = raw.change * volume;
            absolute = raw.absolute * volume;
            witness = 0.5 * measure(change).absolute * volume;
        }
        for (int p = 0; p < patches; ++p) {
            Water diff = pulse.fresh[p];
            diff.add(spent[p], -1.0);
            std::cout << diff.a << '\t' << diff.b << '\t' << diff.t << '\t';
        }
        std::cout << total.water.a * volume << '\t' << total.water.b * volume << '\t'
                  << total.water.t * volume << '\t' << total.m * volume / capacity << '\t'
                  << witness << '\t' << absolute << '\t' << change << '\n';
    }
}

int main() try {
    int n, count;
    std::uint64_t seed;
    if (!(std::cin >> n >> std::ws) || n < 4 || n > 256 || n % 2 ||
        std::cin.peek() == '-' || !(std::cin >> seed >> count) || count < 1)
        throw std::runtime_error("expected even n in [4,256], unsigned seed and positive pulse count");
    std::vector<Pulse> pulses;
    for (int j = 0; j < count; ++j) {
        Pulse pulse;
        if (!(std::cin >> pulse.duration) || !(pulse.duration > 0 && pulse.duration <= 1))
            throw std::runtime_error("expected duration in (0,1]");
        pulse.steps = int(std::ceil(pulse.duration * (10 * n * n + 256)));
        if (!(std::cin >> pulse.skip_start) || pulse.skip_start < 0 || pulse.skip_start > pulse.steps)
            throw std::runtime_error("expected first skipped step in [0,k]");
        for (Water &w : pulse.fresh) {
            if (!(std::cin >> w.a >> w.b >> w.t) ||
                !((w.a == -1 && w.b == -1 && w.t == -1) ||
                  (w.a >= 0 && w.a <= 1 && w.b >= 0 && w.b <= 1 && w.t >= 0 && w.t <= 1)))
                throw std::runtime_error("expected -1 -1 -1 or bath triple in [0,1]");
        }
        pulses.push_back(pulse);
    }
    std::cin >> std::ws;
    if (!std::cin.eof()) throw std::runtime_error("unexpected trailing input");
    simulate(n, seed, pulses);
    return 0;
} catch (const std::exception &e) {
    std::cerr << "skip_active: " << e.what() << '\n';
    return 1;
}
