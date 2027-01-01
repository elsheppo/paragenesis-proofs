// FP64 finite-bath stabilized recurrence. Include from another .cu with
// ACTIVE_NO_MAIN defined to keep only the API. Use -I/path/to/scripts.
// nvcc -O3 -std=c++17 -arch=native --fmad=false -I../../scripts active.cu -o active
// c++ -O3 -std=c++17 -ffp-contract=off -DSKIP_HOST -I../../scripts -x c++ active.cu -o active_host
// ./active SPAN [DENSE_PREFIX] <case.txt
#ifndef ACTIVE_DEVICE_ENGINE_INCLUDED
#define ACTIVE_DEVICE_ENGINE_INCLUDED
#define main skip_dense_main
#include "skip_gpu.cu"
#undef main
#include <chrono>
#include <memory>
#include <string>

// Layout of each contiguous state: a, b, t, m, d (cached mobility).
// The first four arrays include 24 bath slots after n^3 bulk cells.
// Only the x,y states have meaningful d values, only on bulk cells.
struct State {
    double *a, *b, *t, *m, *d;

    DEVICE Water water(int i) const { return {a[i], b[i], t[i]}; }
    DEVICE Cell cell(int i) const { return {water(i), m[i]}; }
    DEVICE void put(int i, Cell v) const {
        a[i] = v.water.a;
        b[i] = v.water.b;
        t[i] = v.water.t;
        m[i] = v.m;
    }
};

struct ActiveMix {
    double mu, nu, tau, cor;

    DEVICE double blend(double x, double prev, double older, double delta, double initial) const {
        return x + mu * (prev - x) + nu * (older - x) + tau * delta + cor * initial;
    }
};

// Matches examples/active/stage.rs. Increment is F(x)-x for one discrete
// step, including the finite bath update and post-transport reaction.
inline std::vector<ActiveMix> recurrence(int k) {
    if (k < 1) throw std::invalid_argument("span must be positive");
    if (k == 1) return {};
    int s = std::max(2, int(std::ceil(std::sqrt(3.2 * k))));
    double w = 1. + 2. / (double(s) * s);
    std::vector<std::array<double, 3>> t(s + 1);
    t[0] = {1., 0., 0.};
    t[1] = {w, 1., 0.};
    for (int j = 2; j <= s; ++j) {
        auto [a, b, c] = t[j - 1];
        auto [x, y, z] = t[j - 2];
        t[j] = {2. * w * a - x, 2. * (a + w * b) - y, 2. * (2. * b + w * c) - z};
    }
    double d = (k - 1.) * t[s][1] / t[s][2];
    double old = 1., prev = 1. / d;
    std::vector<ActiveMix> out;
    out.reserve(s - 1);
    for (int j = 2; j <= s; ++j) {
        double b = (1. + d * t[j][2] / t[j][1]) / (d * t[j][1]);
        double tau = 2. * d * b / prev;
        out.push_back({2. * w * b / prev, -b / old, tau, tau * (prev * t[j-1][0] - 1.)});
        old = prev;
        prev = b;
    }
    return out;
}

enum class Mode { dense, start, mix, diff };

DEVICE double active_clip(double x, double limit) {
    return x < 0. ? 0. : (x > limit ? limit : x);
}

template<Mode mode>
struct ActiveStage {
    int n, cells;
    unsigned enabled;
    double dt, q;
    State from, start, init, dst;
    double *g;
    Water *transfers;
    ActiveMix mix;
    bool first_mix, project;

    template<bool bath>
    DEVICE void emit(int i, Cell prev, Cell delta) const {
        if constexpr (mode == Mode::diff) {
            dst.put(i, delta);
            return;
        }
        Cell result;
        if constexpr (mode == Mode::mix) {
            Cell x = start.cell(i);
            // The first older stage aliases the start, later ones are local
            // reads of the destination. Only 'from' ever has neighbor reads.
            Cell old = first_mix ? x : dst.cell(i);
            Cell f = init.cell(i);
            result.water.a = mix.blend(x.water.a, prev.water.a, old.water.a, delta.water.a, f.water.a);
            result.water.b = mix.blend(x.water.b, prev.water.b, old.water.b, delta.water.b, f.water.b);
            result.water.t = mix.blend(x.water.t, prev.water.t, old.water.t, delta.water.t, f.water.t);
            result.m = mix.blend(x.m, prev.m, old.m, delta.m, f.m);
        } else {
            if constexpr (mode == Mode::start) init.put(i, delta);
            result = prev;
            result.water.add(delta.water);
            result.m += delta.m;
        }
        if constexpr (!bath) {
            if constexpr (mode != Mode::dense) {
                if (project) {
                    double m = active_clip(result.m, capacity);
                    result.water.a += result.m - m;
                    result.water.b += result.m - m;
                    result.m = m;
                }
            }
            double u = active_clip(1. - 4. * result.m, 1.);
            dst.d[i] = g[i] * (0.01 + 0.99 * u * u * u);
        }
        dst.put(i, result);
    }

    template<bool behind>
    DEVICE void neighbor(Water &sum, Water w, double d, int j) const {
        double b = from.d[j];
        // Match the forward-edge evaluation order at both endpoints.
        double k = q * 2. * (behind ? b : d) * (behind ? d : b) / (d + b);
        sum.add(w.towards(from.water(j), k));
    }

    DEVICE void port(Water &sum, Water w, double d, int face, int u, int v) const {
        int h = n / 2;
        int p = 4 * face + (u >= h) + 2 * (v >= h);
        if (!(enabled & (1u << p))) return;
        double k = q * 2. * d / (1. + 0.25 * n * d);
        Water r = w.towards(from.water(cells + p), k);
        sum.add(r);
        transfers[(p * h + v % h) * h + u % h] = r;
    }

    DEVICE void operator()(int i) const {
        const int line = i / n, x = i - n * line, z = line / n, y = line - n * z;
        const double d = from.d[i];
        Cell prev = from.cell(i);
        Water w = prev.water, r{};
        if (z > 0) neighbor<true>(r, w, d, i - n * n);
        if (y > 0) neighbor<true>(r, w, d, i - n);
        if (x > 0) neighbor<true>(r, w, d, i - 1);
        if (x + 1 < n) neighbor<false>(r, w, d, i + 1);
        if (y + 1 < n) neighbor<false>(r, w, d, i + n);
        if (z + 1 < n) neighbor<false>(r, w, d, i + n * n);
        if (x == 0)     port(r, w, d, 0, y, z);
        if (x == n - 1) port(r, w, d, 1, y, z);
        if (y == 0)     port(r, w, d, 2, x, z);
        if (y == n - 1) port(r, w, d, 3, x, z);
        if (z == 0)     port(r, w, d, 4, x, y);
        if (z == n - 1) port(r, w, d, 5, x, y);
        double e = (w.a + r.a) * (w.b + r.b) - 0.0225;
        double f = active_clip(4. * prev.m, 1.);
        double extent = dt * 32. * e * (e >= 0. ? 1. - f : f);
        r.a -= extent;
        r.b -= extent;
        emit<false>(i, prev, {r, extent});
    }

    DEVICE void finish_bath(int p, Water r) const {
        const int i = cells + p;
        const double scale = cells * bath_volume;
        emit<true>(i, from.cell(i), {{-r.a / scale, -r.b / scale, -r.t / scale}, 0.});
        dst.d[i] = 0.;
    }
};

#ifndef SKIP_HOST
template<Mode mode>
__global__ void active_baths(ActiveStage<mode> stage) {
    int p = blockIdx.x, i = threadIdx.x;
    if (!(stage.enabled & (1u << p))) {
        if (i == 0) stage.finish_bath(p, {});
        return;
    }
    int length = stage.n * stage.n / 4;
    __shared__ Water bucket[lanes];
    bucket[i] = subtotal(stage.transfers + p * length, length, i);
    for (int s = lanes / 2; s >= 64; s >>= 1) {
        __syncthreads();
        if (i < s) bucket[i].add(bucket[i + s]);
    }
    __syncthreads();
    if (i < 32) {
        Water sum = bucket[i];
        sum.add(bucket[i + 32]);
        for (int s = 16; s; s >>= 1) {
            sum.a += __shfl_down_sync(0xffffffffu, sum.a, s);
            sum.b += __shfl_down_sync(0xffffffffu, sum.b, s);
            sum.t += __shfl_down_sync(0xffffffffu, sum.t, s);
        }
        if (i == 0) stage.finish_bath(p, sum);
    }
}
#endif

struct ActiveInstall {
    State dst;
    int cells;
    const Water *data;
    DEVICE void operator()(int p) const {
        Water w = data[p];
        dst.put(cells + p, {w.a < 0 ? Water{} : w, 0.});
        dst.d[cells + p] = 0.;
    }
};

struct ActiveGather {
    State src;
    int cells;
    Water *dst;
    DEVICE void operator()(int p) const { dst[p] = src.water(cells + p); }
};

struct Engine {
    int n, cells, count, steps = 0, tick = 0;
    double *g, dt = 0.;
    unsigned enabled = 0;
    State x, f0, y, f1;
    Pulse pulse{};

private:
    State aux;
    int pending = 0;
    Buffer<double> memory;
    Buffer<Water> transfers, fresh, spent;
    Buffer<Cell> partial;
    std::unique_ptr<Buffer<double>> saved;
    Pulse saved_pulse{};
    int saved_tick = 0;

    static int dimension(int size) {
        if (size < 4 || size > 256 || size % 2) throw std::invalid_argument("even n required in [4,256]");
        return size;
    }
    State state(int k) {
        double *p = memory.ptr + 5 * k * count;
        return {p, p + count, p + 2 * count, p + 3 * count, p + 4 * count};
    }
    Cube as_cube() const {
        return {n, {x.a, x.b, x.t, x.d}, {}, g, x.m, nullptr, transfers.ptr};
    }
    void configure(const Pulse &p) {
        if (!(p.duration > 0. && p.duration <= 1.)) throw std::invalid_argument("invalid duration");
        pulse = p;
        steps = int(std::ceil(p.duration * (10 * n * n + 256)));
        tick = pending = 0;
        dt = p.duration / steps;
        enabled = 0;
        for (int j = 0; j < patches; ++j)
            if (p.fresh[j].a >= 0.) enabled |= 1u << j;
    }
    template<Mode mode>
    void stage(State from, State dst, ActiveMix mix = {}, bool first = false, bool project = false) {
        ActiveStage<mode> op{n, cells, enabled, dt, dt * (n * n), from, x, f0, dst,
                             g, transfers.ptr, mix, first, project};
        apply(cells, op);
#ifdef SKIP_HOST
        const int length = n * n / 4;
        for (int p = 0; p < patches; ++p) {
            if (!(enabled & (1u << p))) {
                op.finish_bath(p, {});
                continue;
            }
            Water bucket[lanes];
            for (int i = 0; i < lanes; ++i)
                bucket[i] = subtotal(transfers.ptr + p * length, length, i);
            for (int s = lanes / 2; s; s >>= 1)
                for (int i = 0; i < s; ++i) bucket[i].add(bucket[i + s]);
            op.finish_bath(p, bucket[0]);
        }
#else
        active_baths<<<patches, lanes>>>(op);
        check(cudaGetLastError());
#endif
    }

    void copy(double *dst, const double *src) {
#ifdef SKIP_HOST
        std::copy_n(src, 5 * count, dst);
#else
        check(cudaMemcpyAsync(dst, src, sizeof(double) * 5 * count, cudaMemcpyDeviceToDevice));
#endif
    }

public:
    Engine(int size, std::uint64_t seed)
        : n(dimension(size)), cells(n * n * n), count(cells + patches), memory(26 * count),
          transfers(6 * n * n), fresh(patches), spent(patches), partial(groups) {
        x = state(0);
        y = state(1);
        aux = state(2);
        f0 = state(3);
        f1 = state(4);
        g = memory.ptr + 25 * count;
        apply(cells, Initialize(as_cube(), seed));
    }

    // Every operation uses the default stream. Begin installs new baths
    // without modifying the current material. Snapshots also retain baths.
    void begin(const Pulse &p) {
        configure(p);
        fresh.put(p.fresh.data(), patches);
        apply(patches, ActiveInstall{x, cells, fresh.ptr});
    }
    void save() {
        if (!steps) throw std::logic_error("begin a pulse before saving");
        if (!saved) saved = std::make_unique<Buffer<double>>(5 * count);
        copy(saved->ptr, x.a);
        saved_pulse = pulse;
        saved_tick = tick;
    }
    void restore() {
        if (!saved) throw std::logic_error("missing snapshot");
        configure(saved_pulse);
        tick = saved_tick;
        copy(x.a, saved->ptr);
    }

    void dense(int k) {
        if (!steps || k < 0 || k > steps - tick) throw std::invalid_argument("invalid dense prefix");
        pending = 0;
        while (k--) {
            stage<Mode::dense>(x, y);
            std::swap(x, y);
            ++tick;
        }
    }

    // Does not overwrite x or advance tick. The next proposal can replace
    // this one directly. Returns stage count excluding optional endpoint F-I.
    int propose(int span, bool endpoint = true) {
        if (span < 1 || span > steps - tick) throw std::invalid_argument("invalid span");
        auto coeff = recurrence(span);
        stage<Mode::start>(x, y, {}, false, coeff.empty());
        bool first = true;
        for (const auto &m : coeff) {
            stage<Mode::mix>(y, aux, m, first, &m == &coeff.back());
            std::swap(y, aux);
            first = false;
        }
        if (endpoint) stage<Mode::diff>(y, f1);
        pending = span;
        return 1 + int(coeff.size());
    }
    void accept() {
        if (!pending) throw std::logic_error("missing proposal");
        std::swap(x, y);
        tick += pending;
        pending = 0;
    }

    std::array<double, 76> observe() {
        if (!steps) throw std::logic_error("missing pulse");
        apply(groups, Inventory{as_cube(), cells, partial.ptr});
        apply(patches, ActiveGather{x, cells, spent.ptr});
        std::array<Cell, groups> buckets;
        std::array<Water, patches> baths;
        partial.get(buckets.data(), groups);
        spent.get(baths.data(), patches);
        std::array<double, 76> row{};
        for (int p = 0; p < patches; ++p) {
            if (!(enabled & (1u << p))) continue;
            Water w = pulse.fresh[p];
            w.add(baths[p], -1.);
            row[3*p] = w.a;
            row[3*p+1] = w.b;
            row[3*p+2] = w.t;
        }
        Cell total{};
        for (const auto &c : buckets) {
            total.water.add(c.water);
            total.m += c.m;
        }
        row[72] = total.water.a / cells;
        row[73] = total.water.b / cells;
        row[74] = total.water.t / cells;
        row[75] = 4. * total.m / cells;
        return row;
    }
};

#ifndef ACTIVE_NO_MAIN
static int positive_arg(const char *s, int allow_zero = 0) {
    std::string text(s);
    std::size_t used = 0;
    int v = std::stoi(text, &used);
    if (used != text.size() || v < (allow_zero ? 0 : 1)) throw std::invalid_argument("invalid integer");
    return v;
}

static void synchronize_active() {
#ifndef SKIP_HOST
    check(cudaDeviceSynchronize());
#endif
}

int main(int argc, char **argv) try {
    if (argc < 2 || argc > 3) throw std::invalid_argument("usage: active SPAN [DENSE_PREFIX]");
    int span = positive_arg(argv[1]);
    int prefix = argc == 3 ? positive_arg(argv[2], 1) : 0;
    int n, count;
    std::uint64_t seed;
    if (!(std::cin >> n >> std::ws) || std::cin.peek() == '-' ||
        !(std::cin >> seed >> count) || count < 1) throw std::invalid_argument("invalid header");
    Engine e(n, seed);
    std::cout << std::setprecision(17);
    for (int j = 0; j < count; ++j) {
        Pulse p;
        if (!(std::cin >> p.duration)) throw std::invalid_argument("missing duration");
        for (auto &w : p.fresh) {
            if (!(std::cin >> w.a >> w.b >> w.t) ||
                !((w.a == -1 && w.b == -1 && w.t == -1) ||
                  (w.a >= 0 && w.a <= 1 && w.b >= 0 && w.b <= 1 && w.t >= 0 && w.t <= 1)))
                throw std::invalid_argument("invalid bath");
        }
        e.begin(p);
        synchronize_active();
        auto t0 = std::chrono::steady_clock::now();
        int stages = 0, blocks = 0;
        int lead = std::min(prefix, e.steps);
        e.dense(lead);
        while (e.tick < e.steps) {
            int k = std::min(span, e.steps - e.tick);
            if (span == 1) {
                e.dense(e.steps - e.tick);
                lead = e.steps;
                break;
            }
            stages += e.propose(k, false);
            e.accept();
            ++blocks;
        }
        synchronize_active();
        auto ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now()-t0).count();
        std::cerr << "pulse=" << j << " n=" << n << " steps=" << e.steps << " dense=" << lead
                  << " span=" << span << " blocks=" << blocks << " stages=" << stages << " ms=" << ms << '\n';
        auto row = e.observe();
        for (int i = 0; i < 76; ++i) {
            if (!std::isfinite(row[i])) throw std::runtime_error("nonfinite result");
            std::cout << (i ? "\t" : "") << row[i];
        }
        std::cout << '\n';
    }
    std::cin >> std::ws;
    if (!std::cin.eof()) throw std::invalid_argument("trailing input");
    return 0;
} catch (const std::exception &e) {
    std::cerr << "active: " << e.what() << '\n';
    return 1;
}
#endif
#endif
