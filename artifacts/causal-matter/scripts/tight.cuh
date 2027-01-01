#pragma once
// Include after active.cu. The caller has already evaluated f0 at x and f1 at y.
// Signed spatial interpolation and coupled reaction bounds for the clean
// finite-bath problem. The physical caps assume reachable true liquids.
// The per-cell Schur search starts from zero. Only its final upper bounds are
// reduced across cells, avoiding the serial search's dependence on scan order.
#include <cfloat>
#include <limits>

struct Tube {
    double e = 0, t = 0, gain = 0, space = 0, reaction = 0, defect = 0, peak = 0;
};

namespace tube_detail {
constexpr int threads = 256;
constexpr double weight_floor = 2.0;
BOTH double hi(double a, double b) { return a > b ? a : b; }
BOTH double lo(double a, double b) { return a < b ? a : b; }
BOTH double sq(double x) { return x * x; }
DEVICE bool finite_value(double x) { return -DBL_MAX <= x && x <= DBL_MAX; }
DEVICE double diff(double g, double u) { return g * (0.01 + 0.99 * u * u * u); }
DEVICE double hm(double u, double v) { return 2.0 * u * v / (u + v); }

// Interpolate on a stage block with parameter t and r=t(1-t). A hat
// denotes the difference from the endpoint chord, divided by r. Interval
// operations follow the FP64 arithmetic convention of the original tube.
struct Interval {
    double a, b;
    DEVICE Interval plus(Interval y) const { return {a + y.a, b + y.b}; }
    DEVICE Interval scale(double k) const {
        return k >= 0. ? Interval{a*k, b*k} : Interval{b*k, a*k};
    }
    DEVICE Interval times(Interval y) const {
        const double l = a*y.a, m = a*y.b, n = b*y.a, h = b*y.b;
        return {lo(lo(l,m),lo(n,h)), hi(hi(l,m),hi(n,h))};
    }
};
DEVICE Interval hull(double a, double b) { return {lo(a,b), hi(a,b)}; }
#include "kinetic.cuh"
DEVICE Interval mobility_hat(double g, double u0, double u1, double bend, double l, double h) {
    // U = chord(U) - 4 r bend. The secant polynomial is increasing
    // in both nonnegative arguments U and chord(U).
    const Interval bar = hull(u0,u1);
    const Interval secant{l*l + l*bar.a + sq(bar.a), h*h + h*bar.b + sq(bar.b)};
    const Interval cubic{u0 + u1 + bar.a, u0 + u1 + bar.b};
    return cubic.scale(sq(u1-u0)).plus(secant.scale(4.0*bend)).scale(-0.99*g);
}

// Structure of arrays for contiguous reads across an x row.
enum Plane { D0, D1, ALo, AHi, DLo, DHi, Curve, Slope, Lo, Hi,
             BendA, BendB, BendT, BendM, Beta, Dye, HatLo, HatHi, Planes };
struct Fields {
    int n, cells, count;
    unsigned enabled;
    double dt, k, radius;
    State x, f0, y, f1;
    const double *g;
    double *weights, *planes;
    DEVICE double &at(Plane field, int i) const { return planes[field * count + i]; }
    DEVICE double reach(int i) const {
        return radius / std::sqrt(hi(weights[i], weight_floor));
    }
};

struct Build {
    Fields q;
    DEVICE void operator()(int i) const {
        const double k2 = 0.5 * q.k;
        q.at(BendA, i) = k2 * (q.f0.a[i] - q.f1.a[i]);
        q.at(BendB, i) = k2 * (q.f0.b[i] - q.f1.b[i]);
        q.at(BendT, i) = k2 * (q.f0.t[i] - q.f1.t[i]);
        if (i >= q.cells) {
            const double wall = 4.0 / q.n;
            q.at(D0, i) = q.at(D1, i) = q.at(ALo, i) = q.at(AHi, i) = wall;
            q.at(DLo, i) = q.at(DHi, i) = wall;
            q.at(Curve, i) = 0.0;
            q.at(HatLo, i) = q.at(HatHi, i) = 0.0;
            return;
        }
        const double g = q.g[i], m0 = q.x.m[i], m1 = q.y.m[i], mean = m0 + m1;
        const double b = lo(hi(k2 * (q.f0.m[i] - q.f1.m[i]), -mean), 0.5 - mean);
        const double u0 = 1.0 - 4.0 * m0, u1 = 1.0 - 4.0 * m1;
        const double l = hi(lo(u0, u1) - hi(b, 0.0), 0.0);
        const double h = lo(hi(u0, u1) - lo(b, 0.0), 1.0);
        const double reach = q.reach(i);
        const double x0 = hi(l - 4.0 * reach, 0.0), x1 = lo(h + 4.0 * reach, 1.0);
        const double alo = diff(g, l);
        q.at(D0, i) = diff(g, u0);
        q.at(D1, i) = diff(g, u1);
        q.at(ALo, i) = alo;
        q.at(AHi, i) = diff(g, h);
        q.at(DLo, i) = diff(g, x0);
        q.at(DHi, i) = diff(g, x1);
        q.at(Lo, i) = l;
        q.at(Hi, i) = h;
        q.at(BendM, i) = b;
        q.at(Curve, i) = g * (11.88 * h * h * std::fabs(b) + 47.52 * hi(u0, u1) * sq(m1 - m0));
        const Interval hat = mobility_hat(g, u0, u1, b, l, h);
        q.at(HatLo, i) = hat.a;
        q.at(HatHi, i) = hat.b;
        double fac = 0.0;
        const double middle = .5*(x0+x1);
        for (int j=0; j<2; ++j) {
            const double a=j?middle:x0, z=j?x1:middle;
            const double p=a*a+a*h+h*h, v=a*z+(a+z)*h*.5+h*h, r=z*z+z*h+h*h;
            fac=hi(fac,p*p/diff(g,a));
            fac=hi(fac,p*v/(g*(.01+.99*a*a*(a+3.*z)/4.)));
            fac=hi(fac,((p*r+2.*v*v)/3.)/(g*(.01+.99*a*z*(a+z)*.5)));
            fac=hi(fac,v*r/(g*(.01+.99*z*z*(3.*a+z)/4.)));
            fac=hi(fac,r*r/diff(g,z));
        }
        q.at(Slope, i) = sq(3.96 * g / alo) * fac;
    }
};

struct Space {
    double feed, dye, worst;
    BOTH void add(Space b) {
        feed += b.feed;
        dye += b.dye;
        worst = hi(worst, b.worst);
    }
};
struct Loss {
    double gain, dye, defect, td, reaction, joint;
    BOTH void add(Loss b) {
        gain = hi(gain, b.gain);
        dye = hi(dye, b.dye);
        defect += b.defect;
        td += b.td;
        reaction += b.reaction; joint += b.joint;
    }
};
struct Summary {
    double sf, st, lim;
    Loss loss;
};

struct End {
    double d0, d1, alo, ahi, dlo, dhi, curve;
    Interval hat;
    Water x, y, bend;
};

// Exact harmonic-mean secant around the pair of affine chords. Ratios
// of positive affine functions have their extrema at the endpoints.
DEVICE Interval harmonic_hat(const End &u, const End &v, double cross) {
    const double p = u.d0 + v.d0, t = u.d1 + v.d1;
    const double a = u.ahi + v.alo, b = u.alo + v.ahi;
    const Interval ru{v.alo / a, v.ahi / b}, rv{u.alo / b, u.ahi / a};
    const Interval su = hull(v.d0 / p, v.d1 / t), sv = hull(u.d0 / p, u.d1 / t);
    const Interval xu{ru.a * su.a, ru.b * su.b}, xv{rv.a * sv.a, rv.b * sv.b};
    return xu.times(u.hat).plus(xv.times(v.hat)).scale(2.0)
        .plus({cross / hi(p,t), cross / lo(p,t)});
}
DEVICE double flux_hat(Interval H, Interval hat, double bend, double a0, double a1, double delta) {
    const Interval sum = H.scale(bend).plus(hat.times(hull(a0,a1)));
    const double shift = delta * (a1-a0);
    return hi(std::fabs(sum.a - shift), std::fabs(sum.b - shift));
}
struct Row {
    Fields q;
    DEVICE End read(int i) const {
        return {q.at(D0,i), q.at(D1,i), q.at(ALo,i), q.at(AHi,i),
                q.at(DLo,i), q.at(DHi,i), q.at(Curve,i),
                {q.at(HatLo,i), q.at(HatHi,i)},
                {q.x.a[i], q.x.b[i], q.x.t[i]}, {q.y.a[i], q.y.b[i], q.y.t[i]},
                {q.at(BendA,i), q.at(BendB,i), q.at(BendT,i)}};
    }
    struct Sum { double feed, dye, sf, st; };
    // Both incident cells pay the force. Count the interpolation error only
    // from the lower-index cell, including the cell end of a bath edge.
    template<bool charge, bool bath>
    DEVICE void edge(Sum &sum, const End &u, int j) const {
        const End v = read(j);
        const double top = hm(u.ahi, v.ahi);
        const double n2 = q.n * q.n;
        const double price = 1.0 / (2.0 - 12.0 * (q.dt * n2)
            * (u.dhi / (1.0 + u.dhi) + (bath ? 4.0/n2 : v.dhi / (1.0 + v.dhi))));
        const double share = bath ? v.d0 / (u.dlo + v.d0) : 1.0;
        double bottom = 0.0, ah = 0.0, delta = 0.0;
        Interval H{}, hat{};
        if constexpr (charge) {
            const double p = u.d0 + v.d0, t = u.d1 + v.d1;
            bottom = hm(u.dlo, v.dlo);
            delta = hm(u.d1, v.d1) - hm(u.d0, v.d0);
            const double aa = 2.0 * sq(u.d0*v.d1 - v.d0*u.d1) / (p * t * lo(p,t));
            ah = 2.0 * (sq(v.ahi / (u.alo + v.ahi)) * u.curve
                      + sq(u.ahi / (v.alo + u.ahi)) * v.curve) + aa;
            H = {hm(u.alo, v.alo), top};
            hat = harmonic_hat(u, v, 2.0 * sq(u.d0*v.d1 - v.d0*u.d1) / (p*t));
        }
        double force = 0.0;
        for (int s = 0; s < 3; ++s) {
            const double a0 = s == 0 ? u.x.a-v.x.a : s == 1 ? u.x.b-v.x.b : u.x.t-v.x.t;
            const double a1 = s == 0 ? u.y.a-v.y.a : s == 1 ? u.y.b-v.y.b : u.y.t-v.y.t;
            const double peak = hi(std::fabs(a0), std::fabs(a1));
            const double bend = s == 0 ? u.bend.a-v.bend.a
                               : s == 1 ? u.bend.b-v.bend.b : u.bend.t-v.bend.t;
            const double curve = std::fabs(bend);
            if constexpr (charge) {
                const double old = top * curve + ah * peak + std::fabs(delta) * std::fabs(a1 - a0);
                const double bound = lo(flux_hat(H, hat, bend, a0, a1, delta), old);
                const double err = price * sq(bound) / bottom;
                if (s == 2) sum.st += err; else sum.sf += err;
            }
            const double f = sq(top * (peak + 0.25 * curve));
            if (s == 2) sum.dye += price * share * f; else force += f;
        }
        sum.feed += price * share * force;
    }
    DEVICE void wall(Sum &sum, const End &u, int face, int a, int b) const {
        const int half = q.n / 2, patch = 4 * face + a/half + 2 * (b/half);
        if (q.enabled & (1u << patch)) edge<true,true>(sum, u, q.cells + patch);
    }
    DEVICE Space operator()(int i) const {
        const int n = q.n, n2 = n*n, x = i%n, y = i/n%n, z = i/n2;
        const End u = read(i);
        Sum s{};
        if (z > 0) edge<false,false>(s,u,i-n2);
        if (y > 0) edge<false,false>(s,u,i-n);
        if (x > 0) edge<false,false>(s,u,i-1);
        if (x+1 < n) edge<true,false>(s,u,i+1);
        if (y+1 < n) edge<true,false>(s,u,i+n);
        if (z+1 < n) edge<true,false>(s,u,i+n2);
        if (x == 0) wall(s,u,0,y,z);
        if (x+1 == n) wall(s,u,1,y,z);
        if (y == 0) wall(s,u,2,x,z);
        if (y+1 == n) wall(s,u,3,x,z);
        if (z == 0) wall(s,u,4,x,y);
        if (z+1 == n) wall(s,u,5,x,y);
        const double scale = 0.5 * n2 * q.at(Slope,i);
        const double beta = scale * s.feed;
        q.at(Beta,i) = beta;
        q.at(Dye,i) = scale * s.dye;
        return {s.sf, s.st, beta / hi(q.weights[i], weight_floor)};
    }
};

struct Limit {
    Summary *out;
    double n2, cells, dt, trial;
    DEVICE void operator()(Space s) const {
        const double denom = cells; // Each charge already paid its local price.
        const double sf = s.feed * 0.0625 * n2 / denom;
        out->sf = sf;
        out->st = s.dye * 0.0625 * n2 / denom;
        out->lim = std::sqrt(cells * (sq(trial) + dt * sq(std::sqrt(s.worst)*trial + std::sqrt(sf))));
    }
};

// The comparison vector is the midpoint between a virtual pair z and
// the true transported liquids. The latter lie in [0,1.023] with absolute
// difference at most one. Only z may leave the physical interval.
struct Midpoint {
    double distance, norm, sum_lo, sum_hi, difference;
};
DEVICE Midpoint midpoint(double lim, double lipid, double lo_sum, double hi_sum, double skew) {
    const double radius = lipid + std::sqrt(2.0) * 1.023;
    const double l = lo(lim, radius);
    return {l, lo(lipid + 0.5*l, 0.5*radius),
            hi(lo_sum - 0.71*l, 0.5*lo_sum),
            lo(hi_sum + 0.71*l, 0.5*hi_sum + 1.023),
            lo(skew + 0.71*l, 0.5*(skew + 1.0))};
}

// For fixed midpoint sum, difference and mineral coefficient, the
// Jacobian is affine in the *shared* rate slope q. The squared norm is
// separately convex in each of these parameters. Test their endpoints,
// using symmetry under exchange of the two liquids for the sign of B.
struct Schur {
    double dt, w, beta, floor, ceiling, minratio, ratio, pair0, pair1, difference;
    DEVICE bool ok(double s) const {
        const double z = 1.0 + dt * s;
        for (int ci = 0; ci < 2; ++ci) {
            const double c = ci == 0 ? floor : ceiling;
            const double gap = w*s - 1.25*z*beta + 2.0*w*c - dt*(2.0+w)*c*c;
            if (!(gap > 0.0)) return false;
            const double r = w - dt*(2.0+w)*c;
            const double h = 0.5 * (dt*(2.0+w) + r*r/gap);
            const double j = c*r/gap - 1.0;
            for (int qi = 0; qi < 2; ++qi) {
                const double scale = 32.0 * (qi == 0 ? minratio : ratio);
                const double skew = scale * difference;
                const double v = s - h*skew*skew;
                if (!(v >= 0.0)) return false;
                for (int ai = 0; ai < 2; ++ai) {
                    const double a = scale * (ai == 0 ? pair0 : pair1);
                    const double u = s - h*a*a - 2.0*j*a - 2.0*c*c/gap;
                    const double t = skew * (h*a+j);
                    if (!(u >= 0.0 && u*v >= t*t)) return false;
                }
            }
        }
        return true;
    }
    DEVICE double upper_bound(double amp) const {
        if (amp <= 0.0 || ok(0.0)) return 0.0;
        double lower = 0.0, upper = amp;
        for (int k = 0; k < 8; ++k) {
            const double s = 0.5 * (upper + lower);
            if (ok(s)) upper = s; else lower = s;
        }
        return upper;
    }
};

DEVICE double residual(double x, double y, double f0, double f1, double k) {
    return (y-x)/k - 0.5*(f0+f1) + (f1-f0)/(2.0*k);
}

struct Chemistry {
    Fields q;
    const Summary *limit;
    DEVICE Loss operator()(int i) const {
        const double dt = q.dt, k = q.k, vol = q.cells;
        const State x = q.x, y = q.y, f = q.f0, h = q.f1;
        if (!(y.a[i]>=-1e-12 && y.b[i]>=-1e-12 && y.t[i]>=-1e-12 &&
              y.a[i]<=1.023 && y.b[i]<=1.023 && y.t[i]<=1.023 &&
              y.m[i]>=0 && y.m[i]<=0.25))
            return {INFINITY,0.,0.,0.,0.,0.};
        const double e2 = sq(residual(x.a[i],y.a[i],f.a[i],h.a[i],k))
                        + sq(residual(x.b[i],y.b[i],f.b[i],h.b[i],k));
        const double ed = sq(residual(x.t[i],y.t[i],f.t[i],h.t[i],k));
        if (i >= q.cells) return {0.0, 0.0, 0.05*e2, 0.05*ed, 0.0, 0.05*e2};

        const double bend = q.at(BendM,i);
        const double dm = std::fabs(residual(x.m[i],y.m[i],f.m[i],h.m[i],k))
                        + std::fabs(bend - 0.5*k*(f.m[i]-h.m[i])) * (1.0 - 1.0/k) / k;
        const double a = x.a[i] + f.a[i] + f.m[i], b = x.b[i] + f.b[i] + f.m[i];
        const double c = y.a[i] + h.a[i] + h.m[i], d = y.b[i] + h.b[i] + h.m[i];
        const double p0 = a*b - 0.0225, p1 = c*d - 0.0225;
        const double bx = 0.25*std::fabs(q.at(BendA,i)), by = 0.25*std::fabs(q.at(BendB,i));
        const double ac = hi(std::fabs(a),std::fabs(c)), bd = hi(std::fabs(b),std::fabs(d));
        const double high = ac*by + bd*bx + bx*by + 0.25*std::fabs((c-a)*(d-b));
        const double kink = p0*p1 < 0.0 ? std::fabs(p0*p1/(p1-p0))
            * hi(std::fabs(1.0-8.0*x.m[i]),std::fabs(1.0-8.0*y.m[i])) : 0.0;
        const double excess = hi(std::fabs(p0),std::fabs(p1)) + high;
        const double l = q.at(Lo,i), u = q.at(Hi,i), free = hi(u,1.0-l);
        const double factor = lo(p0,p1) > high ? u : hi(p0,p1) < -high ? 1.0-l : free;
        const double bnd = 32.0 * (factor*high + std::fabs(bend)*excess
                          + std::fabs((y.m[i]-x.m[i])*(p1-p0)) + kink);
        const double ceiling = 128.0*excess;
        const double floor = p0*p1 <= 0.0 ? 0.0
            : 128.0 * hi(0.0, lo(std::fabs(p0),std::fabs(p1)) - high);
        const double lipid = std::sqrt(sq(ac+bx)+sq(bd+by));
        if (!finite_value(limit->lim)) return {INFINITY,0.,0.,0.,0.,0.};
        const Midpoint mid = midpoint(limit->lim, lipid,
            lo(a+b,c+d)-bx-by, hi(a+b,c+d)+bx+by,
            hi(std::fabs(a-b),std::fabs(c-d))+bx+by);
        // True minus virtual product equals their difference dotted
        // with the midpoint in reverse coordinate order.
        const double change = mid.distance * mid.norm;
        const double prev = q.weights[i], reach = q.reach(i);
        const bool above = lo(p0,p1) > high + change;
        const bool below = hi(p0,p1) < -high - change;
        const double ratio = lo(1.0, (above ? u : below ? 1.0-l : free) + 4.0*reach);
        const double rho = 32.0*ratio*mid.norm;
        const double skew = 32.0*ratio*mid.difference;
        const double beta = q.at(Beta,i);
        const double w = prev != 0.0 ? prev : lo(2000.0, hi(weight_floor,
            1.2 * std::pow(beta / (rho + 0.2), 2.0/3.0) + ceiling / (rho + 0.5)));
        q.weights[i] = w;

        const double add = hi(hi(bx-lo(a,c), by-lo(b,d)), 0.0);
        const double ll = (std::sqrt(2.0)-1.0)*skew + 64.0*add + dt*(2.0+w)*rho*rho;
        const double cross = std::sqrt(2.0)*ceiling + hi(w,dt*(2.0+w)*ceiling-w)*rho;
        const double mm = (1.25*beta + dt*(2.0+w)*ceiling*ceiling) / w - 2.0*floor;
        const double off = cross / std::sqrt(w);
        const double coeff = 0.5 * (ll+mm + std::sqrt(sq(ll-mm) + 4.0*off*off));
        const double amp = coeff / (1.0 - dt*1.25*beta/w);
        if (dt*1.25*beta >= w || !finite_value(amp))
            return {INFINITY, 0.0, 0.0, 0.0, 0.0, 0.0};

        const double minratio = hi(0.0, (above ? l : below ? 1.0-u : lo(l,1.0-u)) - 4.0*reach);
        const Schur schur{dt,w,beta,floor,ceiling,minratio,ratio,mid.sum_lo,mid.sum_hi,mid.difference};
        const double joint=kinetic(k,dt,w,a,b,c,d,x.m[i],y.m[i],
            q.at(BendA,i),q.at(BendB,i),bend,0.5*k*(f.m[i]-h.m[i]),p0,p1,l,u,high,
            residual(x.a[i],y.a[i],f.a[i],h.a[i],k),residual(x.b[i],y.b[i],f.b[i],h.b[i],k),
            residual(x.m[i],y.m[i],f.m[i],h.m[i],k));
        return {schur.upper_bound(amp), q.at(Dye,i)/w, e2/vol + w*sq(dm)/vol,
                ed/vol, (2.0+w)*bnd*bnd/vol,joint/vol};
    }
};
struct Store {
    Summary *out;
    DEVICE void operator()(Loss value) const { out->loss = value; }
};

// Fixed two-level trees. SKIP_HOST traverses identical pairings. The only
// device-to-host transfer for a measure is the nine-double summary.
#ifdef SKIP_HOST
template<class T>
T tree(T *buf) {
    for (int gap = threads/2; gap > 0; gap /= 2)
        for (int lane = 0; lane < gap; ++lane) buf[lane].add(buf[lane+gap]);
    return buf[0];
}
template<class T, class Map, class Finish>
void reduce(int count, T *part, Map map, Finish finish) {
    const int blocks = (count + threads - 1)/threads;
    T buf[threads];
    for (int b = 0; b < blocks; ++b) {
        for (int lane = 0; lane < threads; ++lane) {
            int i = b * threads + lane;
            buf[lane] = i < count ? map(i) : T{};
        }
        part[b] = tree(buf);
    }
    for (int lane = 0; lane < threads; ++lane) {
        buf[lane] = T{};
        for (int j = lane; j < blocks; j += threads) buf[lane].add(part[j]);
    }
    finish(tree(buf));
}
#else
template<class T>
DEVICE void tree(T *buf, T value) {
    const int lane = threadIdx.x;
    buf[lane] = value;
    for (int gap = threads/2; gap > 0; gap /= 2) {
        __syncthreads();
        if (lane < gap) buf[lane].add(buf[lane+gap]);
    }
}
template<class T, class Map>
__global__ void gather(int count, T *part, Map map) {
    __shared__ T buf[threads];
    const int i = blockIdx.x * threads + threadIdx.x;
    tree(buf, i < count ? map(i) : T{});
    if (threadIdx.x == 0) part[blockIdx.x] = buf[0];
}
template<class T, class Finish>
__global__ void fold(int blocks, const T *part, Finish finish) {
    __shared__ T buf[threads];
    T total{};
    for (int j = threadIdx.x; j < blocks; j += threads) total.add(part[j]);
    tree(buf, total);
    if (threadIdx.x == 0) finish(buf[0]);
}
template<class T, class Map, class Finish>
void reduce(int count, T *part, Map map, Finish finish) {
    const int blocks = (count + threads - 1)/threads;
    gather<<<blocks, threads>>>(count, part, map);
    check(cudaGetLastError());
    fold<<<1, threads>>>(blocks, part, finish);
    check(cudaGetLastError());
}
#endif

// Integer power using the same repeated squaring order as powi.
inline double power(double base, int exponent) {
    double product = 1.0;
    for (; exponent; exponent >>= 1, base *= base)
        if (exponent & 1) product *= base;
    return product;
}
} // namespace tube_detail

class TubeWork {
    int n, cells, count;
    Buffer<double> weights, planes;
    Buffer<tube_detail::Space> space_part;
    Buffer<tube_detail::Loss> loss_part;
    Buffer<tube_detail::Summary> summary;
public:
    explicit TubeWork(int side)
        : n(side), cells(n*n*n), count(cells+24),
          weights(cells), planes(tube_detail::Planes*count),
          space_part((cells+tube_detail::threads-1)/tube_detail::threads),
          loss_part((count+tube_detail::threads-1)/tube_detail::threads),
          summary(1) { reset(); }
    void reset() {
#ifdef SKIP_HOST
        std::fill_n(weights.ptr, cells, 0.0);
#else
        check(cudaMemset(weights.ptr, 0, sizeof(double)*cells));
#endif
    }
    Tube measure(Engine &e, int span, Tube in, double trial) {
        namespace td = tube_detail;
        if (e.n != n || span <= 0 || !(trial >= 0.0 && std::isfinite(trial)))
            throw std::runtime_error("invalid tube dimensions, span or radius");
        const double k = span, dt = e.dt, time = dt*k;
        const td::Fields q{n,cells,count,e.enabled,dt,k,trial*std::sqrt(double(cells)),
                           e.x,e.f0,e.y,e.f1,e.g,weights.ptr,planes.ptr};
        apply(count, td::Build{q});
        td::reduce(cells, space_part.ptr, td::Row{q},
                   td::Limit{summary.ptr, double(n*n), double(cells), dt, trial});
        td::reduce(count, loss_part.ptr, td::Chemistry{q,summary.ptr}, td::Store{summary.ptr});
        td::Summary s;
        summary.get(&s,1);
        const td::Loss v = s.loss;
        if (!std::isfinite(v.gain)) {
            in.e = std::numeric_limits<double>::infinity();
            return in;
        }
        const double mult = std::sqrt(1.0 + dt*v.gain);
        const double rate = td::power(mult,span);
        const double em = mult > 1.0 ? (rate-1.0)/(mult-1.0) : k;
        const double reaction = span > 1 ? std::sqrt(v.reaction) : 0.0;
        const double average = (8.0/15.0)*(1.0 - 1.0/td::sq(td::sq(k)));
        const double spatial = 5.*dt*average*s.sf;
        const double es = (rate+td::sq(rate-1.)/14.)*k*spatial;
        const double geom=em*(rate+1.)/(mult+1.);
        const double linear = em*(std::sqrt(v.defect)+dt*reaction);
        const double square = std::sqrt(k*v.joint*geom);
        const double direct = std::sqrt(geom/k*td::sq(in.e)+spatial*std::max(geom*.5-1.,0.))
                      +std::min(linear*std::sqrt((k-1.)*(2.*k-1.)/(6.*k*k)),square*std::sqrt((k-1.)/(2.*k)));
        in.e = std::sqrt(td::sq(rate*in.e)+es) + std::min(linear,square);
        const double rms=std::min(std::sqrt(geom/k)/rate*in.e,direct);
        in.t = std::sqrt(td::sq(in.t) + time*td::sq(std::sqrt(v.dye)*rms + std::sqrt(average*s.st)))
             + k*std::sqrt(v.td);
        in.space += std::sqrt(time*s.sf);
        in.reaction += reaction*time;
        in.defect += std::sqrt(v.defect)*k;
        in.gain += std::log(rate);
        in.peak = td::hi(in.peak, 0.5*v.gain);
        return in;
    }
};
