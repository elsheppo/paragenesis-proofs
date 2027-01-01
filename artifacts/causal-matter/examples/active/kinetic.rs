//! Mean squared local error without iterating over the omitted time levels.
use super::{sq, Range};
#[derive(Clone, Copy)]
pub(super) struct Kinetic {
    pub k: f64,
    pub dt: f64,
    pub w: f64,
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    pub m: f64,
    pub end: f64,
    pub ba: f64,
    pub bb: f64,
    pub bm: f64,
    pub raw: f64,
    pub p: f64,
    pub q: f64,
    pub lo: f64,
    pub hi: f64,
    pub high: f64,
    pub def: [f64; 4],
}
impl Kinetic {
    pub(super) fn mean(self) -> f64 {
        let Self {
            k,
            dt,
            w,
            a,
            b,
            c,
            d,
            m,
            end,
            ba,
            bb,
            bm,
            raw,
            p,
            q,
            lo,
            hi,
            high,
            def,
        } = self;
        let chord = Range::hull(ba * b + bb * a, ba * d + bb * c);
        let bend = chord
            .shift(-(c - a) * (d - b))
            .add(Range::hull(0., 0.25 * ba * bb));
        let slope = if p.min(q) > high {
            Range(lo, hi)
        } else if p.max(q) < -high {
            Range(1. - hi, 1. - lo)
        } else {
            Range(lo.min(1. - hi), hi.max(1. - lo))
        };
        let abs = Range(
            if p * q <= 0. {
                0.
            } else {
                p.abs().min(q.abs())
            },
            p.abs().max(q.abs()),
        );
        let r = bend
            .mul(slope)
            .add(abs.times(-4. * bm))
            .shift(4. * (end - m) * (q.abs() - p.abs()));
        let mu = 0.5 * (r.0 + r.1);
        let radius = 0.5 * (r.1 - r.0);
        let delta = (bm - raw) / k;
        let seg = |first: f64, len: f64, k0: f64, k1: f64| {
            if len <= 0. {
                return 0.;
            }
            let mid = (first + (len - 1.) / 2.) / k;
            let m2 = (sq(len) - 1.) / (12. * sq(k));
            let m4 = (sq(len) - 1.) * (sq(len) - 4.) / (180. * sq(sq(k)));
            let norm = |x: f64, y: f64, z: f64| sq(x + m2 * z) + m2 * sq(y) + m4 * sq(z);
            let t = mid * (1. - mid);
            let u = 1. - 2. * mid;
            let v = 1. - 8. * (m + (end - m) * mid);
            let dv = -8. * (end - m);
            let z = k0 + k1 * mid;
            let e0 = 32. * dt * (mu * t - v * z);
            let e1 = 32. * dt * (mu * u - v * k1 - dv * z);
            let e2 = 32. * dt * (-mu - dv * k1);
            let center = norm(def[0] + e0, e1, e2)
                + norm(def[1] + e0, e1, e2)
                + w * norm(def[3] + delta * (u - 1. / k) - e0, -2. * delta - e1, -e2);
            len / k * sq(center.sqrt() + 32. * dt * radius * ((2. + w) * norm(t, u, -1.)).sqrt())
        };
        if p * q < 0. {
            let split = (k * p.abs() / (p.abs() + q.abs())).ceil().clamp(0., k);
            seg(0., split, 0., q.abs()) + seg(split, k - split, p.abs(), -p.abs())
        } else {
            seg(0., k, 0., 0.)
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn signed_moments_cover_actual_fine_defects() {
        let mut seed = 55224188u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(314159);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        let mut n_crossings = 0;
        for i in 0..10_000 {
            let k = [1, 2, 3, 9, 32, 55, 128, 290][i % 8] as f64;
            let (a, b, c, d) = (0.37 * next(), 0.4 * next(), 0.37 * next(), 0.4 * next());
            let (m, end) = (0.25 * next(), 0.25 * next());
            let (ba, bb, raw) = (next() - 0.5, next() - 0.5, next() - 0.5);
            let bm = raw.clamp(-m - end, 0.5 - m - end);
            let p = a * b - 0.0225;
            let q = c * d - 0.0225;
            n_crossings += usize::from(p * q < 0.);
            let high = 0.25
                * (a.max(c) * bb.abs()
                    + b.max(d) * ba.abs()
                    + 0.25 * (ba * bb).abs()
                    + ((c - a) * (d - b)).abs());
            let lo = (1. - 4. * m.max(end) - bm.max(0.)).max(0.);
            let hi = (1. - 4. * m.min(end) - bm.min(0.)).min(1.);
            let dt = 0.0001;
            let w = 2. + 200. * next();
            let def = std::array::from_fn(|_| 0.0001 * (next() - 0.5));
            let v = Kinetic {
                k,
                dt,
                w,
                a,
                b,
                c,
                d,
                m,
                end,
                ba,
                bb,
                bm,
                raw,
                p,
                q,
                lo,
                hi,
                high,
                def,
            }
            .mean();
            let mut actual = 0.;
            for j in 0..k as usize {
                let u = j as f64 / k;
                let t = u * (1. - u);
                let rate = |p: f64, m: f64| 32. * dt * (p.max(0.) - 4. * m * p.abs());
                let chord = |x: f64, y: f64| (1. - u) * x + u * y;
                let e = rate(
                    (chord(a, c) + t * ba) * (chord(b, d) + t * bb) - 0.0225,
                    chord(m, end) + t * bm,
                ) - chord(rate(p, m), rate(q, end));
                let dm = def[3] + (bm - raw) * (1. - 2. * u - 1. / k) / k;
                actual += (sq(def[0] + e) + sq(def[1] + e) + w * sq(dm - e)) / k;
            }
            assert!(actual <= v * (1. + 1e-11) + 1e-24, "{actual} > {v}");
        }
        assert!(n_crossings > 3500);
    }
}
