//! Competing chains. Growth reconfigures the fluid graph between the two steps.
//! The observer never receives the graph, concentrations, or actual survival bits.
mod physics;
mod reader;
mod tilt;
pub use physics::{Bath, Model};
pub use reader::{observe, policy, ranked, Decision, Probe, Reading};

use crate::certificate::Range as I;

/// Half the span of the public variations of the first outlet height.
pub const W: f64 = 1. / 512.;
pub const GAMMA: f64 = 3. / 32.;

fn ratio(x: I, y: I) -> I {
    assert!(y.lo > 0.);
    I {
        lo: (x.lo / y.hi).next_down().max(0.),
        hi: (x.hi / y.lo).next_up(),
    }
}
fn sub(x: I, y: I) -> I {
    I {
        lo: (x.lo - y.hi).next_down(),
        hi: (x.hi - y.lo).next_up(),
    }
}

/// Apply the Dirichlet chain inverse, enclosing each nonnegative entry.
fn solve(v: &[I]) -> Vec<I> {
    let mut d = I::default();
    let mut y = d;
    let mut p = Vec::with_capacity(v.len());
    let mut w = Vec::with_capacity(v.len());
    for x in v {
        d = ratio(I::point(1.), sub(I::point(4.), d));
        y = x.add(y).times(d);
        p.push(d);
        w.push(y);
    }
    for i in (0..w.len() - 1).rev() {
        w[i] = w[i].add(p[i].times(w[i + 1]));
    }
    w
}

/// Nominal survival thresholds b+A(1-Y), allowing unknown end concentrations.
pub struct Kernel {
    pub bias: Vec<I>,
    pub a: Vec<Vec<I>>,
    pub error: Vec<I>,
}

#[derive(Clone, Copy, Debug)]
pub struct Pressure {
    /// Survival probability at the specified signed displacement.
    pub p: I,
    /// Negative derivative of log(p) divided by the number of sites.
    pub slope: I,
    /// Mean first-site threshold tilted by every other factor.
    pub entrance: I,
}
impl Kernel {
    pub fn new(k: usize) -> Self {
        Self::with_loading(k, 1.)
    }
    /// Give A the indicated public loading and B the complement.
    pub fn with_loading(k: usize, hot: f64) -> Self {
        assert!(k > 0 && (0.0..=1.).contains(&hot));
        let mut a = vec![vec![I::default(); k]; k];
        let mut bias = vec![I::point(21. / 64.); k];
        let mut error = vec![I::default(); k];
        for j in 0..k {
            let mut v = vec![I::default(); k];
            v[j] = I::point(1.);
            let b = solve(&v);
            let b2 = solve(&b);
            for i in 0..k {
                let p = b[i].add(b2[i]);
                a[i][j] = p.scale(0.125);
                if hot == 1. {
                    if j == k - 1 {
                        bias[i] = bias[i].add(p.scale(1. / 16.)).add(b[i].scale(1. / 32.));
                    }
                } else {
                    let d = p.scale(1. / 16.).add(b[i].scale(1. / 32.));
                    if j == 0 {
                        bias[i] = bias[i].add(d.times(sub(I::point(1.), I::point(hot))));
                    }
                    if j == k - 1 {
                        bias[i] = bias[i].add(d.scale(hot));
                    }
                }
                for end in [0, k - 1] {
                    if end == j {
                        error[i] = error[i].add(ratio(p.add(b[i]), I::point(32. * k as f64)));
                    }
                }
            }
        }
        Self { bias, a, error }
    }
    pub fn k(&self) -> usize {
        self.bias.len()
    }
    /// Bounds on the score, before subtracting the common supply shift.
    /// If the lower bound beats that shift the path survives. If the upper
    /// bound does not beat it the path cannot survive, including after rerouting.
    pub fn score(&self, x: &[I], y: &[I]) -> I {
        self.score_marked(x, y, 0.)
    }
    pub fn score_marked(&self, x: &[I], y: &[I], offset: f64) -> I {
        assert!(offset.abs() <= W);
        assert_eq!((x.len(), y.len()), (self.k(), self.k()));
        let mut s = I::point(1.);
        for (i, &xi) in x.iter().enumerate() {
            let mut t = self.bias[i];
            if i == 0 && offset != 0. {
                t = sub(t, I::point(-offset));
            }
            for (&a, &v) in self.a[i].iter().zip(y) {
                let mut r = sub(I::point(1.), v);
                r.lo = r.lo.max(0.);
                t = t.add(a.times(r));
            }
            s.lo = s.lo.min(sub(sub(t, xi), self.error[i]).lo);
            s.hi = s.hi.min(sub(t.add(self.error[i]), xi).hi);
        }
        s
    }
    /// Deterministic integral by positive subset expansion. sign ±1 includes
    /// the corresponding physical envelope. Work O(k 3^k), storage O(2^k).
    pub fn pressure(&self, shift: f64, sign: i8) -> Pressure {
        let k = self.k();
        assert!(k <= 14 && shift.abs() <= 0.125 && (-1..=1).contains(&sign));
        let n = 1 << k;
        let mut d = vec![I::default(); n];
        let mut w = d.clone();
        let mut update = d.clone();
        d[0] = I::point(1.);
        for mask in 1usize..n {
            let i = mask.trailing_zeros() as usize;
            let b = match sign {
                -1 => sub(self.bias[i], self.error[i]),
                1 => self.bias[i].add(self.error[i]),
                _ => self.bias[i],
            };
            let b = sub(b, I::point(shift));
            assert!(b.lo > 0. && b.hi + GAMMA < 1.);
            d[mask] = d[mask & (mask - 1)].times(b);
        }
        for j in 0..k {
            w[0] = I::point(1.);
            for mask in 1usize..n {
                let i = mask.trailing_zeros() as usize;
                w[mask] = w[mask & (mask - 1)].times(self.a[i][j]);
            }
            for (mask, v) in w.iter_mut().enumerate() {
                *v = ratio(*v, I::point((mask.count_ones() + 1) as f64));
            }
            for (mask, v) in update.iter_mut().enumerate() {
                *v = d[mask];
                let mut r = mask;
                while r != 0 {
                    *v = v.add(d[mask ^ r].times(w[r]));
                    r = (r - 1) & mask;
                }
            }
            std::mem::swap(&mut d, &mut update);
        }
        let p = d[n - 1];
        let dp = (0..k).fold(I::default(), |sum, i| sum.add(d[(n - 1) ^ (1 << i)]));
        Pressure {
            p,
            slope: ratio(dp, p.scale(k as f64)),
            entrance: ratio(p, d[n - 2]),
        }
    }
}

/// One-sided scaled online price for the common sample.
pub fn live_price(c: f64) -> f64 {
    0.5 * 2f64.powf(-c.floor()) * (1. - 0.5 * (c - c.floor()))
}
/// Closed form at the integer budget offsets. Decimals for illustration.
pub fn limits(c: i32, a: f64, lambda: f64) -> (f64, f64) {
    let r = a * GAMMA * 2f64.powi(-c);
    let h = 0.21262302586768;
    let void = |rate: f64| (-lambda * rate).exp();
    let hazard = ((-0.5 * r).exp() - (-r).exp() + 0.5 * ((-r).exp() - (-2. * r).exp())) / r;
    (
        void((-r * h).exp()) - void((2. * r * h).exp()),
        void(hazard) - void((2. * r).exp()),
    )
}
