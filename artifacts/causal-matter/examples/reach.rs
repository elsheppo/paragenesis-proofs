//! Is the first-order write-to-probe map injective? Certify the 24-by-24 matrix
//! with a residual bound on each elliptic solve and outward rounded interval LDLᵀ.
#[path = "reach/duration.rs"]
mod duration;
use causal_matter::mineral::{Model, PATCHES as P};
use rayon::prelude::*;
use std::ops::{Add, Div, Mul, Sub};

#[derive(Clone, Copy, Debug, Default)]
struct I(f64, f64);
fn pt(x: f64) -> I {
    assert!(x.is_finite());
    I(x, x)
}
fn around(l: f64, h: f64) -> I {
    assert!(l.is_finite() && h.is_finite() && l <= h);
    I(l.next_down(), h.next_up())
}
impl Add for I {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        around(self.0 + b.0, self.1 + b.1)
    }
}
impl Sub for I {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        around(self.0 - b.1, self.1 - b.0)
    }
}
impl Mul for I {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let x = [self.0 * b.0, self.0 * b.1, self.1 * b.0, self.1 * b.1];
        around(
            x.into_iter().fold(f64::INFINITY, f64::min),
            x.into_iter().fold(f64::NEG_INFINITY, f64::max),
        )
    }
}
impl Div for I {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        assert!(b.0 > 0.);
        self * around(1. / b.1, 1. / b.0)
    }
}
impl I {
    fn mid(self) -> f64 {
        (self.0 + self.1) * 0.5
    }
    fn mag(self) -> f64 {
        self.0.abs().max(self.1.abs())
    }
}
struct Grid {
    n: usize,
    // Right/up/back edges per cell. A zero denotes an absent edge.
    e: Vec<[I; 3]>,
    v: [Vec<(usize, I, I)>; P], // cell, K/F, (K/F) W
}
impl Grid {
    fn new(n: usize, seed: u64) -> Self {
        assert!((4..=128).contains(&n) && n.is_multiple_of(2));
        let m = Model::new(n, seed);
        let delta = pt(1.) / pt((10 * n * n + 256).next_power_of_two() as f64);
        Self::with_step(n, m, delta)
    }
    fn with_step(n: usize, m: Model, delta: I) -> Self {
        let beta = pt(5.) / pt(48.) - delta;
        let h = pt(1.) / pt(n as f64);
        // Define this specimen using exact dyadics given by the sampled binary64 g values.
        let g: Vec<_> = (0..n.pow(3)).map(|i| pt(m.diffusivity(i, 0.))).collect();
        let mut e = vec![[pt(0.); 3]; g.len()];
        let mut v: [Vec<(usize, I, I)>; P] = std::array::from_fn(|_| vec![]);
        for (i, &a) in g.iter().enumerate() {
            let c = [i % n, i / n % n, i / n / n];
            let film = pt(1.) / pt(8.);
            let r = h / (pt(2.) * a);
            let k = pt(1.) / (film + r);
            let w = pt(297.) / pt(25.) * r * k;
            for (axis, inc) in [1, n, n * n].into_iter().enumerate() {
                if c[axis] + 1 < n {
                    let b = g[i + inc];
                    e[i][axis] = beta * pt((n * n) as f64) * pt(2.) * a * b / (a + b);
                }
                if c[axis] == 0 || c[axis] + 1 == n {
                    let [j, l] = [[1, 2], [0, 2], [0, 1]][axis];
                    let p = 8 * axis
                        + 4 * usize::from(c[axis] > 0)
                        + usize::from(c[j] >= n / 2)
                        + 2 * usize::from(c[l] >= n / 2);
                    v[p].push((i, k, w));
                }
            }
        }
        for face in &mut v {
            assert_eq!(face.len(), n * n / 4);
            let sum = face.iter().fold(pt(0.), |a, &(_, k, _)| a + k);
            for (_, weight, ww) in face {
                *weight = *weight / sum;
                *ww = *ww * *weight;
            }
        }
        Self { n, e, v }
    }
    // Arithmetic here is deliberately untrusted. Any vector passing the subsequent
    // outward residual check suffices. No convergence decision is part of the proof.
    fn approx(&self, p: usize) -> Vec<f64> {
        let n = self.n;
        let mut r = vec![0.; n.pow(3)];
        for &(i, w, _) in &self.v[p] {
            r[i] = w.mid();
        }
        self.solve(r)
    }
    fn solve(&self, mut r: Vec<f64>) -> Vec<f64> {
        let n = self.n;
        let mut d = r.clone();
        let mut x = vec![0.; r.len()];
        let mut a = x.clone();
        let dot = |u: &[f64], v: &[f64]| u.iter().zip(v).map(|(x, y)| x * y).sum::<f64>();
        let mut rr = dot(&r, &r);
        for _ in 0..(12 * n + 64) {
            a.copy_from_slice(&d);
            for (i, c) in self.e.iter().enumerate() {
                for (&g, stride) in c.iter().zip([1, n, n * n]) {
                    if g.0 == 0. {
                        continue;
                    }
                    let f = g.mid() * (d[i] - d[i + stride]);
                    a[i] += f;
                    a[i + stride] -= f;
                }
            }
            let alpha = rr / dot(&d, &a);
            for i in 0..x.len() {
                x[i] += alpha * d[i];
                r[i] -= alpha * a[i];
            }
            let next = dot(&r, &r);
            if next < 1e-22 {
                break;
            }
            for i in 0..x.len() {
                d[i] = r[i] + (next / rr) * d[i];
            }
            rr = next;
        }
        x
    }
    fn bound(&self, p: usize, x: &[f64]) -> ([I; P], f64) {
        let mut r = self.multiply(x);
        for &(i, w, _) in &self.v[p] {
            r[i] = r[i] - w;
        }
        let out = self.observe(x, &r);
        (out, r.into_iter().map(I::mag).fold(0_f64, f64::max))
    }
    fn multiply(&self, x: &[f64]) -> Vec<I> {
        let n = self.n;
        let mut r: Vec<_> = x.iter().copied().map(pt).collect();
        for (i, c) in self.e.iter().enumerate() {
            for (&g, stride) in c.iter().zip([1, n, n * n]) {
                if g.0 == 0. {
                    assert_eq!(g.1, 0.);
                    continue;
                }
                let j = i + stride;
                let f = g * (pt(x[i]) - pt(x[j]));
                r[i] = r[i] + f;
                r[j] = r[j] - f;
            }
        }
        r
    }
    fn observe(&self, x: &[f64], r: &[I]) -> [I; P] {
        // (I+βL)^−1 is positive and row stochastic.
        let error = r.iter().copied().map(I::mag).fold(0_f64, f64::max);
        std::array::from_fn(|j| {
            self.v[j].iter().fold(pt(0.), |a, &(i, _, w)| {
                a + w * (pt(x[i]) + I(-error, error))
            })
        })
    }
}
fn positive(mut a: [[I; P]; P], shift: f64) -> bool {
    for k in 0..P {
        let pivot = a[k][k] - pt(shift);
        if pivot.0 <= 0. {
            return false;
        }
        for i in k + 1..P {
            for j in k + 1..P {
                a[i][j] = a[i][j] - a[i][k] * a[k][j] / pivot;
            }
        }
    }
    true
}
fn check(n: usize, seed: u64) -> (f64, f64) {
    let g = Grid::new(n, seed);
    let cols: Vec<_> = (0..P)
        .into_par_iter()
        .map(|j| g.bound(j, &g.approx(j)))
        .collect();
    let error = cols.iter().map(|c| c.1).fold(0f64, f64::max);
    let sym =
        std::array::from_fn(|i| std::array::from_fn(|j| (cols[i].0[j] + cols[j].0[i]) * pt(0.5)));
    (error, shift(sym))
}
fn shift(sym: [[I; P]; P]) -> f64 {
    assert!(positive(sym, 0.));
    let mut low = 0.;
    let mut high = 64.;
    for _ in 0..36 {
        let mid = (low + high) * 0.5;
        if positive(sym, mid) {
            low = mid;
        } else {
            high = mid;
        }
    }
    assert!(low > 0.);
    low
}
fn main() {
    if std::env::args().nth(1).as_deref() == Some("--duration") {
        duration::run();
        return;
    }
    println!("seed\tside\tstep_den\tmax_residual\tcertified_shift\trank\tequal_budget_dimensions");
    for a in std::env::args().skip(1) {
        let n = a.parse::<usize>().unwrap();
        let (r, s) = check(n, 17);
        println!(
            "17\t{n}\t{}\t{r:.4e}\t{s}\t24\t23",
            (10 * n * n + 256).next_power_of_two()
        );
    }
}
#[test]
fn reject_singular_and_bad_solves() {
    let zero = [[pt(0.); P]; P];
    assert!(!positive(zero, 0.));
    let g = Grid::new(4, 17);
    let mut bad = vec![0.; 64];
    bad[10] = 5.;
    let (bound, err) = g.bound(0, &bad);
    assert!(err > 1. && bound.iter().all(|b| b.0 <= 0. && b.1 >= 0.));
    assert!(check(4, 17).1 > 0.);
}
