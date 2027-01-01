//! Finite diffusion length versus sample access on the periodic inlet.
//! The inverse transform proposes coefficients. The integer residual
//! checks them independently. See LENGTH.md.
use crate::create::tape::{Coins, Plan, Tape};
use std::io::{self, Read};
const Q: i128 = 1 << 60;

#[derive(Clone, Copy, Debug)]
pub struct Inlet {
    pub dim: u32,
    pub side: usize,
    pub length: usize,
}
impl Inlet {
    fn check(self) {
        assert!([2, 3].contains(&self.dim));
        assert!(self.side.is_power_of_two() && (4..=1 << 20).contains(&self.side));
        assert!(self.length.is_power_of_two() && self.length <= self.side);
        assert!(self.volume() <= 1usize << 44);
    }
    pub fn volume(self) -> usize {
        self.side.pow(self.dim)
    }
    pub fn scale(self) -> usize {
        self.length.pow(self.dim)
    }
    pub fn window(self, side: usize) -> Self {
        self.check();
        let b = Self { side, ..self };
        b.check();
        assert!(side <= self.side);
        b
    }
    /// A centered embedding. The antipode on even windows goes to the
    /// negative side and no two window sites map to the same point.
    pub fn project(self, mut i: usize, to: usize) -> Option<usize> {
        assert!(i < self.volume());
        let mut r = 0;
        let mut stride = 1;
        for _ in 0..self.dim {
            let mut x = (i % self.side) as isize;
            if x >= self.side as isize / 2 {
                x -= self.side as isize;
            }
            if x < -(to as isize / 2) || x >= to as isize / 2 {
                return None;
            }
            r += x.rem_euclid(to as isize) as usize * stride;
            i /= self.side;
            stride *= to;
        }
        Some(r)
    }
    /// Exact centered decision with discretized private dither.
    pub fn vote(self, load: i128, word: u64) -> bool {
        assert!(word < (1 << 48) && (0..=Q).contains(&load));
        let scale = 1i128 << (self.scale().ilog2() / 2);
        (load - Q / 2) * (8 * scale) + ((word as i128) * 2 - (1 << 48)) * (Q >> 48) >= 0
    }
}

fn transform(v: &mut [(f64, f64)]) {
    let n = v.len();
    for i in 0..n {
        let j = i.reverse_bits() >> (usize::BITS - n.ilog2());
        if i < j {
            v.swap(i, j);
        }
    }
    let mut len = 2;
    while len <= n {
        for a in v.chunks_exact_mut(len) {
            for j in 0..len / 2 {
                let (s, c) = (std::f64::consts::TAU * j as f64 / len as f64).sin_cos();
                let (u, t) = a[j + len / 2];
                let (x, y) = (c * u - s * t, c * t + s * u);
                let (p, q) = a[j];
                a[j] = (p + x, q + y);
                a[j + len / 2] = (p - x, q - y);
            }
        }
        len *= 2;
    }
}
pub struct Kernel {
    pub spec: Inlet,
    pub weight: Vec<i128>,
    pub residual: i128,
}
impl Kernel {
    pub fn build(spec: Inlet) -> Self {
        spec.check();
        let n = spec.side;
        let m = spec.volume();
        let z = (spec.length * spec.length) as i128;
        let lambda: Vec<f64> = (0..n)
            .map(|i| 4. * (std::f64::consts::PI * i as f64 / n as f64).sin().powi(2))
            .collect();
        let mut v: Vec<_> = (0..m)
            .map(|mut i| {
                let mut l = 0.;
                for _ in 0..spec.dim {
                    l += lambda[i % n];
                    i /= n;
                }
                (1. / (1. + z as f64 * l), 0.)
            })
            .collect();
        let mut tmp = vec![(0., 0.); n];
        for axis in 0..spec.dim {
            let stride = n.pow(axis);
            for tile in v.chunks_exact_mut(n * stride) {
                for i in 0..stride {
                    for (j, x) in tmp.iter_mut().enumerate() {
                        *x = tile[i + j * stride];
                    }
                    transform(&mut tmp);
                    for (j, &x) in tmp.iter().enumerate() {
                        tile[i + j * stride] = x;
                    }
                }
            }
        }
        let mut weight: Vec<i128> = v
            .into_iter()
            .map(|(x, _)| {
                let u = (x * Q as f64 / m as f64).round();
                assert!(u.is_finite() && u.abs() <= Q as f64);
                (u as i128).max(0)
            })
            .collect();
        weight[0] += Q - weight.iter().sum::<i128>();
        assert!(weight[0] > 0);
        let mut residual = 0;
        for (i, &w) in weight.iter().enumerate() {
            let mut r = w;
            for axis in 0..spec.dim {
                let h = n.pow(axis);
                let a = i / h % n;
                let p = if a == 0 { i + (n - 1) * h } else { i - h };
                let b = if a + 1 == n { i - (n - 1) * h } else { i + h };
                r += z * (2 * w - weight[p] - weight[b]);
            }
            if i == 0 {
                r -= Q;
            }
            residual += r.abs();
        }
        Self {
            spec,
            weight,
            residual,
        }
    }
    pub fn noise_error(&self) -> f64 {
        4. * (self.spec.scale() as f64).sqrt() * self.residual as f64 / Q as f64 + 2f64.powi(-48)
    }
    pub fn effective(&self) -> f64 {
        (Q as f64).powi(2) / self.weight.iter().map(|&v| (v as f64).powi(2)).sum::<f64>()
    }
    pub fn truncation(&self, full: Inlet) -> f64 {
        (2. * self.norm_bound(full)).min(1.)
    }
    pub fn norm_bound(&self, full: Inlet) -> f64 {
        let s = self.spec;
        assert_eq!(full.window(s.side).length, s.length);
        assert_eq!(s.dim, full.dim);
        if s.side == full.side {
            return 0.;
        }
        let t = (1. + 1. / (2. * s.dim as f64 * (s.length as f64).powi(2))).acosh();
        2. * 28f64.sqrt() / (t * (s.side / 2) as f64).cosh()
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Mark {
    pub solid: u8,
    pub trapped: u8,
    pub stock: u8,
}
/// Compact generative assay. The first private stream provides the exact
/// contacted window, then an independent sample for the exterior rate.
pub struct Assay {
    full: Inlet,
    small: Inlet,
    known: Vec<bool>,
    high: bool,
    hits: u64,
    samples: u64,
    tape: Tape,
}
impl Assay {
    pub fn plan(reads: usize) -> Plan {
        assert!((1..=1 << 24).contains(&reads));
        Plan {
            paths: reads,
            birth: 1,
            descent: 1,
        }
    }
    fn construct(
        full: Inlet,
        k: &Kernel,
        samples: u64,
        reads: usize,
        source: impl Read,
        mut contact: impl FnMut() -> bool,
        hard: bool,
    ) -> io::Result<Self> {
        assert!(samples.is_power_of_two() && samples <= 1 << 48);
        assert_eq!(k.spec.dim, full.dim);
        assert_eq!(full.window(k.spec.side).length, k.spec.length);
        let tape = Tape::read(Self::plan(reads), source)?;
        let mut load = 0;
        let known = k
            .weight
            .iter()
            .map(|&w| {
                let x = contact();
                if x {
                    load += w;
                }
                x
            })
            .collect();
        let noise = if hard {
            1 << 47
        } else {
            tape.birth().bits(48).unwrap()
        };
        let high = full.vote(load, noise);
        let hits = if k.spec.side < full.side {
            (0..samples).map(|_| u64::from(contact())).sum()
        } else {
            0
        };
        Ok(Self {
            full,
            small: k.spec,
            known,
            high,
            hits,
            samples,
            tape,
        })
    }
    /// Calibrated dithered inlet. Check the numerical and label budget in LENGTH.md.
    pub fn form(
        full: Inlet,
        k: &Kernel,
        samples: u64,
        reads: usize,
        source: impl Read,
        contact: impl FnMut() -> bool,
    ) -> io::Result<Self> {
        Self::construct(full, k, samples, reads, source, contact, false)
    }
    /// Deterministic comparator with the same exterior protocol. A rounded
    /// coefficient row need not give the exact vote at every possible load.
    pub fn hard(
        full: Inlet,
        k: &Kernel,
        samples: u64,
        reads: usize,
        source: impl Read,
        contact: impl FnMut() -> bool,
    ) -> io::Result<Self> {
        Self::construct(full, k, samples, reads, source, contact, true)
    }
    pub fn high(&self) -> bool {
        self.high
    }
    pub fn read(&self, i: usize) -> Mark {
        let x = match self.full.project(i, self.small.side) {
            Some(j) => self.known[j],
            None => {
                self.tape
                    .at(i as u64 + 1, 0)
                    .bits(self.samples.ilog2())
                    .unwrap()
                    < self.hits
            }
        };
        let solid = u8::from(x) + u8::from(self.high);
        Mark {
            solid,
            trapped: u8::from(!x),
            stock: u8::from(!self.high),
        }
    }
}
