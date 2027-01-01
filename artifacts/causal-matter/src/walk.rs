//! Grid-free probes of a reactive slit. x in [0,L], y in [-w/2,w/2], z in
//! [0,H]. The ports prescribe concentration. Both y walls consume solute
//! with reaction length ell = D/k. The z walls reflect by mirror unfolding.
//! See WALK.md for analytic controls and the two numerical boundary errors.

use rayon::prelude::*;
use serde::Serialize;
use std::f64::consts::{E, PI};

mod harmonic;
pub mod profile;
#[cfg(test)]
mod tests;
pub use harmonic::{CacheMiss, HarmonicCache};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
pub enum Dimension {
    D2,
    D3,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Slit {
    length_mm: f64,
    width_mm: f64,
    depth_mm: f64,
    reaction_length_mm: f64,
    dim: Dimension,
    wall_step: f64,
    port_epsilon: f64,
}

/// Sampling uncertainty and series truncation are distinct. The normal CI
/// measures only sampling noise. A sample missing all rare events can have
/// zero sample variance, so also expose a bounded-sample interval.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct Estimate {
    pub mean: f64,
    pub stderr: f64,
    pub walks: usize,
    pub mean_steps: f64,
    pub truncation_bound: f64,
    sample_range: f64,
}

impl Estimate {
    pub fn ci95(&self) -> [f64; 2] {
        let d = self.stderr * 1.959963984540054;
        [self.mean - d, self.mean + d]
    }

    /// Conservative two-sided Hoeffding interval for the numerical walk
    /// expectation, with the harmonic tail added for cached probes. Does
    /// not bound bias from the finite wall step or the Dirichlet shell.
    pub fn bounded95(&self) -> [f64; 2] {
        let d = self.sample_range * (40_f64.ln() / (2.0 * self.walks as f64)).sqrt()
            + self.truncation_bound;
        [self.mean - d, self.mean + d]
    }
}

// SplitMix64. A separately mixed start per trajectory makes evaluation
// independent of the Rayon task schedule and of prior probes.
struct Random(u64);

impl Random {
    fn path(seed: u64, path: usize) -> Self {
        Self(Self::mix(Self::mix(seed).wrapping_add(path as u64)))
    }

    fn mix(mut x: u64) -> u64 {
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        x ^ (x >> 31)
    }

    fn draw(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        ((Self::mix(self.0) >> 12) as f64 + 0.5) / (1_u64 << 52) as f64
    }

    fn direction(&mut self, dim: Dimension) -> [f64; 3] {
        loop {
            let x = 2.0 * self.draw() - 1.0;
            let y = 2.0 * self.draw() - 1.0;
            let s = x * x + y * y;
            if s > 0.0 && s < 1.0 {
                return match dim {
                    Dimension::D2 => [(x * x - y * y) / s, 2.0 * x * y / s, 0.0],
                    Dimension::D3 => {
                        let f = 2.0 * (1.0 - s).sqrt();
                        [x * f, y * f, 1.0 - 2.0 * s]
                    }
                };
            }
        }
    }
}

#[derive(Default)]
struct Moments {
    n: usize,
    mean: f64,
    m2: f64,
    steps: u64,
}

impl Moments {
    fn add(&mut self, value: f64, steps: u64) {
        self.n += 1;
        let diff = value - self.mean;
        self.mean += diff / self.n as f64;
        self.m2 += diff * (value - self.mean);
        self.steps += steps;
    }

    fn merge(mut self, other: Self) -> Self {
        let n = self.n + other.n;
        let diff = other.mean - self.mean;
        self.mean += diff * other.n as f64 / n as f64;
        self.m2 += other.m2 + diff * diff * self.n as f64 * other.n as f64 / n as f64;
        self.steps += other.steps;
        self.n = n;
        self
    }

    fn estimate(&self, walks: usize, sample_range: f64, truncation_bound: f64) -> Estimate {
        assert!(self.n >= 2);
        Estimate {
            mean: self.mean,
            stderr: (self.m2 / self.n as f64 / (self.n - 1) as f64).sqrt(),
            mean_steps: self.steps as f64 / walks as f64,
            walks,
            truncation_bound,
            sample_range,
        }
    }
}

// All lengths inside a path are measured in units of slit width.
struct Exit {
    right: bool,
    weight: f64,
    y: f64,
    z: f64,
    steps: u64,
}

impl Slit {
    pub fn new(length_mm: f64, width_mm: f64, reaction_length_mm: f64, dim: Dimension) -> Self {
        for value in [length_mm, width_mm, reaction_length_mm] {
            assert!(
                value.is_finite() && value > 0.0,
                "expected a positive finite length"
            );
        }
        assert!(length_mm / width_mm > 2e-7, "overlapping port shells");
        Self {
            length_mm,
            width_mm,
            reaction_length_mm,
            dim,
            depth_mm: width_mm,
            wall_step: 1e-3,
            port_epsilon: 1e-7,
        }
    }

    pub fn with_depth_mm(mut self, depth_mm: f64) -> Self {
        assert!(depth_mm.is_finite() && depth_mm > 0.0);
        self.depth_mm = depth_mm;
        self
    }

    /// Both tolerances are specified as fractions of the current width.
    pub fn with_tolerances(mut self, wall_step: f64, port_epsilon: f64) -> Self {
        assert!(wall_step > 0.0 && wall_step <= 0.25);
        assert!(port_epsilon > 0.0 && 2.0 * port_epsilon < self.length_mm / self.width_mm);
        self.wall_step = wall_step;
        self.port_epsilon = port_epsilon;
        self
    }

    /// Move both planar walls symmetrically, preserving the z depth and k/D.
    /// Handle a sealed slit as a disconnected edge outside the PDE.
    pub fn with_width_mm(mut self, width_mm: f64) -> Self {
        assert!(width_mm.is_finite() && width_mm > 0.0);
        assert!(
            self.length_mm / width_mm > 2.0 * self.port_epsilon,
            "overlapping port shells"
        );
        self.width_mm = width_mm;
        self
    }

    fn normalized(&self, p: [f64; 3]) -> [f64; 3] {
        let [x, y, z] = p;
        assert!((0.0..=self.length_mm).contains(&x) && y.abs() <= 0.5 * self.width_mm);
        assert!(z.is_finite());
        p.map(|v| v / self.width_mm)
    }

    /// Largest radius allowed by the closest infinite planar Robin wall.
    /// Miller et al. (2024), Eq. 9–11 and Appendix B, with cos(theta)=d/r.
    /// Maximize r²(1-r/R) or r² log(R/r) on d <= r <= R.
    fn radius(&self, d: f64, ell: f64) -> f64 {
        match self.dim {
            Dimension::D3 if d <= 3.0 * ell => (6.75 * d * ell).sqrt(),
            Dimension::D3 => d / (1.0 - ell / d),
            Dimension::D2 if d <= 2.0 * ell => (2.0 * E * d * ell).sqrt(),
            Dimension::D2 => d * (ell / d).exp(),
        }
    }

    fn reflectance(&self, r: f64, radius: f64, cos_theta: f64, ell: f64) -> f64 {
        let kernel = match self.dim {
            Dimension::D3 => 1.0 - r / radius,
            Dimension::D2 => (radius / r).ln(),
        };
        1.0 - r * kernel / (ell * cos_theta)
    }

    fn trace(&self, [mut x, mut y, mut z]: [f64; 3], rng: &mut Random) -> Exit {
        let ell = self.reaction_length_mm / self.width_mm;
        let length = self.length_mm / self.width_mm;
        let mut weight = 1.0;
        let mut steps = 0;
        loop {
            let to_port = x.min(length - x);
            if to_port <= self.port_epsilon || weight == 0.0 {
                return Exit {
                    right: x > 0.5 * length,
                    weight,
                    y,
                    z,
                    steps,
                };
            }
            steps += 1;
            assert!(
                steps <= 10_000_000,
                "slit walk stalled, refusing a biased return"
            );
            let d = 0.5 - y.abs();
            if d <= 0.0 {
                // R tends to zero on a planar Robin boundary. At the wall,
                // average over +/-h on each tangent and h normally inward.
                // The quadratic term is h² Laplace(u)/2 = 0. Divide by
                // 1+h/ell from the Robin derivative. Local error O(h³).
                let h = self.wall_step.min(0.25 * ell).min(0.25 * to_port);
                x += if rng.draw() < 0.5 { h } else { -h };
                y = (0.5 - h).copysign(y);
                if self.dim == Dimension::D3 {
                    z += if rng.draw() < 0.5 { h } else { -h };
                }
                weight /= 1.0 + h / ell;
            } else {
                // Stay just inside the analytic radius to guard roundoff.
                let radius = to_port.min(self.radius(d, ell) * (1.0 - 64.0 * f64::EPSILON));
                let [dx, dy, dz] = rng.direction(self.dim);
                let gap = if dy >= 0.0 { 0.5 - y } else { 0.5 + y };
                let ray = gap / dy.abs();
                let travel = ray.min(radius);
                x += travel * dx;
                z += travel * dz;
                if ray < radius {
                    let rho = self.reflectance(ray, radius, dy.abs(), ell);
                    assert!(
                        (0.0..=1.0).contains(&rho),
                        "invalid Robin reflectance {rho}"
                    );
                    weight *= rho;
                    y = 0.5_f64.copysign(dy);
                } else {
                    y += radius * dy;
                }
            }
            // Survive low weights with exactly compensating probability.
            if weight < 0.02 {
                weight = if rng.draw() < weight / 0.02 {
                    0.02
                } else {
                    0.0
                };
            }
        }
    }

    fn estimate(
        &self,
        start: impl Fn(&mut Random) -> [f64; 3] + Sync,
        walks: usize,
        seed: u64,
        range: f64,
        value: impl Fn(&Exit) -> f64 + Sync,
    ) -> Estimate {
        assert!(walks >= 2);
        const BLOCK: usize = 512;
        let batches: Vec<_> = (0..walks.div_ceil(BLOCK))
            .into_par_iter()
            .map(|b| {
                let mut m = Moments::default();
                for i in b * BLOCK..((b + 1) * BLOCK).min(walks) {
                    let mut rng = Random::path(seed, i);
                    let e = self.trace(start(&mut rng), &mut rng);
                    m.add(e.weight * value(&e), e.steps);
                }
                m
            })
            .collect();
        batches
            .into_iter()
            .reduce(Moments::merge)
            .unwrap()
            .estimate(walks, range, 0.0)
    }

    /// Point concentration for constant port values. Mirrored extensions
    /// of the z argument are equivalent for this boundary-value problem.
    pub fn probe(
        &self,
        p_mm: [f64; 3],
        left: f64,
        right: f64,
        walks: usize,
        seed: u64,
    ) -> Estimate {
        assert!(left.is_finite() && right.is_finite());
        let range = left.max(right).max(0.0) - left.min(right).min(0.0);
        let point = self.normalized(p_mm);
        self.estimate(
            |_| point,
            walks,
            seed,
            range,
            |e| if e.right { right } else { left },
        )
    }

    /// Uniform concentration average along either planar wall for
    /// constant ports. Integrated loss over both walls per unit depth
    /// and diffusivity equals (2 * length / reaction_length) * mean.
    pub fn mean_wall(&self, left: f64, right: f64, walks: usize, seed: u64) -> Estimate {
        assert!(left.is_finite() && right.is_finite());
        let length = self.length_mm / self.width_mm;
        let range = left.max(right).max(0.0) - left.min(right).min(0.0);
        self.estimate(
            |rng| [length * rng.draw(), 0.5, 0.0],
            walks,
            seed,
            range,
            |e| if e.right { right } else { left },
        )
    }

    // Fundamental transverse Robin eigenvalue in units of 1/width.
    fn mode(&self, z_mode: u32) -> (f64, f64) {
        assert!(self.dim == Dimension::D3 || z_mode == 0);
        let da = self.width_mm / self.reaction_length_mm;
        let (mut lo, mut hi) = (0.0, PI);
        for _ in 0..64 {
            let a = 0.5 * (lo + hi);
            if a * (a / 2.0).tan() < da {
                lo = a;
            } else {
                hi = a;
            }
        }
        (
            0.5 * (lo + hi),
            PI * z_mode as f64 * self.width_mm / self.depth_mm,
        )
    }

    /// Validation BVP with left profile cos(alpha*y/w)*cos(n*pi*z/H)
    /// and right port zero. The z cosine is its own mirror extension.
    pub fn probe_mode(&self, p_mm: [f64; 3], z_mode: u32, walks: usize, seed: u64) -> Estimate {
        let (a, b) = self.mode(z_mode);
        let point = self.normalized(p_mm);
        self.estimate(
            |_| point,
            walks,
            seed,
            if z_mode == 0 { 1.0 } else { 2.0 },
            |e| {
                if e.right {
                    0.0
                } else {
                    (a * e.y).cos() * (b * e.z).cos()
                }
            },
        )
    }

    pub fn exact_mode(&self, p_mm: [f64; 3], z_mode: u32) -> f64 {
        let [x, y, z] = self.normalized(p_mm);
        let (a, b) = self.mode(z_mode);
        let k = a.hypot(b);
        let len = self.length_mm / self.width_mm;
        // sinh(k*(L-x)) / sinh(k*L) without overflow or cancellation.
        let ratio = (-k * x).exp() * (-2.0 * k * (len - x)).exp_m1() / (-2.0 * k * len).exp_m1();
        ratio * (a * y).cos() * (b * z).cos()
    }

    /// Uniform bound for the validation mode on the combined wall restart
    /// and port-shell bias in exact arithmetic. See the derivation in WALK.md.
    /// Does not apply to the constant-port problem with mixed corners.
    pub fn mode_bias_bound(&self, z_mode: u32) -> f64 {
        let (a, b) = self.mode(z_mode);
        let k = a.hypot(b);
        let ell = self.reaction_length_mm / self.width_mm;
        let len = self.length_mm / self.width_mm;
        let h = self.wall_step.min(0.25 * ell);
        let wall = (ell + a.recip()) * (a + b + k).powi(3) * (k * h).cosh() * h * h / 6.0;
        wall + self.port_epsilon * k / (k * len).tanh()
    }
}
