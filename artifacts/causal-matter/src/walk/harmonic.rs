//! A single interior harmonic expansion, following Zhou et al. (2025).
//! The per-batch coefficients distinguish sample covariance from series
//! truncation. There is no persistent state shared between query threads.

use super::{Dimension, Estimate, Moments, Random, Slit};
use rayon::prelude::*;

const ORDER: usize = 8;
const SIZE: usize = (ORDER + 1) * (ORDER + 1);
const BATCHES: usize = 32;
const MAX_RATIO: f64 = 0.25;

#[derive(Debug, PartialEq, Eq)]
pub enum CacheMiss {
    GeometryChanged,
    OutsidePatch,
}

struct Batch {
    ports: [[f64; SIZE]; 2],
    steps: u64,
}

/// Center, radius and position are normalized to slit width. Reuse for
/// different port amplitudes by superposition of two basis responses.
pub struct HarmonicCache {
    slit: Slit,
    center: [f64; 3],
    radius: f64,
    walks: usize,
    batches: Vec<Batch>,
}

fn basis(dim: Dimension, [x, y, z]: [f64; 3], projection: bool) -> [f64; SIZE] {
    let mut out = [0.0; SIZE];
    if dim == Dimension::D2 {
        // Fourier series on a circle. Position powers include r^m.
        out[0] = 1.0;
        let (mut c, mut s) = (if projection { 2.0 } else { 1.0 }, 0.0);
        for m in 1..=ORDER {
            (c, s) = (x * c - y * s, x * s + y * c);
            out[2 * m - 1] = c;
            out[2 * m] = s;
        }
    } else {
        // Real solid harmonics via associated Legendre recurrence. On
        // projection include the addition-theorem factors, so the sum
        // of products of degree l is (2l+1)*r^l*P_l(cos gamma).
        let r2 = x * x + y * y + z * z;
        let (mut c, mut s) = (1.0, 0.0);
        let mut scale = 1.0;
        for m in 0..=ORDER {
            if m > 0 {
                let f = (2 * m - 1) as f64;
                (c, s) = (f * (x * c - y * s), f * (x * s + y * c));
                scale /= f * (2 * m) as f64;
            }
            let (mut a, mut b) = (0.0, 1.0);
            let mut norm = if m == 0 { scale } else { 2.0 * scale };
            for l in m..=ORDER {
                if l > m {
                    (a, b) = (
                        b,
                        ((2 * l - 1) as f64 * z * b - (l + m - 1) as f64 * r2 * a) / (l - m) as f64,
                    );
                    norm *= (l - m) as f64 / (l + m) as f64;
                }
                let f = if projection {
                    (2 * l + 1) as f64 * norm * b
                } else {
                    b
                };
                out[l * l + 2 * m] = f * c;
                if m > 0 {
                    out[l * l + 2 * m - 1] = f * s;
                }
            }
        }
    }
    out
}

fn terms(dim: Dimension) -> usize {
    if dim == Dimension::D2 {
        2 * ORDER + 1
    } else {
        SIZE
    }
}

impl HarmonicCache {
    /// Build from independent equal-size batches. The position of each
    /// launch on the sphere and its subsequent walk share one private RNG.
    pub fn build(slit: Slit, center_mm: [f64; 3], walks: usize, seed: u64) -> Self {
        assert!(
            walks >= BATCHES && walks.is_multiple_of(BATCHES),
            "walk count must be a positive multiple of 32"
        );
        let center = slit.normalized(center_mm);
        let radius = center[0]
            .min(slit.length_mm / slit.width_mm - center[0])
            .min(0.5 - center[1].abs());
        assert!(radius > 0.0, "cache center must be inside the fluid");
        let n = walks / BATCHES;
        let batches = (0..BATCHES)
            .into_par_iter()
            .map(|b| {
                let mut batch = Batch {
                    ports: [[0.0; SIZE]; 2],
                    steps: 0,
                };
                for i in b * n..(b + 1) * n {
                    let mut rng = Random::path(seed, i);
                    let dir = rng.direction(slit.dim);
                    let p = std::array::from_fn(|j| center[j] + radius * dir[j]);
                    let exit = slit.trace(p, &mut rng);
                    batch.steps += exit.steps;
                    if exit.weight == 0.0 {
                        continue;
                    }
                    let port = &mut batch.ports[exit.right as usize];
                    let coefficients = basis(slit.dim, dir, true);
                    for j in 0..terms(slit.dim) {
                        port[j] += exit.weight * coefficients[j] / n as f64;
                    }
                }
                batch
            })
            .collect();
        Self {
            slit,
            center,
            radius,
            walks,
            batches,
        }
    }

    /// Reject stale parameters and avoid extrapolation. Cached estimates
    /// for neighboring points are correlated. Each query is pure.
    pub fn evaluate(
        &self,
        slit: &Slit,
        p_mm: [f64; 3],
        left: f64,
        right: f64,
    ) -> Result<Estimate, CacheMiss> {
        if *slit != self.slit {
            return Err(CacheMiss::GeometryChanged);
        }
        assert!(left.is_finite() && right.is_finite());
        let mut p: [f64; 3] =
            std::array::from_fn(|j| (p_mm[j] / slit.width_mm - self.center[j]) / self.radius);
        if slit.dim == Dimension::D2 {
            p[2] = 0.0;
        }
        let r = p.iter().map(|u| u * u).sum::<f64>().sqrt();
        if !r.is_finite() || r > MAX_RATIO {
            return Err(CacheMiss::OutsidePatch);
        }
        let values = basis(slit.dim, p, false);
        let mut m = Moments::default();
        for b in &self.batches {
            let mut val = 0.0;
            for (j, &value) in values[..terms(slit.dim)].iter().enumerate() {
                val += (left * b.ports[0][j] + right * b.ports[1][j]) * value;
            }
            m.add(val, b.steps);
        }
        let amplitude = left.abs().max(right.abs());
        let denom = 1.0 - r;
        let n = ORDER + 1;
        // Uniform tail via |P_l| <= 1 or |cos(l theta)| <= 1.
        let tail = amplitude * r.powi(n as i32) / denom
            * match slit.dim {
                Dimension::D2 => 2.0,
                Dimension::D3 => (2 * n + 1) as f64 + 2.0 * r / denom,
            };
        let max_kernel = (1.0 + r) / denom.powi(if slit.dim == Dimension::D2 { 1 } else { 2 });
        Ok(m.estimate(self.walks, 2.0 * amplitude * max_kernel, tail))
    }
}

#[cfg(test)]
#[test]
fn solid_harmonics_reproduce_poisson_kernel_within_tail() {
    for dim in [Dimension::D2, Dimension::D3] {
        for i in 0..128 {
            let mut rng = Random::path(2, i);
            let a = rng.direction(dim);
            let b = rng.direction(dim);
            let r = 0.25;
            let q = b.map(|v| r * v);
            let r2: f64 = a.iter().zip(q).map(|(x, y)| (x - y).powi(2)).sum();
            let d = if dim == Dimension::D2 { 2. } else { 3. };
            let exact = (1. - r * r) / r2.powf(d / 2.);
            let approx: f64 = basis(dim, a, true)
                .iter()
                .zip(basis(dim, q, false))
                .map(|(x, y)| x * y)
                .sum();
            let tail = if dim == Dimension::D2 {
                2.
            } else {
                19. + 2. * r / (1. - r)
            } * r.powi(9)
                / (1. - r);
            assert!((approx - exact).abs() <= tail);
        }
    }
}
