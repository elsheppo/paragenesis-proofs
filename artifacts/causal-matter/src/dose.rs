//! Fixed panels in exposure. Integrating a nonnegative Bernstein polynomial
//! avoids cancellation when queries visit the screened end of a long channel.
use std::sync::OnceLock;
const N: usize = 6;
const X: [f64; N] = [
    0.033765242898423975,
    0.16939530676686776,
    0.38069040695840156,
    0.6193095930415985,
    0.8306046932331322,
    0.966234757101576,
];
type Matrix = [[f64; N]; N];

// Matrix of Lagrange basis polynomials at Gauss nodes in Bernstein form.
// Multiply by (x-x_j)/(x_i-x_j) in the Bernstein basis at each step.
fn basis() -> &'static Matrix {
    static MATRIX: OnceLock<Matrix> = OnceLock::new();
    MATRIX.get_or_init(|| {
        std::array::from_fn(|i| {
            let mut c = [0.; N];
            c[0] = 1.;
            for (k, j) in (0..N).filter(|&j| j != i).enumerate() {
                let d = (k + 1) as f64;
                for h in (0..=k + 1).rev() {
                    let u = h as f64 / d;
                    let left = if h == 0 {
                        0.
                    } else {
                        c[h - 1] * (1. - X[j]) * u
                    };
                    c[h] = (left - c[h] * X[j] * (1. - u)) / (X[i] - X[j]);
                }
            }
            c
        })
    })
}
#[derive(Debug, Clone, PartialEq)]
pub struct Dose {
    start: f64,
    step: f64,
    panels: Vec<([f64; N + 1], f64)>,
    pub total: f64,
}
impl Dose {
    pub fn integrate(start: f64, end: f64, n: usize, rate: impl Fn(f64) -> f64) -> Self {
        let step = (end - start) / n as f64;
        let mut panels = Vec::with_capacity(n);
        let mut total = 0.;
        let m = basis();
        for i in 0..n {
            let mut c = [0.; N];
            for (x, row) in X.into_iter().zip(m) {
                let f = rate(start + (i as f64 + x) * step);
                for (b, &a) in c.iter_mut().zip(row) {
                    *b += a * f;
                }
            }
            let mut p = [0.; N + 1];
            for j in 0..N {
                p[j + 1] = p[j] + step * c[j].max(0.) / N as f64;
            }
            panels.push((p, total));
            total += p[N];
        }
        Self {
            start,
            step,
            panels,
            total,
        }
    }
    pub fn at(&self, e: f64) -> f64 {
        let f = ((e - self.start) / self.step).max(0.);
        let Some(&(mut p, base)) = self.panels.get(f as usize) else {
            return self.total;
        };
        let t = f.fract();
        let limit = p[N];
        for n in (1..=N).rev() {
            for i in 0..n {
                p[i] += t * (p[i + 1] - p[i]);
            }
        }
        base + p[0].clamp(0., limit)
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_positive_polynomials() {
        for j in 0..=5 {
            let d = Dose::integrate(0., 1., 3, |x| x.powi(j));
            for i in 0..=128 {
                let x = i as f64 / 128.;
                assert!((d.at(x) - x.powi(j + 1) / (j + 1) as f64).abs() < 1e-13);
            }
        }
    }
}
