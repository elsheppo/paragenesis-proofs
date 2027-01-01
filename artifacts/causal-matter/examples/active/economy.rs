//! Different damping and degree for the stabilized proposal, same Euler operator.
#[allow(dead_code)]
#[path = "stage.rs"]
mod reference;
use causal_matter::mineral::Pulse;
pub use reference::{filled, install, observe, steps, Domain, Row, V};
#[derive(Clone, Copy)]
pub struct Mix {
    mu: f64,
    nu: f64,
    tau: f64,
    cor: f64,
}
pub fn recurrence(k: usize) -> Vec<Mix> {
    if k == 1 {
        return vec![];
    }
    // 1 + 1.8144 (k - 1), computed with an exact integer numerator.
    let s = (((1134 * (k - 1) + 625) as f64 / 625.).sqrt().ceil() as usize).max(2);
    let w = 1. + 0.06 / (s * s) as f64;
    let mut cheb = vec![[1., 0., 0.], [w, 1., 0.]];
    for j in 2..=s {
        let [a, b, c] = cheb[j - 1];
        let [x, y, z] = cheb[j - 2];
        cheb.push([
            2. * w * a - x,
            2. * (a + w * b) - y,
            2. * (2. * b + w * c) - z,
        ]);
    }
    let d = (k - 1) as f64 * cheb[s][1] / cheb[s][2];
    let mut b = vec![1., d.recip()];
    let mut coeff = vec![];
    for j in 2..=s {
        b.push((1. + d * cheb[j][2] / cheb[j][1]) / (d * cheb[j][1]));
        let tau = 2. * d * b[j] / b[j - 1];
        coeff.push(Mix {
            mu: 2. * w * b[j] / b[j - 1],
            nu: -b[j] / b[j - 2],
            tau,
            cor: tau * (b[j - 1] * cheb[j - 1][0] - 1.),
        });
    }
    coeff
}
pub struct Scratch {
    pub prev: Vec<V>,
    pub older: Vec<V>,
    pub initial: Vec<V>,
    pub delta: Vec<V>,
}
impl Scratch {
    pub fn new(n: usize) -> Self {
        Self {
            prev: filled(n),
            older: filled(n),
            initial: filled(n),
            delta: filled(n),
        }
    }
    // prev is the answer. caller swaps with start after all inspections
    pub fn advance(&mut self, grid: &mut Domain, p: &Pulse, dt: f64, start: &[V], mix: &[Mix]) {
        grid.eval(start, p, dt, &mut self.initial);
        for (i, x) in start.iter().enumerate() {
            self.older[i] = *x;
            for (s, &v) in x.iter().enumerate() {
                self.prev[i][s] = v + self.initial[i][s];
            }
        }
        for &Mix { mu, nu, tau, cor } in mix {
            grid.eval(&self.prev, p, dt, &mut self.delta);
            for (i, x) in start.iter().enumerate() {
                for (s, &q) in x.iter().enumerate() {
                    self.older[i][s] = q
                        + mu * (self.prev[i][s] - q)
                        + nu * (self.older[i][s] - q)
                        + tau * self.delta[i][s]
                        + cor * self.initial[i][s];
                }
            }
            std::mem::swap(&mut self.prev, &mut self.older);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn damped_interval_and_scalar_failure_outside() {
        let mut far = 0.0_f64;
        for k in (2..=1024).chain([1536, 2048, 4096, 8192, 32768, 100000, 655616]) {
            let coeff = recurrence(k);
            let response = |z: f64| {
                let mut past = 1.;
                let mut cur = 1. + z;
                for m in &coeff {
                    let u =
                        1. + m.mu * (cur - 1.) + m.nu * (past - 1.) + m.tau * (cur * z) + m.cor * z;
                    past = cur;
                    cur = u;
                }
                cur
            };
            assert_eq!(response(0.), 1.);
            for j in 1..=2048 {
                let z = -1.2 * j as f64 / 2048.;
                let v = response(z);
                assert!(v.abs() <= 1. + 5e-9, "{k} {z} {v}");
            }
            if k <= 4096 {
                far = far.max(response(-1.3).abs());
            }
        }
        assert!(far > 2.);
    }

    #[test]
    fn moments_of_the_discrete_map() {
        for k in [1usize, 2, 3, 4, 5, 32, 96, 128, 256, 512, 1024] {
            let mut old = [0., 0.];
            let mut x = [1., 0.];
            for m in recurrence(k) {
                let u = [
                    m.mu * x[0] + m.nu * old[0] + m.tau + m.cor,
                    m.mu * x[1] + m.nu * old[1] + m.tau * x[0],
                ];
                old = x;
                x = u;
            }
            assert!(
                (x[0] - k as f64).abs() < 1e-7 && (x[1] - (k * (k - 1) / 2) as f64).abs() < 1e-6
            );
        }
    }
}
