//! Positive two-port coefficients and an exposure clock for a uniform slit.
use std::f64::consts::PI;

#[derive(Default, Clone, Copy, Debug)]
pub struct Port {
    pub g: f64,
    pub a: f64,
}

/// Per unit depth, D=1. Both ports are equipotential. Reacting walls are at ±w/2.
/// Even transverse modes are sufficient. See THEORY.md for the omitted tail.
pub fn slit(length: f64, w: f64, ell: f64, modes: usize) -> Port {
    assert!(length > 0. && w >= 0. && ell > 0. && modes >= 8);
    if w == 0. {
        return Port::default();
    }
    if ell.is_infinite() {
        return Port {
            g: w / length,
            a: 0.,
        };
    }
    let q = w / (2. * ell);
    // Treat the requested mode count as a floor. Keep the tail in the
    // regime q/(pi*m) <= 1/(6*pi) and beta_m*length >= 12*pi.
    let needed = (6. * q.max(w / length)).ceil();
    assert!(
        needed <= 1_000_000.,
        "spectral aspect or reaction ratio outside numerical range"
    );
    let modes = modes.max(needed as usize);
    let mut p = Port::default();
    for i in 0..modes {
        let base = i as f64 * PI;
        // root of s tan(s)=q. Newton on the reduced phase avoids poles.
        let mut delta = if i == 0 {
            q.sqrt().atan()
        } else {
            (q / base).atan()
        };
        for _ in 0..12 {
            let s = base + delta;
            let change = (delta - (q / s).atan()) / (1. + q / (s * s + q * q));
            delta -= change;
            if change.abs() < 2e-15 * delta {
                break;
            }
        }
        let s = base + delta;
        let weight = 4. * q * q / (s * (s * s + q * q + q));
        let u = 2. * s * length / w;
        let e = (-u).exp();
        p.g += weight * 2. * e / (-(-2. * u).exp_m1());
        p.a += weight * (-(-u).exp_m1()) / (1. + e);
    }
    // Euler-Maclaurin on the n^-3 and n^-5 terms. The omitted g tail
    // decays exponentially for our lengths. This is not a short-pore solver.
    let m = modes as f64;
    let u = 1. / m;
    let tail3 = u * u * (0.5 + u * (0.5 + 0.25 * u));
    let tail5 = u.powi(4) * (0.25 + 0.5 * u);
    p.a += 4. * q * q / PI.powi(3) * (tail3 - (q * q + 4. * q) * tail5 / PI.powi(2));
    p
}

#[derive(Clone, Copy, Debug, Default)]
pub struct State {
    pub w: f64,
    pub p: Port,
}

/// One-dimensional constitutive response in remaining exposure, without a
/// spatial mesh. The square-root coordinate regularizes the seal endpoint.
pub struct Clock {
    values: Vec<State>,
    pub total: f64,
}
impl Clock {
    pub fn new(length: f64, w: f64, ell: f64, n: usize, modes: usize) -> Self {
        assert!(n >= 16);
        let dr = w.sqrt() / n as f64;
        let mut exposure = vec![0.];
        let mut samples = vec![State::default()];
        let mut slope = length * (2. * ell).sqrt();
        let mut total = 0.;
        for j in 1..=n {
            let r = dr * j as f64;
            let mid = r - 0.5 * dr;
            let p = slit(length, r * r, ell, modes);
            let next = 2. * length * r / p.a;
            let middle = 2. * length * mid / slit(length, mid * mid, ell, modes).a;
            total += (slope + 4. * middle + next) * dr / 6.;
            assert!(total.is_finite() && next > 0.);
            exposure.push(total);
            // Internally w stores sqrt(width) until the final query.
            samples.push(State { p, w: r });
            slope = next;
        }
        // Retabulate on uniform exposure for constant work per quadrature point.
        let mut values = Vec::with_capacity(n + 1);
        let mut j = 1;
        for i in 0..=n {
            let e = i as f64 / n as f64 * total;
            while j < n && e > exposure[j] {
                j += 1
            }
            let lo = j.saturating_sub(2).min(n - 3);
            let mut c = State::default();
            for k in lo..lo + 4 {
                let mut weight = 1.;
                for h in lo..lo + 4 {
                    if h != k {
                        weight *= (e - exposure[h]) / (exposure[k] - exposure[h]);
                    }
                }
                let v = samples[k];
                c.w += weight * v.w;
                c.p.g += weight * v.p.g;
                c.p.a += weight * v.p.a;
            }
            values.push(c);
        }
        values[n].w = w.sqrt();
        Self { values, total }
    }
    pub fn at(&self, e: f64) -> State {
        if e <= 0. {
            return State::default();
        }
        let n = self.values.len() - 1;
        if e >= self.total {
            let mut top = self.values[n];
            top.w *= top.w;
            return top;
        }
        let f = e / self.total * n as f64;
        let i = (f as usize).saturating_sub(1).min(n - 3);
        let t = f - i as f64;
        let weights = [
            -(t - 1.) * (t - 2.) * (t - 3.) / 6.,
            t * (t - 2.) * (t - 3.) / 2.,
            -t * (t - 1.) * (t - 3.) / 2.,
            t * (t - 1.) * (t - 2.) / 6.,
        ];
        let mut state = State::default();
        for (s, k) in self.values[i..i + 4].iter().zip(weights) {
            state.w += k * s.w;
            state.p.a += k * s.p.a;
            state.p.g += k * s.p.g;
        }
        state.p.g = state.p.g.max(0.);
        state.w *= state.w;
        state
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference;
    #[test]
    fn two_ports_against_independent_discretization() {
        let mut worst = [0.0_f64; 2];
        for length in [15., 30., 60.] {
            for w in [0.001, 0.01, 0.5, 3., 8., 11., 15.] {
                for ell in [2., 3., 15., 35., 100.] {
                    let p = slit(length, w, ell, 128);
                    let f = reference::refined(length, w, ell, 1024);
                    worst[0] = worst[0].max((p.g - f.g).abs());
                    worst[1] = worst[1].max((p.a - f.a).abs());
                    assert!(p.g >= 0. && p.g <= w / length && p.a >= 0.);
                }
            }
        }
        eprintln!("105 slit coefficients vs FV: {worst:?}");
        assert!(worst[0] < 1e-9 && worst[1] < 1e-7);
    }
    #[test]
    fn geometric_event_survives_underflow() {
        let p = slit(30., 0.001, 2., 128);
        assert_eq!(p.g, 0.);
        assert!(p.a > 0.);
    }
}
