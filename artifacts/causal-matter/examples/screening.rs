//! Steady Robin uptake on a periodic trench wall. See SCREENING.md.
//! All lengths in periods. The crest plane is y=0. No fluid grid.
use std::f64::consts::{FRAC_PI_2, PI, TAU};

#[derive(Clone, Copy, Debug)]
struct Wall {
    opening: f64,
    depth: f64,
    ell: f64,
}
#[derive(Clone, Copy, Debug)]
struct Flux {
    supply: f64,
    crest: f64,
    sides: f64,
    floor: f64,
}

impl Flux {
    fn balance(self) -> f64 {
        ((self.crest + self.sides + self.floor) / self.supply - 1.).abs()
    }
}

// Integrate cos(p x) cos(q x) from 0 to b.
fn overlap(p: f64, q: f64, b: f64) -> f64 {
    let integral = |k: f64| if k == 0. { b } else { (k * b).sin() / k };
    0.5 * (integral(p - q) + integral(p + q))
}

// i-th solution of lambda tan(lambda b) = k. Evaluate tan on its first branch.
fn root(i: usize, b: f64, k: f64) -> f64 {
    let base = PI * i as f64;
    let (mut lo, mut hi) = (0., FRAC_PI_2);
    for _ in 0..55 {
        let phase = 0.5 * (lo + hi);
        if (base + phase) * phase.tan() < b * k {
            lo = phase;
        } else {
            hi = phase;
        }
    }
    (base + 0.5 * (lo + hi)) / b
}

// Cholesky on the lower triangle of the assembled positive energy form.
fn solve(mut a: Vec<Vec<f64>>, rhs: f64) -> Vec<f64> {
    let n = a.len();
    let mut x = vec![0.; n];
    x[0] = rhs;
    for i in 0..n {
        for j in 0..=i {
            let v = a[i][j] - dot(&a[i][..j], &a[j][..j]);
            if i == j {
                assert!(v > 0.);
                a[i][i] = v.sqrt();
                x[i] /= a[i][i];
            } else {
                a[i][j] = v / a[j][j];
                x[i] -= a[i][j] * x[j];
            }
        }
    }
    for i in (0..n).rev() {
        for j in i + 1..n {
            x[i] -= a[j][i] * x[j];
        }
        x[i] /= a[i][i];
    }
    x
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(u, v)| u * v).sum()
}

struct System {
    response: Response,
    crest: Vec<f64>,
    sides: Vec<f64>,
    floor: Vec<f64>,
}

// Galerkin matrix of the reactive wall alone, including the trench.
// A reduced response also incorporates the upper fluid for discarded modes.
struct Response(Vec<Vec<f64>>);

fn upper(i: usize, height: f64) -> f64 {
    if i == 0 {
        0.5 / height
    } else {
        let p = TAU * i as f64;
        0.25 * p / (p * height).tanh()
    }
}

impl Response {
    fn trace(&self, height: f64) -> Vec<f64> {
        assert!(height > 0.);
        let mut a = self.0.clone();
        for (i, row) in a.iter_mut().enumerate() {
            row[i] += upper(i, height);
        }
        solve(a, 0.5 / height)
    }

    // Eliminate discarded harmonics with a fixed upper admittance at calibration.
    // Save only the lower triangle for the surviving modes.
    fn reduce(&self, height: f64, keep: usize) -> Self {
        assert!(keep > 0 && keep <= self.0.len());
        let mut a = self.0.clone();
        for i in (keep..a.len()).rev() {
            let (rows, tail) = a.split_at_mut(i);
            let last = &tail[0];
            let d = last[i] + upper(i, height);
            assert!(d > 0.);
            for (j, row) in rows.iter_mut().enumerate() {
                let u = last[j] / d;
                for (entry, &v) in row[..=j].iter_mut().zip(last) {
                    *entry -= u * v;
                }
            }
        }
        Self(
            a.into_iter()
                .take(keep)
                .enumerate()
                .map(|(i, row)| row[..=i].to_vec())
                .collect(),
        )
    }

    fn supply(&self, height: f64) -> f64 {
        (1. - self.trace(height)[0]) / height
    }
}

impl System {
    fn flux(&self, height: f64) -> Flux {
        let x = self.response.trace(height);
        Flux {
            supply: (1. - x[0]) / height,
            crest: dot(&self.crest, &x),
            sides: dot(&self.sides, &x),
            floor: dot(&self.floor, &x),
        }
    }
}

impl Wall {
    fn assemble(self, n: usize, trench_modes: usize) -> System {
        assert!(self.ell > 0. && n > 0 && trench_modes > 0);
        assert!(self.depth >= 0. && (0.0..1.).contains(&self.opening));
        let b = self.opening * 0.5;
        let k = 1. / self.ell;
        let p: Vec<f64> = (0..n).map(|j| TAU * j as f64).collect();
        let mut a = vec![vec![0.; n]; n];
        let mut crest = vec![0.; n];
        let mut sides = vec![0.; n];
        let mut floor = vec![0.; n];
        // Match normal derivatives at y=0 on a mirror half-period.
        for (i, &pi) in p.iter().enumerate() {
            a[i][i] = k * if i == 0 { 0.5 } else { 0.25 };
            for j in 0..=i {
                a[i][j] -= k * overlap(pi, p[j], b);
            }
            crest[i] = 2. * k * (if i == 0 { 0.5 } else { 0. } - overlap(pi, 0., b));
        }
        if b > 0. {
            for i in 0..trench_modes {
                let q = root(i, b, k);
                let norm = overlap(q, q, b);
                let z = q * self.depth;
                let t = z.tanh();
                let e = (-z).exp();
                let sech = 2. * e / (1. + e * e);
                let denom = 1. + (k / q) * t;
                let admittance = (q * t + k) / denom;
                // Integrate c along the two sides and over the floor separately.
                let wall = 2. * k * (q * b).cos() * (t + (k / q) * (1. - sech)) / (q * denom);
                let bed = 2. * k * overlap(q, 0., b) * sech / denom;
                let v: Vec<_> = p.iter().map(|&pj| overlap(pj, q, b)).collect();
                for m in 0..n {
                    let u = v[m] / norm;
                    for (entry, &vj) in a[m][..=m].iter_mut().zip(&v) {
                        *entry += admittance * u * vj;
                    }
                    sides[m] += wall * u;
                    floor[m] += bed * u;
                }
            }
        }
        System {
            response: Response(a),
            crest,
            sides,
            floor,
        }
    }
}

fn flat(height: f64, ell: f64) -> f64 {
    1. / (height + ell)
}
fn error(estimate: f64, direct: f64) -> f64 {
    estimate / direct - 1.
}

// Mean counts as a mode. Uniform supply in a harmonic slab, see energy argument.
fn retained_modes(h_cal: f64, h: f64, tolerance: f64) -> usize {
    assert!(h_cal > 0. && h > 0. && tolerance > 0.);
    ((2. / tolerance).ln_1p() / (4. * PI * h.min(h_cal))).ceil() as usize
}

fn main() {
    const CAL: f64 = 0.5;
    const FAR: f64 = 2.;
    const NEAR: f64 = 0.05;
    const N: usize = 256;
    let keep = retained_modes(CAL, NEAR, 1e-3).min(N);
    let mut worst_adaptive: f64 = 0.;
    let mut balance: f64 = 0.;
    let mut convergence: f64 = 0.;
    let mut transfer: f64 = 0.;
    let mut worst_near: f64 = 0.;
    let mut worst_reduced: f64 = 0.;
    let mut lower_change: f64 = 0.;
    let mut profile_change: f64 = 0.;
    println!("opening\tdepth\tell\tflux\tflat_ratio\tfloor_fraction\tell_eff\tarea_error\tfar_error\tnear_error\tnear_2_modes\tnear_5_modes\tnear_9_modes\tnear_{keep}_modes\tchange_64_128\tchange_128_256\tbalance");
    for ell in [0.01, 1., 100.] {
        let smooth = Wall {
            opening: 0.,
            depth: 0.,
            ell,
        };
        for h in [NEAR, CAL, FAR] {
            let f = smooth.assemble(16, 32).flux(h);
            assert!(error(f.supply, flat(h, ell)).abs() < 1e-11 && f.balance() < 1e-11);
        }
        for depth in [0.125, 1., 4.] {
            for opening in [0.25, 0.75] {
                let w = Wall {
                    opening,
                    depth,
                    ell,
                };
                let coarse = w.assemble(N / 4, N / 2).flux(CAL);
                let middle = w.assemble(N / 2, N);
                let mid = middle.flux(CAL);
                let direct = w.assemble(N, 2 * N);
                let f = direct.flux(CAL);
                let far = direct.flux(FAR);
                let near = direct.flux(NEAR);
                let more = w.assemble(N, 4 * N).flux(CAL);
                lower_change = lower_change.max(error(more.supply, f.supply).abs());
                for (height, full) in [(NEAR, near), (CAL, f), (FAR, far)] {
                    profile_change =
                        profile_change.max(error(middle.flux(height).supply, full.supply).abs());
                }
                for result in [coarse, mid, f, far, near, more] {
                    assert!(
                        result.supply > 0.
                            && result.sides > 0.
                            && result.crest > 0.
                            && result.floor >= 0.
                    );
                    balance = balance.max(result.balance());
                }
                let eff = 1. / f.supply - CAL;
                assert!(eff > 0.);
                let area = error(flat(CAL, ell / (1. + 2. * depth)), f.supply);
                let away = error(flat(FAR, eff), far.supply);
                let close = error(flat(NEAR, eff), near.supply);
                let [near2, near5, near9, adaptive] = [2, 5, 9, keep].map(|keep| {
                    let reduced = direct.response.reduce(CAL, keep);
                    assert!(error(reduced.supply(CAL), f.supply).abs() < 1e-10);
                    error(reduced.supply(NEAR), near.supply)
                });
                worst_adaptive = worst_adaptive.max(adaptive.abs());
                worst_reduced = worst_reduced.max(near9.abs());
                let change = error(mid.supply, f.supply).abs();
                let change0 = error(coarse.supply, mid.supply).abs();
                convergence = convergence.max(change);
                transfer = transfer.max(away.abs());
                worst_near = worst_near.max(close.abs());
                println!("{opening}\t{depth}\t{ell}\t{:.8}\t{:.6}\t{:.5e}\t{eff:.8}\t{area:.6e}\t{away:.6e}\t{close:.6e}\t{near2:.6e}\t{near5:.6e}\t{near9:.6e}\t{adaptive:.6e}\t{change0:.4e}\t{change:.4e}\t{:.4e}",
                    f.supply, f.supply/flat(CAL,ell), f.floor/f.supply, f.balance());
            }
        }
    }
    eprintln!("max relative balance={balance:.3e} change={convergence:.3e} far={transfer:.3e} near={worst_near:.3e} reduced={worst_reduced:.3e} adaptive={worst_adaptive:.3e} lower_change={lower_change:.3e} all_heights_change={profile_change:.3e}");
    assert!(balance < 1e-10 && profile_change < 2e-5 && lower_change < 1e-6);
    assert!(transfer < 1e-4 && worst_near > 0.2 && worst_reduced < 1e-5);
    assert!(worst_adaptive < 1e-3);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn zero_depth_is_flat_despite_mode_conversion() {
        for ell in [0.01, 1., 100.] {
            let wall = Wall {
                opening: 0.6,
                depth: 0.,
                ell,
            };
            let f = wall.assemble(128, 1024).flux(0.5);
            assert!(error(f.supply, flat(0.5, ell)).abs() < 1e-6, "{f:?}");
            assert!(f.sides == 0. && (f.floor / f.supply - wall.opening).abs() < 1e-6);
            assert!(f.balance() < 1e-10);
        }
    }

    #[test]
    fn same_area_and_centered_height_variance_different_uptake() {
        let a = Wall {
            opening: 0.25,
            depth: 4.,
            ell: 0.01,
        };
        let b = Wall { opening: 0.75, ..a };
        let j = |w: Wall| w.assemble(96, 192).flux(0.5).supply;
        assert!(j(a) > 1.17 * j(b));
        let deep = Wall { ell: 1., ..a };
        let shallow = Wall {
            ell: 100.,
            depth: 0.125,
            ..a
        };
        let area_error = |w: Wall| error(flat(0.5, w.ell / (1. + 2. * w.depth)), j(w));
        assert!(area_error(deep) > 0.98 && area_error(shallow).abs() < 1e-3);
    }

    #[test]
    fn first_mode_is_the_fitted_length_and_order_controls_transfer() {
        let cal = 0.37;
        assert_eq!(retained_modes(0.5, 0.05, 1e-3), 13);
        for (opening, depth, ell) in [(0.37, 1.39, 0.003), (0.84, 0.6, 0.9), (0.09, 3.6, 37.)] {
            let wall = Wall {
                opening,
                depth,
                ell,
            }
            .assemble(128, 256)
            .response;
            let ell_eff = 1. / wall.supply(cal) - cal;
            for h in [0.017, 0.096, 0.15, 0.67, 2.4] {
                let direct = wall.supply(h);
                let scalar = wall.reduce(cal, 1).supply(h);
                assert!(error(scalar, flat(h, ell_eff)).abs() < 1e-10);
                for tol in [1e-2, 1e-4, 1e-6] {
                    let keep = retained_modes(cal, h, tol);
                    let reduced = wall.reduce(cal, keep).supply(h);
                    let bound = 2. / (4. * PI * (keep as f64) * h.min(cal)).exp_m1();
                    assert!(bound <= tol && error(reduced, direct).abs() <= bound + 1e-11);
                }
            }
        }
    }
}
