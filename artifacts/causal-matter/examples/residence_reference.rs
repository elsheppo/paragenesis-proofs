//! Spatial point reference for EXCHANGE with liquid stored in each passage.
//! Run with cargo +1.95.0 run --release --offline --locked --example residence_reference.
//! Mesh refinement tests the spatial approximation at fixed unit time steps.
//! A floating-point branch near a threshold needs independent certification.

const T: usize = 12;
const NEVER: usize = T + 1;
type Edge = (usize, usize, f64);

pub struct Truth {
    pub gates: [usize; 2],
    pub mass: [f64; T + 1],
    pub gate_mass: [[f64; T + 1]; 2],
    pub closed: Vec<usize>,
    /// Tick-one concentration at bank site zero.
    pub first_bank: f64,
    /// Tick-one concentration in its satellite before any reset.
    pub first_satellite: f64,
    /// Tick-one concentration at B, equal to mass[1].
    pub first_b: f64,
    pub max_relative_drift: f64,
    /// Largest absolute mixed-volume or per-unit-area interior cell imbalance.
    pub max_residual: f64,
    /// Inert solute in the liquid swept out of all passages through tick T.
    pub swept_liquid: f64,
}

#[derive(Default)]
struct Sum {
    value: f64,
    correction: f64,
}

impl Sum {
    fn add(&mut self, v: f64) {
        let term = v - self.correction;
        let total = self.value + term;
        self.correction = (total - self.value) - term;
        self.value = total;
    }
}

// A mass-lumped linear finite element mesh on [0,1]. Each interval has
// conductance g = 1/dx. Each interior vertex stores q = sigma*dx, with q/2
// on each end. Even those half cells start empty, unlike the mixed volumes.
// All coefficients below are per unit area, including the history load.
struct Line {
    g: f64,
    q: f64,
    steps: Vec<Pivot>,
    link: f64,
    shunt: [f64; 2],
}

struct Pivot {
    left: f64,
    right: f64,
    inverse: f64,
}

struct Passage {
    h: f64,
    previous: Vec<f64>,
    current: Vec<f64>,
}

struct Balance {
    input: [f64; 2],
    stored: f64,
    worst: f64,
}

impl Line {
    fn new(sigma: f64, segments: usize) -> Self {
        assert!(sigma.is_finite() && sigma >= 0. && segments > 0);
        let g = segments as f64;
        let q = sigma / g;
        let mut link = g;
        let mut shunt = [q / 2., 0.];
        let mut steps = Vec::with_capacity(segments - 1);
        // After eliminating through vertex j-1, the bank and vertex j are
        // connected by 'link'. Eliminate j into the bank and j+1 without
        // subtracting two nearly equal conductances on a fine mesh.
        for _ in 1..segments {
            let grounded = shunt[1] + q;
            let inverse = 1. / (link + g + grounded);
            let left = link * inverse;
            let right = g * inverse;
            steps.push(Pivot {
                left,
                right,
                inverse,
            });
            shunt[0] += grounded * left;
            shunt[1] = grounded * right;
            link = g * left;
        }
        shunt[1] += q / 2.;
        Self {
            g,
            q,
            steps,
            link,
            shunt,
        }
    }

    fn condense(&self, tube: &mut Passage) -> [f64; 2] {
        let v = &tube.previous;
        let mut load = [self.q * v[0] / 2., 0.];
        for (i, step) in self.steps.iter().enumerate() {
            let prior = load[1] + self.q * v[i + 1];
            tube.current[i + 1] = prior * step.inverse;
            load[0] += step.left * prior;
            load[1] = step.right * prior;
        }
        load[1] += self.q * v[v.len() - 1] / 2.;
        load
    }

    // Back-substitute. Recompute the two outward derivatives from the
    // physical end cells and check the original interior equations.
    fn recover(&self, tube: &mut Passage, ends: [f64; 2]) -> Balance {
        let v = &tube.previous;
        let u = &mut tube.current;
        let n = u.len() - 1;
        u[0] = ends[0];
        u[n] = ends[1];
        for (i, step) in self.steps.iter().enumerate().rev() {
            u[i + 1] += step.left * ends[0] + step.right * u[i + 2];
        }
        // The end-cell change augments the one-sided difference. The
        // sum of these inputs equals the change in trapezoidal storage.
        let input = [
            self.g * (u[0] - u[1]) + self.q * (u[0] - v[0]) / 2.,
            self.g * (u[n] - u[n - 1]) + self.q * (u[n] - v[n]) / 2.,
        ];
        let mut worst = 0_f64;
        let mut integral = Sum::default();
        integral.add((u[0] + u[n]) / 2.);
        for j in 1..n {
            assert!(u[j].is_finite() && u[j] >= 0.);
            let r = self.g * ((u[j] - u[j - 1]) + (u[j] - u[j + 1])) + self.q * (u[j] - v[j]);
            worst = worst.max(r.abs());
            integral.add(u[j]);
        }
        std::mem::swap(&mut tube.current, &mut tube.previous);
        Balance {
            input,
            stored: self.q * integral.value,
            worst,
        }
    }
}

struct Row {
    diagonal: f64,
    rhs: f64,
    neighbors: Vec<(usize, f64)>,
}

fn join(rows: &mut [Row], i: usize, j: usize, g: f64) {
    rows[i].diagonal += g;
    rows[j].diagonal += g;
    rows[i].neighbors.push((j, g));
    rows[j].neighbors.push((i, g));
}

// Only the line interiors are eliminated. Both end stores remain unknowns,
// including a satellite whose passage has sealed.
fn stores(
    load: &[f64],
    loss: &[f64],
    links: &[Edge],
    tubes: &mut [Passage],
    line: &Line,
) -> Vec<f64> {
    let mut rows: Vec<_> = load
        .iter()
        .zip(loss)
        .map(|(&rhs, &wall)| Row {
            diagonal: 1. + wall,
            rhs,
            neighbors: Vec::new(),
        })
        .collect();
    for &(i, j, g) in links {
        join(&mut rows, i, j, g);
    }
    let m = tubes.len();
    for (i, tube) in tubes.iter_mut().enumerate() {
        if tube.h == 0. {
            continue;
        }
        let history = line.condense(tube);
        for (end, j) in [i, i + m].into_iter().enumerate() {
            rows[j].diagonal += tube.h * line.shunt[end];
            rows[j].rhs += tube.h * history[end];
        }
        join(&mut rows, i, i + m, tube.h * line.link);
    }
    // Gauss-Seidel updates on the strictly diagonally dominant reduced rows.
    let mut c = vec![0.; rows.len()];
    for _ in 0..96 {
        let mut stable = true;
        for (i, row) in rows.iter().enumerate() {
            let mut rhs = row.rhs;
            for &(j, g) in &row.neighbors {
                rhs += g * c[j];
            }
            let value = rhs / row.diagonal;
            stable &= value == c[i];
            c[i] = value;
        }
        if stable {
            return c;
        }
    }
    panic!("mixed-volume iteration did not converge");
}

#[derive(Clone, Copy)]
enum Growth {
    Kinetic {
        theta: f64,
        speed: f64,
    },
    Prescribed {
        initial: [f64; 3],
        target: f64,
        reset: bool,
    },
}

/// Index by arm*n³ + x + n*y + n²*z. Tick zero has no deposits and tick 13
/// denotes no capture or closure. Aperture changes follow each unit solve.
pub fn solve(
    n: usize,
    x: &[f64],
    thresholds: [f64; 2],
    theta: f64,
    speed: f64,
    sigma: f64,
    segments: usize,
) -> Truth {
    assert!(theta >= 0. && (0. ..=1.).contains(&speed));
    run(
        n,
        x,
        thresholds,
        Growth::Kinetic { theta, speed },
        Line::new(sigma, segments),
    )
}

/// Initial solute before release, uniform on [banks, satellites, gates and B].
/// Sweep to the common target after the first solve, then hold that height.
pub fn prescribed(
    n: usize,
    x: &[f64],
    thresholds: [f64; 2],
    sigma: f64,
    segments: usize,
    initial: [f64; 3],
    target: f64,
) -> Truth {
    run(
        n,
        x,
        thresholds,
        Growth::Prescribed {
            initial,
            target,
            reset: false,
        },
        Line::new(sigma, segments),
    )
}

/// As prescribed, trapping each satellite's mobile solute after tick one.
/// Its precursor and any remaining liquid in the passage stay active.
pub fn prescribed_reset(
    n: usize,
    x: &[f64],
    thresholds: [f64; 2],
    sigma: f64,
    segments: usize,
    initial: [f64; 3],
    target: f64,
) -> Truth {
    run(
        n,
        x,
        thresholds,
        Growth::Prescribed {
            initial,
            target,
            reset: true,
        },
        Line::new(sigma, segments),
    )
}

fn run(n: usize, x: &[f64], thresholds: [f64; 2], growth: Growth, line: Line) -> Truth {
    assert!(n > 0 && thresholds.iter().all(|&v| v > 0.));
    let cube = n.checked_pow(3).unwrap();
    let m = cube.checked_mul(2).unwrap();
    assert_eq!(x.len(), m);
    assert!(x.iter().all(|v| (0. ..=1.).contains(v)));
    let gates = [2 * m, 2 * m + 1];
    let b = 2 * m + 2;
    let mut result = Truth {
        gates: [NEVER; 2],
        mass: [0.; T + 1],
        gate_mass: [[0.; T + 1]; 2],
        closed: vec![NEVER; m],
        first_bank: 0.,
        first_satellite: 0.,
        first_b: 0.,
        max_relative_drift: 0.,
        max_residual: 0.,
        swept_liquid: 0.,
    };
    let vertices = line.steps.len() + 2;
    let mut tubes: Vec<_> = x
        .iter()
        .map(|&v| Passage {
            h: (1. + v) / 2.,
            previous: vec![0.; vertices],
            current: vec![0.; vertices],
        })
        .collect();
    let mut c = vec![1.; b + 1];
    let mut links = vec![(0, cube, 0.125)];
    for i in 0..m {
        let mut parity = i / cube;
        for stride in [1, n, n * n] {
            let coord = (i / stride) % n;
            if coord + 1 < n {
                links.push((i, i + stride, 0.125));
            }
            parity += coord;
        }
        c[i + m] = (2 * (parity % 2)) as f64;
    }
    if let Growth::Prescribed {
        initial, target, ..
    } = growth
    {
        assert!(initial.iter().all(|&v| v.is_finite() && v >= 0.));
        assert!(target >= 0. && tubes.iter().all(|tube| target <= tube.h));
        c[..m].fill(initial[0]);
        c[m..2 * m].fill(initial[1]);
        c[2 * m..].fill(initial[2]);
    }
    let fixed = links.len();
    let mut p = 0.25;
    let mut initial = Sum::default();
    for &v in &c {
        initial.add(v + p);
    }
    let mut pair_solid = Sum::default();
    let mut trapped_stores = Sum::default();
    let mut swept_liquid = Sum::default();
    for tick in 1..=T {
        p *= 8. / 9.;
        let mut load: Vec<_> = c.iter().map(|&v| v + p / 8.).collect();
        let mut loss = vec![1.; b + 1];
        for (i, tube) in tubes.iter().enumerate() {
            loss[i] += 2. * (1. - tube.h);
            loss[m + i] = loss[i];
        }
        links.truncate(fixed);
        for (arm, gate) in gates.into_iter().enumerate() {
            let feeder = arm * cube;
            if result.gates[arm] < tick {
                load[gate] = 0.;
                loss[feeder] += 1.;
                loss[b] += 1.;
            } else {
                links.extend([(feeder, gate, 1.), (gate, b, 1.)]);
            }
        }
        c = stores(&load, &loss, &links, &mut tubes, &line);
        if tick == 1 {
            result.first_bank = c[0];
            result.first_satellite = c[m];
            result.first_b = c[b];
        }

        // Check the original signed balances before changing any geometry.
        let mut residual = load;
        for (i, &v) in c.iter().enumerate() {
            assert!(v.is_finite() && v >= 0.);
            residual[i] -= (1. + loss[i]) * v;
        }
        for &(i, j, g) in &links {
            let exchange = g * (c[i] - c[j]);
            residual[i] -= exchange;
            residual[j] += exchange;
        }
        let mut inventory = Sum::default();
        for (i, tube) in tubes.iter_mut().enumerate() {
            let j = m + i;
            let liquid = if tube.h > 0. {
                let balance = line.recover(tube, [c[i], c[j]]);
                residual[i] -= tube.h * balance.input[0];
                residual[j] -= tube.h * balance.input[1];
                result.max_residual = result.max_residual.max(balance.worst);
                balance.stored
            } else {
                0.
            };

            let s = c[i] + c[j];
            let (used, remaining) = match growth {
                Growth::Kinetic { theta, speed } => {
                    let uptake = s.min(1.).min(0.125 + 20. * (s - theta).max(0.));
                    let used = tube.h.min(speed * uptake);
                    (used, tube.h - used)
                }
                Growth::Prescribed { target, .. } => (tube.h - target, target),
            };
            assert!(
                (0. ..=s).contains(&used),
                "insufficient uptake at pair {i}, tick {tick}"
            );
            pair_solid.add(used);
            pair_solid.add(s - used);
            pair_solid.add(2. * (1. - tube.h) * s);
            // The displaced solute is trapped separately from swept solid.
            // The remaining cross-section retains this same solved profile.
            swept_liquid.add(used * liquid);
            tube.h = remaining;
            if tick == 1 && matches!(growth, Growth::Prescribed { reset: true, .. }) {
                trapped_stores.add(c[j]);
                c[j] = 0.;
            }
            inventory.add(c[i] + c[j] + 2. * p + remaining * liquid);
            if remaining == 0. && result.closed[i] == NEVER {
                result.closed[i] = tick;
            }
        }
        for r in residual {
            result.max_residual = result.max_residual.max(r.abs());
        }
        result.mass[tick] = result.mass[tick - 1] + loss[b] * c[b];
        inventory.add(result.mass[tick] + c[b] + p);
        for (arm, gate) in gates.into_iter().enumerate() {
            let dose = result.gate_mass[arm][tick - 1] + c[gate];
            result.gate_mass[arm][tick] = dose;
            inventory.add(dose);
            if result.gates[arm] < tick {
                pair_solid.add(c[arm * cube]);
            } else if dose >= thresholds[arm] {
                result.gates[arm] = tick;
                trapped_stores.add(c[gate] + p);
                c[gate] = 0.;
            } else {
                inventory.add(c[gate] + p);
            }
        }
        inventory.add(pair_solid.value);
        inventory.add(trapped_stores.value);
        inventory.add(swept_liquid.value);
        let drift = (inventory.value - initial.value).abs() / initial.value;
        assert!(
            drift < 5e-13,
            "relative mass drift {drift:e} at tick {tick}"
        );
        result.max_relative_drift = result.max_relative_drift.max(drift);
    }
    result.swept_liquid = swept_liquid.value;
    result
}

fn bypass(segments: usize) -> Truth {
    let x: Vec<_> = (0..16).map(|j| (13 * j % 16) as f64 / 16.).collect();
    solve(2, &x, [3. / 8., 13. / 16.], 0.5, 1., 4., segments)
}

fn dose_change(a: &Truth, b: &Truth) -> f64 {
    let curves = |v: &Truth| {
        [v.mass, v.gate_mass[0], v.gate_mass[1]]
            .into_iter()
            .flatten()
    };
    curves(a)
        .zip(curves(b))
        .map(|(u, v)| (u - v).abs())
        .fold(0., f64::max)
}

fn fold(v: f64, target: f64, reset: bool, segments: usize) -> Truth {
    let initial = [3.9866207217313985, 0.9683467913809755, 1.9722222222222223];
    let model = if reset { prescribed_reset } else { prescribed };
    model(
        1,
        &[v; 2],
        [9. / 8.; 2],
        289. / 64.,
        segments,
        initial,
        target,
    )
}

#[allow(dead_code)] // Also imported as a module.
fn main() {
    let mut previous = bypass(16);
    println!(
        "bypass gates {:?}, closures {:?}",
        previous.gates, previous.closed
    );
    println!(
        "segments  B1  B2  B12  max-dose-change  swept-liquid  max-relative-drift  max-residual"
    );
    for n in [32, 64, 128, 256, 512, 1024, 2048, 4096] {
        let v = bypass(n);
        assert_eq!(previous.gates, v.gates);
        assert_eq!(previous.closed, v.closed);
        println!(
            "{n}  {:.12}  {:.12}  {:.12}  {:.6e}  {:.12}  {:.3e}  {:.3e}",
            v.mass[1],
            v.mass[2],
            v.mass[T],
            dose_change(&v, &previous),
            v.swept_liquid,
            v.max_relative_drift,
            v.max_residual
        );
        previous = v;
    }
    let d = 1. / 1024.;
    for (target, reset) in [(0.25, false), (0.25, true), (0., true)] {
        let [a, b] = [0., d].map(|v| fold(v, target, reset, 4096));
        assert_eq!([a.gates, b.gates], [[2, 2]; 2]);
        println!(
            "d=1/1024  target {target}  reset {reset}  dB1/d² {:.8e}  dB2/d {:.8e}",
            (b.first_b - a.first_b) / (d * d),
            (b.mass[2] - a.mass[2]) / d
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quadratic_profile_recovers_signed_end_fluxes_and_half_cell_storage() {
        // With sigma=4, v=u-1/2 gives the exact nodal solution u=3-3z+z².
        for n in [1, 2, 17, 256] {
            let line = Line::new(4., n);
            let mut tube = Passage {
                h: 1.,
                previous: (0..=n)
                    .map(|j| {
                        let z = j as f64 / n as f64;
                        2.5 - 3. * z + z * z
                    })
                    .collect(),
                current: vec![0.; n + 1],
            };
            let history = line.condense(&mut tube);
            let ends = [3., 1.];
            let balance = line.recover(&mut tube, ends);
            for (j, flux) in [3., -1.].into_iter().enumerate() {
                let predicted =
                    line.shunt[j] * ends[j] + line.link * (ends[j] - ends[1 - j]) - history[j];
                assert!((predicted - flux).abs() < 2e-12);
                assert!((balance.input[j] - flux).abs() < 2e-12);
            }
            let integral = (11. + (n as f64).powi(-2)) / 6.;
            assert!((balance.stored - 4. * integral).abs() < 2e-12);
            assert!(balance.worst < 2e-12);
        }
    }

    #[test]
    fn no_storage_recovers_the_exchange_order_reversal() {
        for n in [1, 17, 256] {
            let [a, b] = [0., 1.].map(|bit| {
                let mut x = [1.; 16];
                x[1] = bit;
                solve(2, &x, [233. / 256., 31. / 32.], 75. / 128., 1., 0., n)
            });
            assert_eq!([a.gates, b.gates], [[4, 5], [5, 5]]);
            assert!(a.mass[1] < b.mass[1] && a.mass[2] > b.mass[2]);
            assert!((a.mass[T] - 1.1233674536694562).abs() < 2e-14);
            assert!((b.mass[T] - 1.1098245776338407).abs() < 2e-14);
            assert_eq!([a.swept_liquid, b.swept_liquid], [0.; 2]);
        }
    }

    #[test]
    fn partial_sweeps_and_bypass_converge_before_and_after_the_last_seal() {
        let [a, b, c] = [64, 128, 256].map(bypass);
        for v in [&a, &b, &c] {
            assert_eq!(v.gates, [1, 7]);
            assert_eq!(
                v.closed,
                [13, 2, 1, 13, 1, 13, 13, 1, 1, 13, 13, 2, 13, 1, 1, 13]
            );
            assert!(v.max_relative_drift < 2e-13 && v.max_residual < 2e-12);
            assert!(v.swept_liquid > 9.);
            let mut mobile = (v.mass[7] - v.mass[6]) / 2.;
            for t in 8..=T {
                mobile = (mobile + (8_f64 / 9.).powi(t as i32) / 32.) / 4.;
                assert!((v.mass[t] - v.mass[t - 1] - 3. * mobile).abs() < 2e-14);
            }
        }
        let dose_ratio = dose_change(&a, &b) / dose_change(&b, &c);
        let sweep_ratio = (a.swept_liquid - b.swept_liquid) / (b.swept_liquid - c.swept_liquid);
        assert!((3.99..4.01).contains(&dose_ratio));
        assert!((3.99..4.01).contains(&sweep_ratio));
    }

    #[test]
    fn disconnected_banks_still_sweep_after_simultaneous_gate_capture() {
        let [fixed, moving] =
            [0., 1.].map(|speed| solve(1, &[0.; 2], [0.125; 2], 0., speed, 1., 256));
        assert_eq!([fixed.gates, moving.gates], [[1, 1]; 2]);
        assert_eq!(fixed.closed, [NEVER; 2]);
        assert_eq!(moving.closed, [4, 1]);
        assert_eq!(fixed.swept_liquid, 0.);
        assert!((moving.swept_liquid - 0.294663177157).abs() < 1e-12);
        assert_eq!(fixed.mass, moving.mass);
        for gate in moving.gate_mass {
            assert!(gate[1] > 0.125 && gate[1..].iter().all(|v| *v == gate[1]));
        }
    }

    #[test]
    fn an_open_passage_retains_a_larger_second_tick_secant_after_satellite_reset() {
        let d = 1. / 256.;
        let [live, reset, closed] =
            [(0.25, false), (0.25, true), (0., true)].map(|(target, reset)| {
                let [a, b] = [0., d].map(|v| fold(v, target, reset, 2048));
                assert_eq!([a.gates, b.gates], [[2, 2]; 2]);
                assert!((a.first_bank - 1.).abs() < 3e-8);
                assert!(b.first_satellite - a.first_satellite > 0.05 * d);
                assert!((4.1e-4..4.3e-4).contains(&((b.first_b - a.first_b) / (d * d))));
                (b.mass[2] - a.mass[2]) / d
            });
        assert!((1.9e-4..2.1e-4).contains(&live));
        assert!((1.4e-4..1.5e-4).contains(&reset));
        assert!((0. ..3e-6).contains(&closed));
        let [a, b] = [false, true].map(|reset| fold(d, 0., reset, 256));
        assert_eq!(a.closed, [1; 2]);
        assert_eq!(a.mass, b.mass);
        assert_eq!(a.swept_liquid, b.swept_liquid);
    }

    #[test]
    #[should_panic(expected = "insufficient uptake")]
    fn prescribed_sweeps_require_available_solid() {
        prescribed(1, &[1.; 2], [1.; 2], 4., 32, [0.; 3], 0.25);
    }
}
