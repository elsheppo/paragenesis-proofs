//! Full floating-point reference for the two banks with private satellites.
//! Run with `cargo +1.95.0 run --release --offline --locked --example exchange_reference`.
//! This is a point check. Decisions near a tie need separate certification.

const T: usize = 12;
const NEVER: usize = T + 1;
type Link = (usize, usize, f64);

pub struct Truth {
    pub gates: [usize; 2],
    pub mass: [f64; T + 1],
    pub gate_mass: [[f64; T + 1]; 2],
    pub closed: Vec<usize>,
    /// Net flow into the satellite at each bank origin during a tick.
    pub flow: [[f64; T + 1]; 2],
    /// Aperture remaining at each origin after the tick.
    pub opening: [[f64; T + 1]; 2],
    pub max_residual: f64,
    pub max_relative_drift: f64,
}

#[derive(Default)]
struct Pair {
    h: f64,
    swept: f64,
    excess: f64,
    contacts: f64,
    deposited: f64,
}

// Sum the mass of many pairs and three terminals at different scales.
#[derive(Default)]
struct Inventory {
    sum: f64,
    correction: f64,
}

impl Inventory {
    fn add(&mut self, x: f64) {
        let term = x - self.correction;
        let next = self.sum + term;
        self.correction = (next - self.sum) - term;
        self.sum = next;
    }
}

// Synchronous Jacobi on every live volume, including disconnected satellites.
// Captured rows have zero load, zero links and zero concentration.
fn solve(c: &mut Vec<f64>, mut load: Vec<f64>, loss: &[f64], links: &[Link]) -> f64 {
    let mut diagonal: Vec<_> = loss.iter().map(|k| 1. + k).collect();
    for &(i, j, g) in links {
        diagonal[i] += g;
        diagonal[j] += g;
    }
    let mut next = vec![0.; c.len()];
    for _ in 0..96 {
        next.copy_from_slice(&load);
        for &(i, j, g) in links {
            next[i] += g * c[j];
            next[j] += g * c[i];
        }
        let mut change = 0_f64;
        for ((new, &old), &d) in next.iter_mut().zip(c.iter()).zip(&diagonal) {
            *new /= d;
            change = change.max((*new - old).abs());
        }
        std::mem::swap(c, &mut next);
        if change < 1e-15 {
            break;
        }
    }
    // Recheck the simultaneous balance directly as signed exchanges.
    for ((r, &u), &k) in load.iter_mut().zip(c.iter()).zip(loss) {
        assert!((0. ..=2.).contains(&u));
        *r -= u + k * u;
    }
    for &(i, j, g) in links {
        let flow = g * (c[i] - c[j]);
        load[i] -= flow;
        load[j] += flow;
    }
    let residual = load.into_iter().map(f64::abs).fold(0., f64::max);
    assert!(residual < 2e-14, "balance residual {residual}");
    residual
}

/// Index sites by arm*n³ + x + n*y + n²*z. Curves include tick zero.
/// Gate captures and aperture closures are end-of-tick events, 13 if absent.
pub fn reference(n: usize, x: &[f64], thresholds: [f64; 2], theta: f64) -> Truth {
    paced(n, x, thresholds, theta, 1.)
}

/// Scale the capped uptake before limiting it by the remaining opening.
/// At speed zero every side link retains its initial conductance.
pub fn paced(n: usize, x: &[f64], thresholds: [f64; 2], theta: f64, speed: f64) -> Truth {
    assert!(n > 0 && theta >= 0. && thresholds.iter().all(|&a| a > 0.));
    assert!((0. ..=1.).contains(&speed));
    let cube = n.checked_pow(3).unwrap();
    let m = cube.checked_mul(2).unwrap();
    assert_eq!(x.len(), m);
    assert!(x.iter().all(|v| (0. ..=1.).contains(v)));
    let gates = [2 * m, 2 * m + 1];
    let b = 2 * m + 2;
    let mut pairs: Vec<_> = x
        .iter()
        .map(|v| Pair {
            h: (1. + v) / 2.,
            ..Pair::default()
        })
        .collect();
    let mut result = Truth {
        gates: [NEVER; 2],
        mass: [0.; T + 1],
        gate_mass: [[0.; T + 1]; 2],
        closed: vec![NEVER; m],
        flow: [[0.; T + 1]; 2],
        opening: [[0.; T + 1]; 2],
        max_residual: 0.,
        max_relative_drift: 0.,
    };
    result.opening[0][0] = pairs[0].h;
    result.opening[1][0] = pairs[cube].h;

    // First all bank nodes, then their satellites, then G1, G2 and B.
    let mut c = vec![1.; b + 1];
    let mut links = vec![(0, cube, 0.125)];
    for i in 0..m {
        let mut parity = i / cube;
        for stride in [1, n, n * n] {
            let coord = (i / stride) % n;
            parity += coord;
            if coord + 1 < n {
                links.push((i, i + stride, 0.125));
            }
        }
        c[i + m] = (2 * (parity % 2)) as f64;
    }
    let fixed = links.len();
    let mut p = 0.25;
    let initial = c.iter().sum::<f64>() + p * c.len() as f64;
    let mut trapped = 0.;
    for tick in 1..=T {
        p *= 8. / 9.;
        let mut load: Vec<_> = c.iter().map(|u| u + p / 8.).collect();
        let mut loss = vec![1.; c.len()];
        links.truncate(fixed);
        for (i, pair) in pairs.iter().enumerate() {
            loss[i] += 2. * (1. - pair.h);
            loss[m + i] = loss[i];
            if pair.h > 0. {
                links.push((i, m + i, pair.h));
            }
        }
        for (arm, gate) in gates.into_iter().enumerate() {
            let f = arm * cube;
            if result.gates[arm] < tick {
                load[gate] = 0.;
                loss[f] += 1.;
                loss[b] += 1.;
            } else {
                links.push((f, gate, 1.));
                links.push((gate, b, 1.));
            }
        }
        let residual = solve(&mut c, load, &loss, &links);
        result.max_residual = result.max_residual.max(residual);

        // Deposit first. A gate captured now changes neither neighbor's
        // contact count until the next solve. Its dose keeps the overshoot.
        let mut inventory = Inventory::default();
        result.mass[tick] = result.mass[tick - 1] + loss[b] * c[b];
        inventory.add(result.mass[tick] + c[b] + p);
        for (arm, gate) in gates.into_iter().enumerate() {
            let f = arm * cube;
            result.flow[arm][tick] = pairs[f].h * (c[f] - c[m + f]);
            let dose = result.gate_mass[arm][tick - 1] + c[gate];
            result.gate_mass[arm][tick] = dose;
            inventory.add(dose);
            if result.gates[arm] < tick {
                pairs[f].contacts += c[f];
            } else if dose >= thresholds[arm] {
                result.gates[arm] = tick;
                trapped += c[gate] + p;
                c[gate] = 0.;
            } else {
                inventory.add(c[gate] + p);
            }
        }
        inventory.add(trapped);

        for (i, pair) in pairs.iter_mut().enumerate() {
            let s = c[i] + c[m + i];
            let uptake = s.min(1.).min(0.125 + 20. * (s - theta).max(0.));
            let used = pair.h.min(speed * uptake);
            pair.contacts += 2. * (1. - pair.h) * s;
            pair.deposited += loss[i] * c[i] + loss[m + i] * c[m + i];
            pair.swept += used;
            pair.excess += s - used;
            pair.h -= used;
            if pair.h == 0. && result.closed[i] == NEVER {
                result.closed[i] = tick;
            }
            // The swept volume is part of intrinsic uptake. After sealing,
            // both liquids persist and all further intrinsic uptake is excess.
            assert!(pair.h >= 0. && pair.excess >= 0.);
            assert!((pair.h + pair.swept - (1. + x[i]) / 2.).abs() < 2e-14);
            let solid = pair.swept + pair.excess + pair.contacts;
            assert!((pair.deposited - solid).abs() < 2e-14);
            inventory.add(solid + s + 2. * p);
        }
        result.opening[0][tick] = pairs[0].h;
        result.opening[1][tick] = pairs[cube].h;
        let drift = (inventory.sum - initial).abs() / initial;
        assert!(drift < 5e-13, "inventory drift {drift} on tick {tick}");
        result.max_relative_drift = result.max_relative_drift.max(drift);
    }
    result
}

fn binary_pair(theta: f64) -> [Truth; 2] {
    let mut lower = [1.; 16];
    lower[1] = 0.;
    [lower, [1.; 16]].map(|x| reference(2, &x, [233. / 256., 31. / 32.], theta))
}

#[allow(dead_code)] // Also imported as a module.
fn main() {
    let [a, b] = binary_pair(75. / 128.);
    assert!(a.mass[1] < b.mass[1] && a.mass[2] > b.mass[2]);
    assert_eq!((a.gates, b.gates), ([4, 5], [5, 5]));
    for (bit, r) in [a, b].iter().enumerate() {
        let flip = (2..=T).find(|&t| r.flow[0][t] < 0.).unwrap();
        assert!(r.flow[0][flip - 1] > 0.);
        println!(
            "x[1]={bit}  B1 {:.12}  B2 {:.12}  B12 {:.12}  F1 h(1) {:.12}  G1(4) {:.12}  gates {:?}",
            r.mass[1], r.mass[2], r.mass[T], r.opening[0][1], r.gate_mass[0][4], r.gates
        );
        println!(
            "  F1 flow t{} {:+.9} to t{flip} {:+.9}  closed {:?}  drift {:.2e}  residual {:.2e}",
            flip - 1,
            r.flow[0][flip - 1],
            r.flow[0][flip],
            r.closed,
            r.max_relative_drift,
            r.max_residual
        );
    }
    for z in [0., 15. / 16., 1.] {
        let r = reference(1, &[0., z], [13. / 16., 101. / 128.], 23. / 16.);
        println!(
            "n=1 x=[0,{z}]  B1 {:.12}  B2 {:.12}  B12 {:.12}  G2(2) {:.12}  gates {:?}  closed {:?}",
            r.mass[1], r.mass[2], r.mass[T], r.gate_mass[1][2], r.gates, r.closed
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_neighbor_can_reverse_the_order_before_any_gate_capture() {
        let [a, b] = binary_pair(75. / 128.);
        assert!(a.mass[1] + 5e-4 < b.mass[1] && a.mass[2] > b.mass[2] + 3e-5);
        assert_eq!((a.gates, b.gates), ([4, 5], [5, 5]));
        assert!(a.opening[0][1] > b.opening[0][1] + 0.19);
        assert!(a.flow[0][4] > 0. && a.flow[0][5] < 0.);
        assert!(b.flow[0][5] > 0. && b.flow[0][6] < 0.);
        // With the extra uptake term inactive the same pair stays ordered.
        let [a, b] = binary_pair(2.);
        assert_eq!((a.gates, b.gates), ([4, 4], [4, 4]));
        assert!(a.mass[1..].iter().zip(&b.mass[1..]).all(|(l, u)| l < u));
    }

    #[test]
    fn speed_multiplies_capped_uptake_before_clipping_at_the_wall() {
        let [fixed, slow, fast, full] =
            [0., 0.25, 0.75, 1.].map(|speed| paced(1, &[0., 0.], [2.; 2], 13. / 16., speed));
        assert_eq!(fixed.opening, [[0.5; T + 1]; 2]);
        assert_eq!(fixed.closed, [NEVER; 2]);
        // First uptake at the second origin exceeds one before capping.
        assert_eq!(slow.opening[1][1], 0.25);
        assert_eq!(slow.opening[0][1], 0.5 - 0.25 / 8.);
        assert_eq!(fast.closed[1], 1);
        assert_eq!(full.closed[1], 1);
        assert_eq!(fixed.mass[1], full.mass[1]);
        assert!(fixed.mass[2] > slow.mass[2] && slow.mass[2] > full.mass[2]);
    }

    #[test]
    fn both_endpoints_miss_an_earlier_gate_and_larger_b_dose() {
        let [a, mid, b] = [0., 15. / 16., 1.]
            .map(|z| reference(1, &[0., z], [13. / 16., 101. / 128.], 23. / 16.));
        assert_eq!([a.gates, mid.gates, b.gates], [[4, 3], [4, 2], [4, 3]]);
        assert_eq!(mid.closed, [NEVER, NEVER]);
        assert_eq!(b.closed, [NEVER, 2]);
        assert!(a.mass[1] < mid.mass[1] && mid.mass[1] < b.mass[1]);
        assert!(mid.mass[2] > a.mass[2].max(b.mass[2]) + 0.004);
        assert!(mid.mass[T] > a.mass[T].max(b.mass[T]) + 0.045);
    }

    #[test]
    fn complementary_arms_then_simultaneous_capture_and_isolated_tail() {
        for n in [1_usize, 2, 3] {
            let m = 2 * n.pow(3);
            let r = reference(n, &vec![1.; m], [0.125; 2], 13. / 16.);
            assert_eq!(r.gates, [1, 1]);
            for gate in r.gate_mass {
                assert!(gate[1] > 0.125 && gate[1..].iter().all(|v| *v == gate[1]));
            }
            // With h=1 the reflected arm average has uniform initial load.
            let mut mobile = 37. / 72.;
            assert!((r.mass[1] - mobile).abs() < 2e-14);
            for tick in 2..=T {
                let release = (8_f64 / 9.).powi(tick as i32) / 32.;
                mobile = (mobile + release) / 4.;
                assert!((r.mass[tick] - r.mass[tick - 1] - 3. * mobile).abs() < 2e-14);
            }
        }
    }
}
