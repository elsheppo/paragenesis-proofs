//! Independent 12-tick reference on all 6 n³ + 3 sites.
//! Run the census with `cargo +1.95.0 test --offline --locked --release
//! --example network_reference -- --ignored --nocapture`.

const TICKS: usize = 12;
const DEFAULT_GATES: [f64; 2] = [39. / 64., 31. / 32.];

struct Network {
    edges: Vec<Vec<(usize, f64)>>,
    sink: Vec<f64>,
    capacity: Vec<f64>,
    gates: [usize; 2],
    b: usize,
}

impl Network {
    fn link(&mut self, i: usize, j: usize, g: f64) {
        self.edges[i].push((j, g));
        self.edges[j].push((i, g));
    }

    fn new(n: usize, thresholds: [f64; 2], inputs: &[Option<f64>]) -> Self {
        assert!(n > 0 && thresholds.iter().all(|&t| t >= 0.));
        let cube = n.checked_pow(3).unwrap();
        assert_eq!(inputs.len(), cube.checked_mul(2).unwrap());
        let first = inputs.len() * 3;
        let mut net = Self {
            edges: vec![vec![]; first + 3],
            sink: vec![0.; first + 3],
            capacity: vec![f64::INFINITY; first + 3],
            gates: [first, first + 1],
            b: first + 2,
        };
        // Interleave each lattice site with its own two stores u and v.
        for (slot, &tip) in inputs.iter().enumerate() {
            let i = 3 * slot;
            net.link(i, i + 1, 1.);
            net.link(i + 1, i + 2, 1.);
            net.capacity[i + 1..=i + 2].fill(0.125);
            if let Some(s) = tip {
                assert!((0. ..=1.).contains(&s));
                net.sink[i + 2] = 1. / (2. - s);
            }
            for stride in [1, n, n * n] {
                if (slot / stride) % n + 1 < n {
                    net.link(i, i + 3 * stride, 0.125);
                }
            }
        }
        net.link(0, 3 * cube, 0.125);
        for (side, gate) in net.gates.into_iter().enumerate() {
            net.link(3 * side * cube, gate, 1.);
            net.link(gate, net.b, 1.);
            net.capacity[gate] = thresholds[side];
        }
        net.sink[first..].fill(1.);
        net
    }
}

#[derive(Default)]
struct Checks {
    max_relative_drift: f64,
    max_residual: f64,
    min_gate_gap: Option<f64>,
}

/// Input index is side*n³ + x + n*(y + n*z). None reflects, Some(s) adds
/// a tip sink 1/(2-s). Return gate capture ticks (13 if still open), the
/// cumulative B curve and both gate curves, including tick zero.
/// This is a floating reference. A near tie needs separate exact checking.
pub fn reference(
    n: usize,
    thresholds: [f64; 2],
    inputs: &[Option<f64>],
) -> ([usize; 2], Vec<f64>, [Vec<f64>; 2]) {
    simulate(n, thresholds, inputs, &mut Checks::default())
}

fn simulate(
    n: usize,
    thresholds: [f64; 2],
    inputs: &[Option<f64>],
    checks: &mut Checks,
) -> ([usize; 2], Vec<f64>, [Vec<f64>; 2]) {
    let (gates, b, curves, _) = run(n, thresholds, inputs, checks, &|_| false, None, None);
    (gates, b, curves)
}

pub type Report = ([usize; 2], Vec<f64>, [Vec<f64>; 2], [usize; 2]);
/// Optional persistent phase and two physically absorbing root stores.
/// Trap times after disconnection remain available in this full system.
pub fn replay(
    n: usize,
    thresholds: [f64; 2],
    inputs: &[Option<f64>],
    persistent: &dyn Fn(usize) -> bool,
    traps: Option<[f64; 2]>,
) -> Report {
    run(
        n,
        thresholds,
        inputs,
        &mut Checks::default(),
        persistent,
        traps,
        None,
    )
}

/// Rebuild moving channel heights from cumulative deposited volume.
pub fn moving(n: usize, thresholds: [f64; 2], inputs: &[Option<f64>]) -> (Report, Vec<usize>) {
    let mut seals = vec![TICKS + 1; inputs.len()];
    let r = run(
        n,
        thresholds,
        inputs,
        &mut Checks::default(),
        &|_| true,
        None,
        Some(&mut seals),
    );
    (r, seals)
}

fn run(
    n: usize,
    thresholds: [f64; 2],
    inputs: &[Option<f64>],
    checks: &mut Checks,
    persistent: &dyn Fn(usize) -> bool,
    traps: Option<[f64; 2]>,
    mut fronts: Option<&mut [usize]>,
) -> Report {
    let mut net = Network::new(n, thresholds, inputs);
    let roots = [1, 3 * n.pow(3) + 1];
    for i in 0..inputs.len() {
        if persistent(i) {
            net.capacity[3 * i + 1..=3 * i + 2].fill(f64::INFINITY);
        }
    }
    if let Some(h) = traps {
        for (row, level) in roots.into_iter().zip(h) {
            net.sink[row] = 1.;
            net.capacity[row] = level;
            net.capacity[row + 1] = f64::INFINITY;
        }
    }
    let size = net.edges.len();
    let initial = 1.25 * size as f64;
    let mut p = 0.25;
    let mut c = vec![1.; size];
    let mut load = vec![0.; size];
    let mut dose = vec![0.; size];
    let mut trapped = vec![0.; size];
    let mut closed = vec![TICKS + 1; size];
    let mut b = vec![0.; TICKS + 1];
    let mut gates = [vec![0.; TICKS + 1], vec![0.; TICKS + 1]];

    // A frozen neighbor replaces a link by an equally strong sink. The
    // diagonal stays fixed and its mobile entry becomes exactly zero.
    let mut cumulative = vec![0.; if fronts.is_some() { inputs.len() } else { 0 }];
    let mut absorber = vec![0.; cumulative.len()];
    let mut diagonal: Vec<f64> = net
        .edges
        .iter()
        .zip(&net.sink)
        .map(|(row, &k)| 1. + k + row.iter().map(|&(_, g)| g).sum::<f64>())
        .collect();
    for t in 1..=TICKS {
        if fronts.is_some() {
            for (j, x) in inputs.iter().enumerate() {
                if let Some(x) = x {
                    let v = 3 * j + 2;
                    let conductance = ((1. + x) * 0.5 - cumulative[j]).max(0.);
                    net.sink[v] = 1. + conductance;
                    diagonal[v] = 2. + net.sink[v];
                }
            }
        }
        // Uniform precursor solves its implicit balance on every component.
        p /= 1.125;
        for (rhs, &old) in load.iter_mut().zip(&c) {
            *rhs = old + p / 8.;
        }
        // Reverse Gauss-Seidel on the unreduced mobile rows, followed by
        // a fresh residual using a single simultaneous candidate field.
        let rhs =
            |i: usize, x: &[f64]| net.edges[i].iter().fold(load[i], |r, &(j, g)| r + g * x[j]);
        let mut change = f64::INFINITY;
        for _ in 0..256 {
            change = 0.;
            for i in (0..size).rev() {
                if closed[i] > t {
                    let next = rhs(i, &c) / diagonal[i];
                    change = change.max((next - c[i]).abs());
                    c[i] = next;
                }
            }
            if change < 2e-15 {
                break;
            }
        }
        assert!(change < 2e-15, "iteration stalled on tick {t}");
        for i in 0..size {
            if closed[i] < t {
                continue;
            }
            let residual = (diagonal[i] * c[i] - rhs(i, &c)).abs();
            checks.max_residual = checks.max_residual.max(residual);
            assert!(residual < 2e-14 && (0. ..=1.25).contains(&c[i]));
            let k = net.edges[i]
                .iter()
                .filter(|&&(j, _)| closed[j] < t)
                .fold(net.sink[i], |sum, &(_, g)| sum + g);
            dose[i] += k * c[i];
            if net.gates.contains(&i) {
                let gap = (dose[i] - net.capacity[i]).abs();
                checks.min_gate_gap = Some(checks.min_gate_gap.unwrap_or(gap).min(gap));
            }
            // A same-tick capture cannot affect another site's contact count.
            if dose[i] >= net.capacity[i] {
                closed[i] = t;
                trapped[i] = c[i] + p;
            }
        }
        if let Some(times) = fronts.as_deref_mut() {
            for (j, x) in inputs.iter().enumerate() {
                if let Some(x) = x {
                    let capacity = (1. + x) * 0.5;
                    let v = 3 * j + 2;
                    let old = cumulative[j];
                    absorber[j] += (capacity - old).max(0.) * c[v];
                    cumulative[j] += c[v];
                    assert!((dose[v] - cumulative[j] - absorber[j]).abs() < 2e-14);
                    let swept = cumulative[j].min(capacity) - old.min(capacity);
                    let surplus = (old + c[v] - capacity).max(0.) - (old - capacity).max(0.);
                    assert!(swept >= 0. && surplus >= 0. && (swept + surplus - c[v]).abs() < 2e-14);
                    if cumulative[j] >= capacity && times[j] > t {
                        times[j] = t;
                    }
                }
            }
        }
        // Retain overshoot, trapped solution, and every live inventory even
        // after a cut. Compensated summation keeps the check useful at large n.
        let (mut total, mut correction) = (0., 0.);
        for i in 0..size {
            if closed[i] == t {
                c[i] = 0.;
            }
            let mobile = if closed[i] > t { c[i] + p } else { 0. };
            let term = dose[i] + trapped[i] + mobile - correction;
            let next = total + term;
            correction = (next - total) - term;
            total = next;
        }
        let drift = (total - initial).abs() / initial;
        checks.max_relative_drift = checks.max_relative_drift.max(drift);
        assert!(drift < 5e-13, "inventory drift {drift} on tick {t}");
        b[t] = if traps.is_some() {
            b[t - 1] + c[net.b]
        } else {
            dose[net.b]
        };
        for (curve, i) in gates.iter_mut().zip(net.gates) {
            curve[t] = dose[i];
        }
    }
    for (slot, tip) in inputs.iter().enumerate() {
        let u = 3 * slot + 1;
        if traps.is_some() && roots.contains(&u) {
            continue;
        }
        let expected = if tip.is_some() && !persistent(slot) {
            [2, 1]
        } else {
            [13, 13]
        };
        assert_eq!([closed[u], closed[u + 1]], expected);
    }
    (
        net.gates.map(|i| closed[i]),
        b,
        gates,
        roots.map(|i| closed[i]),
    )
}

#[allow(dead_code)] // Also imported as a module by integration tests.
fn main() {
    for bits in [[0, 0], [0, 1], [1, 0], [1, 1]] {
        let inputs = bits.map(|bit| (bit == 1).then_some(1.));
        let (times, b, _) = reference(1, DEFAULT_GATES, &inputs);
        println!(
            "{bits:?}  gates {times:?}  cut {}  B(12) {:.12}",
            times[0].max(times[1]),
            b[TICKS]
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn near(a: f64, b: f64) {
        assert!((a - b).abs() < 2e-13, "{a} vs {b}");
    }

    // Independent site order: F1 F2 G1 G2 B u1 u2 v1 v2. Each witness
    // contains the full pre-capture concentration vector over one common
    // denominator. Verify it by exact substitution, including every event.
    fn witness(bits: [i128; 2], expected: [usize; 2], rows: &[(i128, [i128; 9])]) -> f64 {
        let tips = bits.map(|bit| (bit == 1).then_some(1.));
        let (ticks, b, gates) = reference(1, DEFAULT_GATES, &tips);
        let edges = [
            (0, 1, 1),
            (0, 2, 8),
            (1, 3, 8),
            (2, 4, 8),
            (3, 4, 8),
            (0, 5, 8),
            (1, 6, 8),
            (5, 7, 8),
            (6, 8, 8),
        ];
        let fixed = [0, 0, 1, 1, 1, 0, 0, bits[0], bits[1]];
        let mut times = [13; 9];
        let mut dose = [0; 9];
        let (mut last, mut denominator) = ([1; 9], 1);
        for (index, &(d, x)) in rows.iter().enumerate() {
            let t = index + 1;
            let (num, den) = [(1, 36), (2, 81), (16, 729)][index];
            assert_eq!(d % denominator, 0);
            assert_eq!(d % den, 0);
            let scale = d / denominator;
            for i in 0..9 {
                dose[i] *= scale;
                if times[i] < t {
                    assert_eq!(x[i], 0);
                    continue;
                }
                let mut balance = 8 * (1 + fixed[i]) * x[i];
                let mut uptake = fixed[i];
                for (a, b, weight) in edges {
                    if a == i || b == i {
                        let j = if a == i { b } else { a };
                        balance += weight * (x[i] - x[j]);
                        if times[j] < t {
                            assert_eq!(weight, 8);
                            uptake += 1;
                        }
                    }
                }
                assert_eq!(balance, 8 * (last[i] * scale + num * (d / den)));
                dose[i] += uptake * x[i];
                let threshold = match i {
                    2 => 39,
                    3 => 62,
                    5..=8 => 8,
                    _ => continue,
                };
                if dose[i] * 64 >= threshold * d {
                    times[i] = t;
                }
            }
            near(b[t], dose[4] as f64 / d as f64);
            for j in 0..2 {
                near(gates[j][t], dose[2 + j] as f64 / d as f64);
            }
            (last, denominator) = (x, d);
        }
        assert_eq!([times[2], times[3]], expected);
        assert_eq!(ticks, expected);
        for j in 0..2 {
            let pair = [times[5 + j], times[7 + j]];
            assert_eq!(pair, if bits[j] == 1 { [2, 1] } else { [13, 13] });
            assert!(gates[j][ticks[j]..]
                .iter()
                .all(|&m| m == gates[j][ticks[j]]));
        }
        // B keeps its mobile inventory at isolation. Both closed gates and
        // its original wall now absorb, and precursor continues converting.
        let cut = ticks[0].max(ticks[1]);
        assert_eq!(rows.len(), cut);
        let mut mobile = last[4];
        let mut total = dose[4];
        for (t, &measured) in b.iter().enumerate().skip(cut + 1) {
            // A factor of 9 for the next release and 4 for the mobile solve
            // is enough to keep every numerator an integer through tick 12.
            denominator *= 36;
            let divisor = 9i128.pow(t as u32);
            assert_eq!(denominator % divisor, 0);
            let release = (denominator / divisor) * (8i128.pow(t as u32) / 32);
            assert_eq!(release % 4, 0);
            mobile = 9 * mobile + release / 4;
            total = 36 * total + 3 * mobile;
            near(measured, total as f64 / denominator as f64);
        }
        total as f64 / denominator as f64
    }

    #[test]
    fn exact_nine_site_witnesses_and_isolated_tail() {
        // Cramer's rule on the nine full rows, reduced to a common
        // denominator at each tick. The checks above need no determinant code.
        #[rustfmt::skip]
        let totals = [
            witness([0, 0], [1, 2], &[
                (5832, [5069, 5069, 3589, 3589, 3293, 5624, 5624, 5809, 5809]),
                (116931600, [67967925, 84488445, 0, 47083482, 28998833, 97318060, 103926268, 108337855, 111641959]),
            ]),
            witness([0, 1], [1, 3], &[
                (26496, [22952, 21696, 16261, 15947, 14860, 25520, 21752, 26376, 16328]),
                (2946699648, [1686451872, 1637397024, 0, 1044003880, 692346769, 2440168680, 1376420072, 2723140392, 0]),
                (13743407158272, [5831336682109, 3597081402021, 0, 2573504010228, 1526061976683, 9606041859442, 0, 11304203606809, 0]),
            ]),
            witness([1, 0], [2, 2], &[
                (26496, [21696, 22952, 15947, 16261, 14860, 21752, 25520, 16328, 26376]),
                (4952420352, [2847067976, 3620378128, 1921995495, 2129995625, 1737946356, 2345019928, 4415516320, 0, 4733894608]),
            ]),
            witness([1, 1], [2, 2], &[
                (9432, [7696, 7696, 5661, 5661, 5254, 7733, 7733, 5809, 5809]),
                (2122200, [1196377, 1196377, 808897, 808897, 713086, 996234, 996234, 0, 0]),
            ]),
        ];
        assert!(totals[1] > totals[0].max(totals[3]) + 0.033);
    }

    #[test]
    fn zero_strength_parameter_still_gives_a_half_rate_tip() {
        // Exact first tick of the symmetric nine-site balance at rates
        // 1/2 and 2/3. A missing tip instead gives G1 = 3589/5832.
        for (s, gate, terminal) in [
            (0., 4625. / 7632., 2849. / 5088.),
            (0.5, 14911. / 24696., 13801. / 24696.),
        ] {
            let (_, b, gates) = reference(1, DEFAULT_GATES, &[Some(s); 2]);
            near(b[1], terminal);
            near(gates[0][1], gate);
            near(gates[1][1], gate);
        }
    }

    #[test]
    fn swapped_sides_exchange_gate_curves_and_preserve_b() {
        let mut tips: Vec<_> = (0..54)
            .map(|i| (i % 4 != 0).then_some(((17 * i) % 31) as f64 / 30.))
            .collect();
        tips[0] = Some(0.);
        let (ticks, b, gates) = reference(3, [f64::INFINITY, 0.125], &tips);
        tips.rotate_left(27);
        let (other, b2, g2) = reference(3, [0.125, f64::INFINITY], &tips);
        assert_eq!(ticks, [13, 1]);
        assert_eq!(other, [1, 13]);
        for t in 0..=TICKS {
            near(b[t], b2[t]);
            near(gates[0][t], g2[1][t]);
            near(gates[1][t], g2[0][t]);
        }
        let (none, _, _) = reference(1, [10.; 2], &[None; 2]);
        assert_eq!(none, [13, 13]);
    }

    #[test]
    #[ignore = "all 65,536 binary geometries at n=2"]
    fn binary_census() {
        let threads = std::thread::available_parallelism().map_or(1, |n| n.get().min(4));
        let workers: Vec<_> = (0..threads)
            .map(|worker| {
                std::thread::spawn(move || {
                    let mut counts = BTreeMap::new();
                    let mut checks = Checks::default();
                    for mask in (worker..65536).step_by(threads) {
                        let tips: [_; 16] =
                            std::array::from_fn(|i| (mask & (1 << i) != 0).then_some(1.));
                        let (ticks, b, gates) = simulate(2, DEFAULT_GATES, &tips, &mut checks);
                        for curve in [&b, &gates[0], &gates[1]] {
                            assert_eq!(curve[0], 0.);
                            assert!(curve.windows(2).all(|pair| pair[0] <= pair[1]));
                        }
                        for j in 0..2 {
                            let hit = gates[j].iter().position(|&v| v >= DEFAULT_GATES[j]);
                            assert_eq!(ticks[j], hit.unwrap_or(13));
                        }
                        *counts.entry(ticks).or_insert(0usize) += 1;
                    }
                    (counts, checks)
                })
            })
            .collect();
        let mut hist = BTreeMap::new();
        let (mut drift, mut residual, mut gap) = (0f64, 0f64, f64::INFINITY);
        for worker in workers {
            let (counts, checks) = worker.join().unwrap();
            for (pair, count) in counts {
                *hist.entry(pair).or_insert(0usize) += count;
            }
            drift = drift.max(checks.max_relative_drift);
            residual = residual.max(checks.max_residual);
            gap = gap.min(checks.min_gate_gap.unwrap());
        }
        let mut cuts = BTreeMap::new();
        for (&[left, right], &count) in &hist {
            *cuts.entry(left.max(right)).or_insert(0usize) += count;
        }
        println!("gate ticks {hist:?}, cuts {cuts:?}");
        println!(
            "max relative drift {drift:e}, max residual {residual:e}, min active gate gap {gap:e}"
        );
        assert_eq!(hist, BTreeMap::from([([1, 2], 32806), ([2, 2], 32730)]));
        assert_eq!(cuts, BTreeMap::from([(2, 65536)]));
        assert!(gap > 2e-6);
    }
}
