//! Independent reference on the *uneliminated* 3D six-neighbor cell graph.
use causal_matter::certificate::Range;
use causal_matter::spatial::{
    critical_cut, observe, observe_gate, required, slots, Erosion, Refusal, Slot, MAX_SIDE,
};
use std::collections::{BTreeMap, BTreeSet};

type Point = [i32; 3];
const TERMINAL: Point = [-2, 0, 0];
const GATE: Point = [-1, 0, 0];

struct Full {
    id: BTreeMap<Point, usize>,
    edges: Vec<Vec<usize>>,
    initial: Vec<f64>,
    capacity: Vec<f64>,
    sides: Vec<(usize, usize)>,
    missing: usize,
}

#[derive(Debug)]
struct Truth {
    gate: f64,
    cut: usize,
    curve: Vec<f64>,
    first: usize,
    second: usize,
}

impl Full {
    fn new(n: usize, read: impl Fn(Slot) -> bool) -> Self {
        let mut points = BTreeSet::from([TERMINAL, GATE]);
        let mut seeds = BTreeSet::from([[-2, -1, 0], [-1, -1, 0]]);
        let mut active = vec![];
        let mut missing = 0;
        for x in 0..=n {
            for y in 0..=n {
                for z in 0..=n {
                    let u = [x, y, z];
                    let j = u.map(|c| 4 * c as i32);
                    points.insert(j);
                    for axis in 0..3 {
                        if u[axis] < n {
                            for k in 1..=3 {
                                let mut v = j;
                                v[axis] += k;
                                points.insert(v);
                            }
                        }
                    }
                    if x < n {
                        let mid = [j[0] + 2, j[1], j[2]];
                        seeds.insert([mid[0], j[1] + 2, j[2]]);
                        if read(u) {
                            let leaf = [mid[0], j[1] + 1, j[2]];
                            points.insert(leaf);
                            active.push((leaf, mid));
                        } else {
                            missing += 1;
                        }
                    }
                }
            }
        }
        // IDs are assigned by sorted Cartesian coordinates, independent of
        // both graph traversal order and the local production solver.
        let id: BTreeMap<_, _> = points
            .into_iter()
            .enumerate()
            .map(|(i, p)| (p, i))
            .collect();
        let mut edges = vec![vec![]; id.len()];
        let mut initial = vec![1.; id.len()];
        let mut capacity = vec![0.125; id.len()];
        capacity[id[&TERMINAL]] = 10.;
        for (&p, &i) in &id {
            for a in 0..3 {
                for offset in [-1, 1] {
                    let mut q = p;
                    q[a] += offset;
                    if let Some(&j) = id.get(&q) {
                        edges[i].push(j);
                    } else if seeds.contains(&q) {
                        edges[i].push(id.len());
                    }
                }
            }
        }
        let sides = active
            .into_iter()
            .map(|(p, mid)| {
                initial[id[&p]] = 0.;
                capacity[id[&p]] = 0.05;
                (id[&p], id[&mid])
            })
            .collect();
        Self {
            id,
            edges,
            initial,
            capacity,
            sides,
            missing,
        }
    }

    fn run(&self, horizon: usize, gate_threshold: f64) -> Truth {
        let len = self.id.len();
        let (gate, terminal) = (self.id[&GATE], self.id[&TERMINAL]);
        let mut capacity = self.capacity.clone();
        capacity[gate] = gate_threshold;
        let mut c = self.initial.clone();
        let mut m = vec![0.; len];
        let mut live = vec![true; len + 1];
        live[len] = false; // constant seed index
        let mut p = 0.25;
        let mut trapped = 0.;
        let initial = c.iter().sum::<f64>() + 0.25 * (len + self.missing) as f64;
        let mut out = Truth {
            gate: 0.,
            cut: horizon + 1,
            curve: vec![0.],
            first: 0,
            second: 0,
        };
        for t in 1..=horizon {
            p /= 1.125; // uniform release with no precursor sink
            let old = c.clone();
            let mut converged = false;
            for _ in 0..512 {
                let mut change = 0f64;
                for (i, nb) in self.edges.iter().enumerate().rev() {
                    if live[i] {
                        let incoming: f64 = nb.iter().filter(|&&j| live[j]).map(|&j| c[j]).sum();
                        let v = (old[i] + 0.125 * p + incoming) / (1 + nb.len()) as f64;
                        change = change.max((v - c[i]).abs());
                        c[i] = v;
                    }
                }
                if change < 1e-14 {
                    converged = true;
                    break;
                }
            }
            assert!(converged);
            // Each comparison uses the same pre-capture mask.
            let mut new = vec![];
            for (i, nb) in self.edges.iter().enumerate() {
                if live[i] {
                    let contacts = nb.iter().filter(|&&j| !live[j]).count();
                    m[i] += contacts as f64 * c[i];
                    if m[i] >= capacity[i] {
                        new.push(i);
                    }
                }
            }
            for &i in &new {
                live[i] = false;
                trapped += p + c[i];
            }
            if t == 1 {
                out.gate = m[gate];
                out.first = new.len();
                for &(leaf, mid) in &self.sides {
                    assert!(!live[leaf] && live[mid]);
                }
            }
            if t == 2 {
                out.second = new.len();
                for &(_, mid) in &self.sides {
                    assert!(!live[mid]);
                }
            }
            assert!(live[terminal]);
            if !live[gate] {
                out.cut = out.cut.min(t);
            }
            let remaining: f64 = (0..len).filter(|&i| live[i]).map(|i| p + c[i]).sum();
            let stored = trapped + m.iter().sum::<f64>() + remaining + self.missing as f64 * 0.25;
            assert!((initial - stored).abs() <= 2e-11 * initial);
            out.curve.push(m[terminal]);
        }
        out
    }
}

// Exact check at n=1. Compute Cramer's determinants modulo four primes,
// then reconstruct their nonnegative integers by the Chinese remainder
// theorem. With at most 50 fluid sites, det(A) <= 5*4^49 by Hadamard.
// Both replacement determinants are below 36 det(A). Their complete
// product modulus exceeds 2^117, with all intermediates fitting u128.
fn inv(a: u64, p: u64) -> u64 {
    let (mut base, mut exponent, mut out) = (a, p - 2, 1);
    while exponent != 0 {
        if exponent & 1 == 1 {
            out = (out * base) % p;
        }
        base = (base * base) % p;
        exponent >>= 1;
    }
    assert_eq!((out * a) % p, 1);
    out
}

fn det(w: &Full, replace: Option<usize>) -> u128 {
    let size = w.id.len();
    assert!(size <= 50);
    let (mut integer, mut modulus) = (0u128, 1u128);
    for p in [1_000_000_007u64, 1_000_000_009, 998_244_353, 469_762_049] {
        let mut a = vec![vec![0u64; size]; size];
        for (i, row) in a.iter_mut().enumerate() {
            row[i] = (1 + w.edges[i].len()) as u64;
            for &j in &w.edges[i] {
                if j < size {
                    row[j] = p - 1;
                }
            }
            if let Some(j) = replace {
                row[j] = if w.initial[i] == 1. { 37 } else { 1 };
            }
        }
        let mut d = 1;
        for i in 0..size {
            let Some(s) = (i..size).find(|&s| a[s][i] != 0) else {
                d = 0;
                break;
            };
            if s != i {
                a.swap(i, s);
                d = p - d;
            }
            d = d * a[i][i] % p;
            let reciprocal = inv(a[i][i], p);
            let (head, rest) = a.split_at_mut(i + 1);
            for row in rest {
                let r = row[i] * reciprocal % p;
                if r != 0 {
                    for j in i..size {
                        row[j] = (row[j] + p - (r * head[i][j]) % p) % p;
                    }
                }
            }
        }
        let difference = (d + p - (integer % p as u128) as u64) % p;
        let k = difference * inv((modulus % p as u128) as u64, p) % p;
        integer += k as u128 * modulus;
        modulus *= p as u128;
    }
    assert!(integer < 1 << 107);
    integer
}

// Integer comparison to adjacent binary64 values on [1/2,1).
fn exact_interval(numerator: u128, denominator: u128) -> Range {
    assert!(numerator < denominator && 2 * numerator >= denominator);
    let (mut rem, mut ticks) = (numerator, 0u64);
    for _ in 0..53 {
        rem *= 2;
        ticks *= 2;
        if rem >= denominator {
            ticks += 1;
            rem -= denominator;
        }
    }
    let lo = ticks as f64 / (1u64 << 53) as f64;
    Range {
        lo,
        hi: if rem == 0 { lo } else { lo.next_up() },
    }
}

fn direct(n: usize, open: impl Fn(Slot) -> bool + Copy, widths: &[f64]) -> Truth {
    let truth = Full::new(n, open).run(16, 0.125);
    for &width in widths {
        let mut seen = BTreeSet::new();
        let receipt = observe(n, 16, width, |u| {
            assert!(u[0] < n && u[1] <= n && u[2] <= n && seen.insert(u));
            open(u)
        })
        .unwrap();
        assert_eq!(receipt.queries, seen.len() as u64);
        assert!(required(n, width) <= receipt.queries && receipt.queries <= slots(n));
        assert_eq!(receipt.cut, truth.cut);
        assert!(receipt.width() <= width);
        assert_eq!(receipt.mass.len(), truth.curve.len());
        for (r, &x) in receipt.mass.iter().zip(&truth.curve) {
            assert!(r.lo - 1e-12 <= x && x <= r.hi + 1e-12, "{r:?} {x}");
        }
        assert!(receipt.gate.lo - 1e-12 <= truth.gate && truth.gate <= receipt.gate.hi + 1e-12);
    }
    truth
}

#[test]
fn all_four_bits_exact_first_tick_and_actual_critical_cut() {
    let empty = Full::new(1, |_| false);
    let cap = empty.run(2, 0.125).gate - 0.0005 / 129f64.powi(2);
    for mask in 0..16 {
        let open = |[_, y, z]: Slot| mask & (1 << (y + 2 * z)) != 0;
        let truth = direct(1, open, &[0.2, 0.001, 1e-10]);
        let w = Full::new(1, open);
        let p = observe(1, 16, 1e-10, open).unwrap();
        let denominator = 36 * det(&w, None);
        for (point, got) in [(TERMINAL, p.mass[1]), (GATE, p.gate)] {
            let r = exact_interval(det(&w, Some(w.id[&point])), denominator);
            assert!(got.lo <= r.lo && got.hi >= r.hi, "{got:?} {r:?}");
        }
        assert_eq!(truth.first, w.sides.len() + 1);
        assert!(truth.second >= w.sides.len());
        let (t, calls) = critical_cut(1, open);
        assert_eq!(w.run(16, cap).cut, t);
        if mask == 0 {
            assert_eq!(calls, 4);
        }
    }
}

#[test]
fn all_singleton_flips_strictly_affect_downstream_inventory() {
    let base = direct(2, |_| false, &[1e-6]);
    for x in 0..2 {
        for y in 0..=2 {
            for z in 0..=2 {
                let u = [x, y, z];
                let changed = direct(2, |q| q == u, &[1e-3, 1e-7]);
                let delta = base.curve[1] - changed.curve[1];
                let lower = 0.001 / 129f64.powi((x + y + z) as i32);
                assert!(
                    delta >= lower && base.curve[16] - changed.curve[16] > delta,
                    "{u:?} {delta} {lower}"
                );
            }
        }
    }
}

fn hidden(seed: u64, u: Slot) -> bool {
    let mut v = seed;
    for x in u {
        v = (v ^ (x as u64)).wrapping_mul(0x9e37_79b9_7f4a_7c15);
        v ^= v >> 27;
    }
    v.rotate_left(21) >> 63 != 0
}

#[test]
fn fresh_direct_ensemble() {
    for n in [3, 5, 8] {
        for seed in 0x5a7100..=0x5a711f {
            direct(n, |u| hidden(seed, u), &[0.1, 1e-3, 1e-5, 1e-7]);
        }
    }
}

#[test]
fn transcript_blindness_and_large_geometric_extent() {
    let mut asked = BTreeSet::new();
    let a = observe(MAX_SIDE, 16, 1e-7, |u| {
        assert!(asked.insert(u));
        false
    })
    .unwrap();
    let b = observe(MAX_SIDE, 16, 1e-7, |u| !asked.contains(&u)).unwrap();
    assert_eq!(a.queries, b.queries);
    assert!(a.queries < 100 && a.updates < 1000);
    for (x, y) in a.mass.iter().zip(&b.mass) {
        assert_eq!(x.lo.to_bits(), y.lo.to_bits());
        assert_eq!(x.hi.to_bits(), y.hi.to_bits());
    }
    assert_eq!(required(MAX_SIDE, 1e-7), 4);
    assert_eq!(
        observe(MAX_SIDE, 16, 1., |_| panic!("peek"))
            .unwrap()
            .queries,
        0
    );
    assert_eq!(
        observe(3, 1, 1e-25, |_| panic!("peek")).unwrap_err(),
        Refusal::BelowResolution
    );
    assert!(matches!(
        observe(3, 1000, 1e-15, |_| false),
        Err(Refusal::InsufficientPrecision { .. })
    ));
}

#[test]
fn erosion_requires_all_intermediate_margins() {
    let rule = Erosion {
        theta: 0.5,
        precursor: 1.,
        mobile: 2.,
        capture: 1.,
        release: 0.25,
    };
    let r = rule.check(8, &[0.3, 0.01, 0.5]);
    assert_eq!(r.radius, 48);
    assert_eq!(r.unresolved, Some(2));
    assert!(r.dose_error >= 6. * 3.25 / 256.);
    assert!(r.dose_error < 6. * 3.25 / 256. + 1e-14);
    assert_eq!(rule.check(12, &[0.3, 0.01, 0.5]).unresolved, None);
}

fn check_gate(n: usize, w: &Full, open: impl Fn(Slot) -> bool, cap: f64, width: f64) -> usize {
    let truth = w.run(16, cap);
    let mut seen = BTreeSet::new();
    let p = observe_gate(n, 16, width, cap, |u| {
        assert!(seen.insert(u));
        open(u)
    })
    .unwrap();
    assert_eq!(p.cut, truth.cut);
    assert!(p.width() <= width && p.queries == seen.len() as u64);
    assert_eq!(p.mass.len(), truth.curve.len());
    for (r, &x) in p.mass.iter().zip(&truth.curve) {
        assert!(r.lo - 1e-12 <= x && x <= r.hi + 1e-12, "{r:?} {x}");
    }
    p.cut
}

#[test]
fn gate_margin_fresh_ensemble() {
    let mut counts = [0; 2];
    for n in [3, 5, 8] {
        for seed in 0x5a7200..=0x5a721f {
            let bit = |u| hidden(seed, u);
            let w = Full::new(n, bit);
            let gate = w.run(1, 0.125).gate;
            for (delta, width) in [(1e-8, 1e-7), (1e-4, 1e-3)] {
                for sign in [-1., 1.] {
                    let t = check_gate(n, &w, bit, gate + sign * delta, width);
                    assert_eq!(t, if sign > 0. { 2 } else { 1 });
                    counts[t - 1] += 1;
                }
            }
        }
    }
    assert_eq!(counts, [192, 192]);
}

// Independent fixed-point arithmetic at 100 fractional bits for the
// entire small moving graph. Both exact trajectories and the exact
// capacities are enclosed without relying on any binary64 solve.
const SCALE: u128 = 1 << 100;
fn binary(x: f64) -> u128 {
    assert!((0. ..32.).contains(&x));
    let z = x * SCALE as f64;
    assert_eq!(z.fract(), 0.);
    z as u128
}

fn integer_witness(w: &Full, cap: f64, expected: usize) -> Vec<[u128; 2]> {
    let n = w.id.len();
    let mut active = vec![true; n + 1];
    active[n] = false;
    let (gate, terminal) = (w.id[&GATE], w.id[&TERMINAL]);
    let mut c: Vec<_> = w.initial.iter().map(|&x| [binary(x); 2]).collect();
    let mut m = vec![[0u128; 2]; n];
    let mut p = [SCALE / 4; 2];
    let mut curve = vec![[0, 0]];
    for t in 1..=16 {
        p = [8 * p[0] / 9, (8 * p[1]).div_ceil(9)];
        let old = c.clone();
        c.fill([0, 2 * SCALE]);
        for _ in 0..512 {
            let mut changed = false;
            for (i, neighbors) in w.edges.iter().enumerate() {
                if !active[i] {
                    continue;
                }
                let d = (1 + neighbors.len()) as u128;
                let mut bounds = [old[i][0] + p[0] / 8, old[i][1] + p[1].div_ceil(8)];
                for &j in neighbors {
                    if active[j] {
                        bounds[0] += c[j][0];
                        bounds[1] += c[j][1];
                    }
                }
                let update = [bounds[0] / d, bounds[1].div_ceil(d)];
                changed |= update != c[i];
                c[i] = update;
            }
            if !changed {
                break;
            }
        }
        let mut captured = vec![];
        for (i, neighbors) in w.edges.iter().enumerate() {
            if !active[i] {
                continue;
            }
            let k = neighbors.iter().filter(|&&j| !active[j]).count() as u128;
            m[i] = [m[i][0] + k * c[i][0], m[i][1] + k * c[i][1]];
            let (factor, threshold) = if i == gate {
                (1, binary(cap))
            } else if w.initial[i] == 0. {
                (20, SCALE)
            } else {
                (1, binary(w.capacity[i]))
            };
            if factor * m[i][0] >= threshold {
                captured.push(i);
            } else {
                assert!(factor * m[i][1] < threshold, "unresolved exact comparison");
            }
        }
        for i in captured {
            active[i] = false;
        }
        assert_eq!(active[gate], t < expected);
        assert!(active[terminal]);
        curve.push(m[terminal]);
    }
    curve
}

#[test]
fn integer_enclosure_all_little_worlds_both_gate_laws() {
    let w = Full::new(1, |_| false);
    let empty_gate = exact_interval(det(&w, Some(w.id[&GATE])), 36 * det(&w, None));
    let near = empty_gate.lo - 0.0005 / 129f64.powi(2);
    for mask in 0..16 {
        let open = |[_, y, z]: Slot| mask & (1 << (y + 2 * z)) != 0;
        let w = Full::new(1, open);
        for cap in [0.125, near] {
            let t = if cap == 0.125 || mask == 0 { 1 } else { 2 };
            assert_eq!(check_gate(1, &w, open, cap, 1e-7), t);
            let p = observe_gate(1, 16, 1e-11, cap, open).unwrap();
            let truth = integer_witness(&w, cap, t);
            assert_eq!(t, p.cut);
            for (r, [lo, hi]) in p.mass.iter().zip(truth) {
                assert!(binary(r.lo) <= lo && binary(r.hi) >= hi, "{r:?} {lo} {hi}");
            }
        }
    }
    for cap in [empty_gate.lo, empty_gate.hi] {
        assert!(matches!(
            observe_gate(1, 16, 1e-4, cap, |_| false),
            Err(Refusal::GateAmbiguous { queries: 4, .. })
        ));
    }
}

#[test]
fn all_partial_assignments_have_attainable_joint_witnesses() {
    let worlds: Vec<_> = (0..16)
        .map(|mask| Full::new(1, |[_, y, z]| mask & (1 << (y + 2 * z)) != 0))
        .collect();
    let threshold = (worlds[0].run(1, 0.125).gate + worlds[15].run(1, 0.125).gate) * 0.5;
    let values: Vec<_> = worlds.iter().map(|w| w.run(16, threshold)).collect();
    let mut counts = [0; 3];
    for assignment in 0..81 {
        let mut low = 0usize;
        let mut high = 0usize;
        for j in 0..4 {
            let trit = (assignment / 3usize.pow(j)) % 3;
            if trit == 1 {
                low |= 1 << j;
            }
            if trit != 0 {
                high |= 1 << j;
            }
        }
        let (a, b) = (&values[low], &values[high]);
        if a.cut != b.cut {
            assert!(a.cut < b.cut);
            counts[0] += 1;
            continue;
        }
        counts[a.cut] += 1;
        let final_gap = a.curve[16] - b.curve[16];
        for (mask, v) in values.iter().enumerate() {
            if mask & low == low && mask | high == high {
                assert_eq!(v.cut, a.cut);
                for t in 1..=16 {
                    assert!(b.curve[t] - 1e-12 <= v.curve[t] && v.curve[t] <= a.curve[t] + 1e-12);
                    assert!(a.curve[t] - b.curve[t] <= final_gap + 1e-12);
                }
            }
        }
    }
    assert!(counts.into_iter().all(|x| x > 0));
}
