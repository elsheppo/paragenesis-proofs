//! Conservative polynomial transport for schedules proven to leave m = 0.
//! See HEAT_SKIP.md for the guard, operator bound and work accounting.
use causal_matter::mineral::{Model, Pulse, Water, BATH_VOLUME, PATCHES};

const K: f64 = 0.0225;
const BUDGET: f64 = 0.008;
type Field = [f64; 3];

fn water(w: Water) -> Field {
    [w.a, w.b, w.t]
}

enum Route {
    Linear,
    Prefix([f64; 2]),
}

// Every linear inequality on (a,b) propagates by convex averaging.
// r*a + b/r <= 0.3 implies a*b <= K. Intersect the allowable r intervals
// of all fresh baths. A small margin keeps borderline decisions conservative.
fn guard(n: usize, pulses: &[Pulse]) -> Option<Route> {
    let (mut a, mut b) = (0.0_f64, 0.0_f64);
    let (mut low, mut high) = (0.0_f64, f64::INFINITY);
    let mut reach = 0.0;
    let q = 0.3 - 1e-12;
    for pulse in pulses {
        let mut axes = [false; 3];
        for (p, bath) in pulse.baths.iter().enumerate() {
            let Some(w) = bath else { continue };
            axes[p / 8] = true;
            a = a.max(w.a);
            b = b.max(w.b);
            let discriminant = q * q - 4.0 * w.a * w.b;
            if discriminant < 0.0 {
                low = f64::INFINITY;
                high = 0.0;
            } else {
                let s = q + discriminant.sqrt();
                low = low.max(2.0 * w.b / s);
                if w.a > 0.0 {
                    high = high.min(s / (2.0 * w.a));
                }
            }
        }
        // Even with the largest possible film conductance, a cell can
        // receive bath contributions on at most one side of each axis.
        let sides = axes.into_iter().filter(|&active| active).count();
        reach += pulse.duration * sides as f64 * n as f64 / (0.125 + 0.5 / n as f64);
    }
    if (a <= 0.15 && b <= 0.15) || low <= high || reach.min(1.0).powi(2) * a * b < K - 1e-12 {
        return Some(Route::Linear);
    }
    // Try a short exact prefix only for one moderately supersaturated
    // exposure. This is an eligibility heuristic, never a certificate.
    if pulses.len() == 1 && a * b <= 2.0 * K {
        let scale = ((K - 1e-12) / (a * b)).sqrt();
        return Some(Route::Prefix([a * scale, b * scale]));
    }
    None
}

// One-sided binomial probabilities at nonnegative displacements j of a
// k-step symmetric walk. Fold the omitted mass into T0. Tail probability
// <= 2 p_j r/(1-r), since all further ratios are <= r=(k-j)/(k+j+2).
fn polynomial(k: usize, tolerance: f64) -> (Vec<f64>, f64) {
    let mut p = 1.0;
    for s in 1..=k.div_ceil(2) {
        p *= 1.0 - 0.5 / s as f64;
    }
    let mut weights = vec![1.0];
    let mut j = k % 2;
    loop {
        if j > 0 {
            weights.resize(j + 1, 0.0);
            weights[j] = 2.0 * p;
            weights[0] -= weights[j];
        }
        let tail = p * (k - j) as f64 / (j + 1) as f64;
        if tail <= tolerance {
            return (weights, tail);
        }
        p *= (k - j) as f64 / (k + j + 2) as f64;
        j += 2;
    }
}

// Positive-axis interior conductances and patch rows, before multiplying
// by the pulse timestep. Reservoir nodes follow the n³ specimen nodes.
struct Mesh {
    n: usize,
    edges: Vec<Field>,
    ports: [Vec<(usize, f64)>; PATCHES],
}

impl Mesh {
    fn new(n: usize, model: &Model) -> Self {
        let mut edges = vec![[0.0; 3]; n.pow(3)];
        let mut ports = std::array::from_fn(|_| Vec::with_capacity(n * n / 4));
        let h = 1.0 / n as f64;
        for (i, row) in edges.iter_mut().enumerate() {
            let xyz = [i % n, i / n % n, i / (n * n)];
            let d = model.diffusivity(i, 0.0);
            for (axis, stride) in [1, n, n * n].into_iter().enumerate() {
                let coord = xyz[axis];
                if coord + 1 < n {
                    let e = model.diffusivity(i + stride, 0.0);
                    row[axis] = (2.0 * d * e / (d + e)) / (h * h);
                }
                if coord == 0 || coord + 1 == n {
                    let [u, v] = [[1, 2], [0, 2], [0, 1]][axis];
                    let patch = 8 * axis
                        + 4 * usize::from(coord != 0)
                        + xyz[u] / (n / 2)
                        + 2 * (xyz[v] / (n / 2));
                    ports[patch].push((i, 1.0 / (h * (0.125 + 0.5 * h / d))));
                }
            }
        }
        Self { n, edges, ports }
    }

    // With previous = T_{j-1}x and current = T_j x compute
    // 2 P current - previous in-place. Plain mode just computes P current.
    fn apply(&self, current: &[Field], previous: &mut [Field], pulse: &Pulse, dt: f64, cheb: bool) {
        let dt = if cheb {
            for (old, x) in previous.iter_mut().zip(current) {
                for s in 0..3 {
                    old[s] = 2.0 * x[s] - old[s];
                }
            }
            2.0 * dt
        } else {
            previous.copy_from_slice(current);
            dt
        };
        let n = self.n;
        let mut exchange = |i: usize, j: usize, rate: f64| {
            let weight = dt * rate;
            for s in 0..3 {
                let q = weight * (current[j][s] - current[i][s]);
                previous[i][s] += q;
                previous[j][s] -= q;
            }
        };
        for z in 0..n {
            for y in 0..n {
                let start = n * (y + n * z);
                for x in 0..n {
                    let i = start + x;
                    let [a, b, c] = self.edges[i];
                    if x + 1 < n {
                        exchange(i, i + 1, a);
                    }
                    if y + 1 < n {
                        exchange(i, i + n, b);
                    }
                    if z + 1 < n {
                        exchange(i, i + n * n, c);
                    }
                }
            }
        }
        let len = self.edges.len();
        let ratio = 1.0 / (len as f64 * BATH_VOLUME);
        for (p, port) in self.ports.iter().enumerate() {
            if pulse.baths[p].is_none() {
                continue;
            }
            let bath = len + p;
            let mut sum = [0.0; 3];
            for &(i, rate) in port {
                let weight = dt * rate;
                for s in 0..3 {
                    let q = weight * (current[bath][s] - current[i][s]);
                    previous[i][s] += q;
                    sum[s] += q;
                }
            }
            for s in 0..3 {
                previous[bath][s] -= ratio * sum[s];
            }
        }
    }

    // Only cells adjacent to active ports can leave the certified rectangle
    // in a step. Once the baths also lie inside, it is invariant for P.
    fn check(&self, x: &[Field], pulse: &Pulse, cap: [f64; 2]) -> Option<bool> {
        let inside = |i: usize| x[i][0] <= cap[0] && x[i][1] <= cap[1];
        let mut ready = true;
        for (p, port) in self.ports.iter().enumerate() {
            if pulse.baths[p].is_none() {
                continue;
            }
            if !port.iter().all(|&(i, _)| inside(i)) {
                return None;
            }
            ready &= inside(self.edges.len() + p);
        }
        Some(ready)
    }
}

fn readout(pulse: &Pulse, spent: &[Field], totals: [f64; 4]) -> [f64; 76] {
    let mut row = [0.0; 76];
    for (p, bath) in pulse.baths.iter().enumerate() {
        if let Some(w) = bath {
            let fresh = water(*w);
            for s in 0..3 {
                row[3 * p + s] = fresh[s] - spent[p][s];
            }
        }
    }
    row[72..].copy_from_slice(&totals);
    row
}

fn observe(x: &[Field], pulse: &Pulse, len: usize) -> [f64; 76] {
    let mut totals = [0.0; 4];
    for v in &x[..len] {
        for s in 0..3 {
            totals[s] += v[s];
        }
    }
    readout(pulse, &x[len..], totals.map(|v| v / len as f64))
}

#[derive(Default)]
pub struct Meter {
    pub faces: u64,
    pub checks: u64,
    pub retry: bool,
}

// A failed prefix occurs only on a single exposure. Restart that entire
// exposure under the full law, including the charged failed attempt.
fn fallback(
    model: &Model,
    pulse: &Pulse,
    work: u64,
    mut meter: Meter,
) -> (Vec<[f64; 76]>, u64, f64, Meter) {
    let mut cells = model.initial();
    let r = model.advance(&mut cells, pulse);
    meter.checks += 5 * cells.len() as u64;
    meter.retry = true;
    let spent = r.spent.map(|w| w.map_or([0.0; 3], water));
    let v = r.inventory;
    let row = readout(pulse, &spent, [v.a, v.b, v.t, 4.0 * v.m]);
    (
        vec![row],
        work + cells.len() as u64 * r.substeps as u64,
        0.0,
        meter,
    )
}

/// Clean, prevalidated input. None declines before any mesh work. The caller
/// charges Model::new and pulse readouts. We charge face assembly, every
/// application of the coupled cell/bath operator, and any full fallback.
pub fn attempt(n: usize, seed: u64, pulses: &[Pulse]) -> Option<(Vec<[f64; 76]>, u64, f64, Meter)> {
    let route = guard(n, pulses)?;
    let model = Model::new(n, seed);
    let mesh = Mesh::new(n, &model);
    let len = mesh.edges.len();
    let mut work = len as u64;
    let mut meter = Meter {
        checks: 3 * (len + PATCHES) as u64,
        ..Meter::default()
    };
    let mut x = vec![[0.0; 3]; len + PATCHES];
    let mut scratch = x.clone();
    let mut sum = x.clone();
    let mut rows = Vec::with_capacity(pulses.len());
    let mut bound = 0.0;
    for pulse in pulses {
        let mut active = 0;
        for (p, bath) in pulse.baths.iter().enumerate() {
            active += usize::from(bath.is_some());
            x[len + p] = bath.map_or([0.0; 3], water);
        }
        let mut k = (pulse.duration * (10 * n * n + 256) as f64).ceil() as usize;
        let dt = pulse.duration / k as f64;
        let patch_links = (active * n * n / 4) as u64;
        meter.checks += len as u64;
        if let Route::Prefix(cap) = route {
            while k > 0 {
                mesh.apply(&x, &mut scratch, pulse, dt, false);
                std::mem::swap(&mut x, &mut scratch);
                work += len as u64;
                k -= 1;
                meter.faces += patch_links;
                meter.checks += patch_links + active as u64;
                match mesh.check(&x, pulse, cap) {
                    None => {
                        meter.faces += patch_links
                            * (pulse.duration * (10 * n * n + 256) as f64).ceil() as u64;
                        return Some(fallback(&model, pulse, work, meter));
                    }
                    Some(true) => break,
                    Some(false) => {}
                }
            }
        }
        let scale = ((1.0 + active as f64 * BATH_VOLUME) / BATH_VOLUME).sqrt();
        let (weights, tail) = polynomial(k, BUDGET / (pulses.len() as f64 * scale));
        let degree = weights.len() - 1;
        meter.faces += degree as u64 * patch_links;
        meter.checks += (k + 2) as u64;
        if degree < k {
            meter.checks += ((1 + degree.div_ceil(2)) * (len + PATCHES)) as u64;
        }
        bound += tail * scale;
        work += degree as u64 * len as u64;
        if degree == k {
            for _ in 0..k {
                mesh.apply(&x, &mut scratch, pulse, dt, false);
                std::mem::swap(&mut x, &mut scratch);
            }
        } else {
            for (j, &coeff) in weights.iter().enumerate() {
                if j > 0 {
                    mesh.apply(&x, &mut scratch, pulse, dt, j > 1);
                    std::mem::swap(&mut x, &mut scratch);
                }
                if j == 0 {
                    for (acc, v) in sum.iter_mut().zip(&x) {
                        *acc = v.map(|value| coeff * value);
                    }
                } else if coeff != 0.0 {
                    for (acc, v) in sum.iter_mut().zip(&x) {
                        for s in 0..3 {
                            acc[s] += coeff * v[s];
                        }
                    }
                }
            }
            std::mem::swap(&mut x, &mut sum);
        }
        rows.push(observe(&x, pulse, len));
    }
    Some((rows, work, bound, meter))
}

#[cfg(test)]
mod tests {
    use super::*;

    // Independently read exchange through the reference flux accumulator.
    fn compare(n: usize, pulses: &[Pulse]) -> (u64, u64, f64, Vec<[f64; 76]>) {
        let seed = 73;
        let (rows, work, bound, _) = attempt(n, seed, pulses).unwrap();
        assert_eq!(rows.len(), pulses.len());
        assert!((0.0..=0.009).contains(&bound));
        let model = Model::new(n, seed);
        let mut cells = model.initial();
        let mut baseline = 0;
        for (row, pulse) in rows.iter().zip(pulses) {
            let r = model.advance(&mut cells, pulse);
            baseline += (cells.len() * r.substeps) as u64;
            let v = r.inventory;
            let expected = r
                .flux
                .into_iter()
                .flat_map(|w| water(w).map(|x| x / BATH_VOLUME))
                .chain([v.a, v.b, v.t, 4.0 * v.m]);
            for (&actual, expected) in row.iter().zip(expected) {
                assert!((actual - expected).abs() <= bound + 2e-12);
            }
        }
        (work, baseline, bound, rows)
    }

    #[test]
    fn independent_odd_pulses_charge_every_sweep() {
        let n = 16;
        let len = n * n * n;
        let pulse = Pulse {
            duration: 100.5 / (10 * n * n + 256) as f64,
            baths: [Some(Water {
                a: 0.,
                b: 0.,
                t: 1.,
            }); 24],
        };
        let (_, cost, _, meter) = attempt(n, 17, &[pulse; 2]).unwrap();
        let d = (cost as usize / len - 1) / 2;
        assert!(d < 101 && d % 2 == 1);
        assert_eq!(meter.faces, (2 * d * 6 * n * n) as u64);
        assert_eq!(
            meter.checks,
            (3 * (len + 24) + 2 * (len + 103 + (1 + d.div_ceil(2)) * (len + 24))) as u64
        );
    }
    #[test]
    fn polynomial_preserves_constants_and_bounds_both_ends_of_spectrum() {
        for k in [0, 1, 2, 9, 20, 71, 630, 2049] {
            let (coeff, tail) = polynomial(k, 0.0003);
            assert!(tail <= 0.0003);
            assert!((coeff.iter().sum::<f64>() - 1.0).abs() < 2e-14);
            assert!(coeff.iter().all(|&c| c >= -2e-14));
            for j in 0..=100 {
                let theta = std::f64::consts::PI * j as f64 / 100.0;
                let y: f64 = coeff
                    .iter()
                    .enumerate()
                    .map(|(i, &c)| c * (i as f64 * theta).cos())
                    .sum();
                let exact = theta.cos().powi(k as i32);
                assert!((exact - y).abs() <= 2.0 * tail + 2e-12);
            }
        }
    }

    #[test]
    fn switched_dilute_feeds_preserve_mass_across_bath_replacements() {
        let mut pulses = Vec::new();
        for step in 0..4 {
            let baths = std::array::from_fn(|p| {
                if step == 2 || (p + step) % 5 == 0 {
                    return None;
                }
                let a_only = (step + p) % 2 == 0;
                Some(Water {
                    a: if a_only { 0.41 } else { 0.0 },
                    b: if a_only { 0.0 } else { 0.16 },
                    t: f64::from(step == 0 && p < 12),
                })
            });
            pulses.push(Pulse {
                duration: 0.08,
                baths,
            });
        }
        // Separate maxima would reject these. A common linear bound exists.
        assert!(matches!(guard(8, &pulses), Some(Route::Linear)));
        let (work, baseline, bound, rows) = compare(8, &pulses);
        assert!(work < baseline && bound > 0.0);
        let mut previous = [0.0; 3];
        for (row, pulse) in rows.iter().zip(&pulses) {
            assert_eq!(row[75], 0.0);
            for (p, bath) in pulse.baths.iter().enumerate() {
                if bath.is_none() {
                    assert_eq!(&row[3 * p..3 * p + 3], &[0.0; 3]);
                }
            }
            for s in 0..3 {
                let net: f64 = (0..PATCHES).map(|p| BATH_VOLUME * row[3 * p + s]).sum();
                assert!((row[72 + s] - previous[s] - net).abs() < 2e-12);
                previous[s] = row[72 + s];
            }
        }
        assert!(rows[1][2] < 0.0);
    }

    #[test]
    fn prefix_certifies_dilution_or_restarts_and_pays_for_both() {
        let distributed = |a, b| Pulse {
            duration: 0.06,
            baths: std::array::from_fn(|p| {
                Some(Water {
                    a,
                    b,
                    t: f64::from(p < 4),
                })
            }),
        };
        let mild = distributed(0.18, 0.17);
        assert!(matches!(guard(16, &[mild]), Some(Route::Prefix(_))));
        let (work, baseline, bound, rows) = compare(16, &[mild]);
        assert!(work < baseline && bound > 0.0 && rows[0][75] == 0.0);
        let stronger = distributed(0.211, 0.211);
        let (work, baseline, bound, rows) = compare(16, &[stronger]);
        assert!(work > baseline + 16u64.pow(3));
        assert_eq!(bound, 0.0);
        assert!(rows[0][75] > 0.0);
    }

    #[test]
    fn short_high_pulse_has_bounded_reach_and_long_ones_decline() {
        let mut p = Pulse::default();
        p.baths[23] = Some(Water {
            a: 1.0,
            b: 1.0,
            t: 0.5,
        });
        assert!(attempt(8, 14, &[p]).is_none());
        assert!(attempt(8, 14, &[Pulse::default(), p]).is_none());
        p.duration = 0.001;
        let (work, baseline, bound, _) = compare(8, &[p]);
        assert_eq!(bound, 0.0);
        assert_eq!(work, baseline + 8u64.pow(3));
    }
}
