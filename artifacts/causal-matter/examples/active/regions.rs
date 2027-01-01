//! Post-formation questions about regions that split tiles. See REGIONS.md.
use super::{coord, idx, volume, Tape, B, L};
use crate::mineral::{Model, Pulse};

#[derive(Clone, Copy, Debug)]
struct Tile {
    count: usize,
    nominal: f64,
    inv: f64,
}
struct Frame {
    tiles: Vec<Tile>,
    budget: f64,
}

impl Frame {
    fn get(tape: &Tape, pulse: usize, t: usize) -> Option<Self> {
        let i = tape.locate(pulse, t)?;
        let w = &tape.windows[i];
        let u = (t - w.start) as f64 / (w.end - w.start) as f64;
        let budget = 4. * (tape.n.pow(3) as f64).sqrt() * w.radius * ((u - 1.) * w.gain).exp();
        let tiles = (0..L)
            .map(|j| {
                let lo = coord(j, B);
                let hi = lo.map(|x| x + 1);
                let count = volume(tape.n, lo, hi);
                let nominal = tape.evaluate(i, t, lo, hi).value.clamp(0., 1.) * count as f64;
                let inv = tape.inverse.sum(lo, hi);
                Tile {
                    count,
                    nominal,
                    inv,
                }
            })
            .collect();
        Some(Self { tiles, budget })
    }

    fn range(&self, r: &[usize]) -> Option<(f64, f64)> {
        if r.len() != self.tiles.len() || self.tiles.iter().zip(r).any(|(t, &c)| c > t.count) {
            return None;
        }
        let count = r.iter().sum::<usize>() as f64;
        if count == 0. {
            return None;
        }
        let evaluate = |other: bool| {
            let a = self
                .tiles
                .iter()
                .zip(r)
                .filter_map(|(t, &c)| {
                    let x = if other {
                        t.count as f64 - t.nominal
                    } else {
                        t.nominal
                    };
                    let gap = c as f64 - x;
                    (gap > 0.).then_some((gap, t.inv))
                })
                .collect::<Vec<_>>();
            deficit(a, self.budget) / count
        };
        let lo = evaluate(true);
        let hi = 1. - evaluate(false);
        assert!(lo <= hi + 1e-10);
        Some((lo.min(hi).max(0.), hi.max(lo).min(1.)))
    }
}

// The dual expression is a lower bound for ANY vector in [0,1].
// Sorting only proposes the multiplier. Losing accuracy in the search
// can make the answer looser, never stronger in real arithmetic.
fn deficit(mut a: Vec<(f64, f64)>, budget: f64) -> f64 {
    if a.is_empty() {
        return 0.;
    }
    if budget == 0. {
        return a.iter().map(|v| v.0).sum();
    }
    a.sort_unstable_by(|p, q| (p.0 / p.1).total_cmp(&(q.0 / q.1)));
    let mut slope = a.iter().map(|v| v.1).sum::<f64>();
    let mut left = budget * budget;
    let mut lambda = f64::INFINITY;
    for &(d, q) in &a {
        let proposed = (left / slope).sqrt();
        if q * proposed <= d {
            lambda = proposed;
            break;
        }
        left = (left - d * d / q).max(0.);
        slope -= q;
    }
    let (mut value, mut norm) = (0., 0.);
    for (d, q) in a {
        let p = (d / (lambda * q)).min(1.);
        value += p * d;
        norm += p * p * q;
    }
    (value - budget * norm.sqrt()).max(0.)
}

// Fine-grid half-open box coordinates. A "mask" line instead supplies
// all 512 selected-cell counts in x-fastest, then y, then z order.
pub(super) fn query(tape: &Tape, mode: &str, values: &[usize]) -> Option<(f64, f64)> {
    let (&[p, t], tail) = values.split_first_chunk::<2>()?;
    let count;
    let slice = match (mode, tail) {
        ("mask", r) if r.len() == L => r,
        ("fine", &[x, y, z, h, j, k])
            if x < h && y < j && z < k && h <= tape.n && j <= tape.n && k <= tape.n =>
        {
            let (lo, hi) = ([x, y, z], [h, j, k]);
            count = (0..L)
                .map(|b| {
                    let pt = coord(b, B);
                    (0..3)
                        .map(|s| {
                            let edge = |c: usize| (c * tape.n).div_ceil(B);
                            hi[s]
                                .min(edge(pt[s] + 1))
                                .saturating_sub(lo[s].max(edge(pt[s])))
                        })
                        .product()
                })
                .collect::<Vec<usize>>();
            &count[..]
        }
        _ => return None,
    };
    Frame::get(tape, p, t)?.range(slice)
}

#[derive(Clone, Copy, Default)]
struct Audit {
    levels: usize,
    ok: usize,
    exact: usize,
    vacuous: usize,
    avg: f64,
    worst: f64,
    error: f64,
    observed: f64,
}
impl Audit {
    fn measure(&mut self, range: (f64, f64), truth: f64) {
        let (lo, hi) = range;
        assert!(lo - 1e-10 <= truth && truth <= hi + 1e-10 && lo >= 0. && hi <= 1.);
        let radius = (hi - lo) / 2.;
        let error = (0.5 * (lo + hi) - truth).abs();
        self.levels += 1;
        self.ok += usize::from(radius < 0.01);
        self.exact += usize::from(error < 0.01);
        self.vacuous += usize::from(lo <= 1e-12 && hi >= 1. - 1e-12);
        self.avg += radius;
        self.worst = self.worst.max(radius);
        self.error = self.error.max(error);
        self.observed += error;
    }
}

pub(super) fn audit(tape: &Tape, case: usize, seed: u64, ps: &[Pulse]) {
    let n = tape.n;
    let labels = ["plane", "diagonal", "sphere", "peaks", "rest"];
    let mut totals = [Audit::default(); 5];
    let mut counts = [[0usize; L]; 5];
    // Construct shape masks and tile sizes without reading predicted fill.
    let masks = (0..n.pow(3))
        .map(|i| {
            let (x, y, z) = (i % n, i / n % n, i / (n * n));
            let b = idx([x, y, z].map(|x| x * B / n));
            let d2 = [x, y, z]
                .map(|c| (2 * c + 1).abs_diff(n).pow(2))
                .iter()
                .sum::<usize>();
            let choices = [
                x == n / 2 - 1,
                2 * (x + y + z) < 3 * (n - 1),
                25 * d2 <= 9 * n * n,
            ];
            for (j, &on) in choices.iter().enumerate() {
                counts[j][b] += usize::from(on);
            }
            counts[4][b] += 1;
            (b, choices)
        })
        .collect::<Vec<_>>();
    for b in 0..L {
        counts[3][b] = 1;
        counts[4][b] -= 1;
    }
    let volumes = counts.map(|v| v.iter().sum::<usize>());
    let model = Model::new(n, seed);
    let mut grid = model.initial();
    for (p, pulse) in ps.iter().enumerate() {
        model.reference(&mut grid, pulse, |step, cells| {
            let Some(frame) = Frame::get(tape, p, step) else {
                return;
            };
            let mut sums = [0.; 5];
            let mut maxima = [0_f64; L];
            for (v, &(tile, mask)) in cells.iter().zip(&masks) {
                let x = 4. * v.m;
                assert!((-1e-12..=1. + 1e-12).contains(&x));
                for j in 0..3 {
                    if mask[j] {
                        sums[j] += x;
                    }
                }
                maxima[tile] = maxima[tile].max(x);
                sums[4] += x;
            }
            sums[3] = maxima.iter().sum();
            sums[4] -= sums[3];
            for j in 0..5 {
                let range = frame.range(&counts[j]).unwrap();
                totals[j].measure(range, sums[j] / volumes[j] as f64);
            }
        });
    }
    for (j, r) in totals.iter().enumerate() {
        assert_eq!(r.levels, tape.report().0);
        let k = r.levels as f64;
        assert!(r.levels > 0);
        println!(
            "{n}\t{case}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}",
            labels[j],
            volumes[j],
            r.levels,
            r.ok,
            r.exact,
            r.vacuous,
            r.avg / k,
            r.worst,
            r.observed / k,
            r.error
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn compare_with_primal() {
        // Independent bisection for a primal witness. Exact ties, zero
        // budgets, full saturation and mixed reciprocal weights.
        for i in 1..=400 {
            let d = (0..1 + i % 23)
                .map(|j| {
                    (
                        ((i + j * 37) % 31 + 1) as f64 / 13.,
                        ((i + 3 * j) % 5 + 1) as f64 / 5.,
                    )
                })
                .collect::<Vec<_>>();
            for k in [0., 0.0001, 0.1, 0.2, 1., 1.5, 3., 8., 100.] {
                let mut low = 0.;
                let mut high = 32.;
                for _ in 0..80 {
                    let m = (low + high) * 0.5;
                    if d.iter()
                        .map(|&(a, q)| a.min(m * q).powi(2) / q)
                        .sum::<f64>()
                        <= k * k
                    {
                        low = m
                    } else {
                        high = m
                    }
                }
                let value = d.iter().map(|&(a, q)| (a - low * q).max(0.)).sum::<f64>();
                assert!((value - deficit(d.clone(), k)).abs() < 1e-10);
            }
        }
    }
    #[test]
    fn near_ties_have_permutation_invariant_prices() {
        let e = f64::EPSILON;
        let a = (1.5 + 2. * e, 1.);
        let b = (2.25 + 4. * e, 1.5);
        let c = (1.5 + 3. * e, 1.);
        // A cross-product comparator would mark a~b, b~c, but a<c.
        assert_eq!(a.0 * b.1, b.0 * a.1);
        assert_eq!(b.0 * c.1, c.0 * b.1);
        assert!(a.0 * c.1 < c.0 * a.1);
        for budget in [0., 1., 2., 3.] {
            let x = deficit(vec![a, b, c], budget);
            for p in [[c, b, a], [b, c, a], [a, c, b], [c, a, b], [b, a, c]] {
                assert!((deficit(p.to_vec(), budget) - x).abs() < 1e-12);
            }
        }
    }
    #[test]
    fn counts_hide_internal_order() {
        let tiny = Frame {
            tiles: vec![Tile {
                count: 2,
                nominal: 1.,
                inv: 1.,
            }],
            budget: 0.,
        };
        assert_eq!(tiny.range(&[1]), Some((0., 1.)));
        assert_eq!(tiny.range(&[2]), Some((0.5, 0.5)));
        assert_eq!(tiny.range(&[0]), None);
        assert_eq!(tiny.range(&[3]), None);
        let mut budgeted = tiny;
        budgeted.budget = 0.2;
        let (a, b) = budgeted.range(&[2]).unwrap();
        assert!((a - 0.4).abs() < 1e-14 && (b - 0.6).abs() < 1e-14);
    }
}
