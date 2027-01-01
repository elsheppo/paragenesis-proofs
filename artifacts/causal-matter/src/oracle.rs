//! Physical-time reference. One moving aperture per lane, even when multiple
//! lanes have identical inputs. Only the static slit transport is tabulated.
use crate::model::{Case, Summary};
use crate::reference::refined;

struct Segment {
    g: [f64; 4],
    q: [f64; 4],
}

struct Table {
    low: f64,
    inv_step: f64,
    segments: Vec<Segment>,
}

// Local cubic through four consecutive samples, one-sided at the endpoints.
fn polynomial(y: &[f64], i: usize) -> [f64; 4] {
    let second = |j: usize| y[j - 1] - 2.0 * y[j] + y[j + 1];
    let a = if i == 0 {
        2.0 * second(1) - second(2)
    } else {
        second(i)
    };
    let b = if i + 2 == y.len() {
        2.0 * a - second(i - 1)
    } else {
        second(i + 1)
    };
    [
        y[i],
        y[i + 1] - y[i] - (2.0 * a + b) / 6.0,
        a / 2.0,
        (b - a) / 6.0,
    ]
}

impl Table {
    fn new(length: f64, ell: f64, low: f64, high: f64, n: usize, nodes: usize) -> Self {
        let inv_step = (nodes - 1) as f64 / (high - low);
        let mut g = Vec::with_capacity(nodes);
        let mut q = Vec::with_capacity(nodes);
        for i in 0..nodes {
            let r = low + i as f64 / inv_step;
            if r == 0.0 {
                // In the thin-slit limit w c'' = 2 c/ell, the inlet loss
                // is asymptotic to sqrt(2 w/ell). Transmission vanishes.
                g.push(0.0);
                q.push((2.0 / ell).sqrt());
            } else {
                let fv = refined(length, r * r, ell, n);
                g.push(fv.g);
                q.push(fv.a / r);
            }
        }
        let segments = (0..nodes - 1)
            .map(|i| Segment {
                g: polynomial(&g, i),
                q: polynomial(&q, i),
            })
            .collect();
        Self {
            low,
            inv_step,
            segments,
        }
    }

    fn at(&self, r: f64) -> (f64, f64) {
        // An RK trial may extend past an event. Continue the current rate
        // to locate a bracket, then redo the step up to the first crossing.
        let x = ((r - self.low) * self.inv_step).clamp(0.0, self.segments.len() as f64);
        let i = (x as usize).min(self.segments.len() - 1);
        let t = x - i as f64;
        let c = &self.segments[i];
        let eval = |p: &[f64; 4]| p[0] + t * (p[1] + t * (p[2] + t * p[3]));
        // Cubic interpolation can slightly undershoot zero in the screened tail.
        (eval(&c.g).max(0.0), eval(&c.q))
    }
}

struct Lane<'a> {
    current: &'a Table,
    next: &'a Table,
    slot: usize,
    depth: f64,
    inv_two_length: f64,
    radius: f64, // sqrt(width)
    k: [f64; 4],
    trial: f64,
}

impl Lane<'_> {
    // Scale the distance to the next event by the initial rate so that
    // the root tolerance has the same time units for every lane.
    fn remaining(&self, r: f64) -> f64 {
        (r - self.current.low) / -self.k[0]
    }
}

#[derive(Clone, Copy)]
struct Rates {
    feed: f64,
    b: f64,
}

/// Independent FV response tables and full lane-by-lane RK4 evolution.
pub struct Oracle {
    case: Case,
    tables: [Vec<Table>; 2],
}

impl Oracle {
    /// n is the central FV resolution in reference::refined. Each active
    /// bundle has three tables with nodes entries each, uniform in sqrt(w).
    pub fn new(case: Case, n: usize, nodes: usize) -> Self {
        case.validate();
        assert!(nodes >= 4);
        let start = case.gap.sqrt();
        let switch = case.switch.sqrt();
        let tables = std::array::from_fn(|i| {
            if case.counts[i] == 0 {
                return Vec::new();
            }
            [
                (case.initial, switch, start),
                (case.fast, 0.0, switch),
                (case.slow, 0.0, switch),
            ]
            .into_iter()
            .map(|(ell, low, high)| Table::new(case.lengths[i], ell, low, high, n, nodes))
            .collect()
        });
        Self { case, tables }
    }

    fn stage(&self, lanes: &mut [Lane<'_>], j: usize, offset: f64) -> Rates {
        let mut g = 0.0;
        let mut a = 0.0;
        for lane in &mut *lanes {
            let r = if j == 0 {
                lane.radius
            } else {
                lane.radius + offset * lane.k[j - 1]
            };
            let (transmission, q) = lane.current.at(r);
            g += lane.depth * transmission;
            a += lane.depth * r.max(lane.current.low) * q;
            lane.k[j] = -q * lane.inv_two_length;
        }
        // Solve the two reservoir balances. Expand the determinant to
        // cancel the G^2 contributions before floating point evaluation.
        let s = self.case.supply;
        let b = self.case.sink;
        let det = (s + a) * (b + a) + (s + b + 2.0 * a) * g;
        let ca = s * (b + a + g) / det;
        let cb = s * g / det;
        for lane in lanes {
            lane.k[j] *= ca + cb;
        }
        Rates {
            feed: s * (1.0 - ca),
            b: b * cb,
        }
    }

    // Try a step without committing it. The first stage is shared by all
    // trials within the same event search.
    fn trial(&self, lanes: &mut [Lane<'_>], h: f64, k1: Rates) -> (f64, Rates) {
        let k2 = self.stage(lanes, 1, h * 0.5);
        let k3 = self.stage(lanes, 2, h * 0.5);
        let k4 = self.stage(lanes, 3, h);
        let quadrature = |a, b, c, d| h / 6.0 * (a + 2.0 * (b + c) + d);
        let mut residual = f64::INFINITY;
        for lane in lanes {
            let [a, b, c, d] = lane.k;
            lane.trial = lane.radius + quadrature(a, b, c, d);
            residual = residual.min(lane.remaining(lane.trial));
        }
        let total = Rates {
            feed: quadrature(k1.feed, k2.feed, k3.feed, k4.feed),
            b: quadrature(k1.b, k2.b, k3.b, k4.b),
        };
        (residual, total)
    }

    /// True selects the fast law after the switch. dt bounds the physical
    /// timestep. Events and band edges can shorten a step.
    pub fn run(&self, fast: [&[bool]; 2], dt: f64) -> Summary {
        assert!(dt.is_finite() && dt > 0.0);
        let mut lanes = Vec::with_capacity(self.case.counts.iter().sum());
        for (i, flags) in fast.into_iter().enumerate() {
            assert_eq!(flags.len(), self.case.counts[i]);
            for &is_fast in flags {
                let kind = usize::from(!is_fast);
                lanes.push(Lane {
                    current: &self.tables[i][0],
                    next: &self.tables[i][1 + kind],
                    slot: 2 * i + kind,
                    depth: self.case.depths[i] / flags.len() as f64,
                    inv_two_length: 0.5 / self.case.lengths[i],
                    radius: self.case.gap.sqrt(),
                    k: [0.0; 4],
                    trial: 0.0,
                });
            }
        }

        const BANDS: [f64; 4] = [100.0, 250.0, 500.0, f64::INFINITY];
        const EPS: f64 = 1e-11;
        let mut out = Summary::default();
        let mut t = 0.0;
        let mut band = 0;
        while !lanes.is_empty() {
            let until_edge = BANDS[band] - t;
            let mut h = dt.min(until_edge);
            let k1 = self.stage(&mut lanes, 0, 0.0);
            let (mut distance, mut totals) = self.trial(&mut lanes, h, k1);
            if distance < -EPS {
                // Bracket the first event across all lanes. Safeguard the
                // secant iteration with periodic bisection.
                let mut lo = 0.0;
                let mut hi = h;
                let mut left = lanes
                    .iter()
                    .map(|l| l.remaining(l.radius))
                    .fold(f64::INFINITY, f64::min);
                let mut right = distance;
                for iteration in 0..80 {
                    let fraction = if iteration % 4 == 3 {
                        0.5
                    } else {
                        left / (left - right)
                    };
                    h = lo + (hi - lo) * fraction;
                    (distance, totals) = self.trial(&mut lanes, h, k1);
                    if distance.abs() <= EPS {
                        break;
                    }
                    if distance > 0.0 {
                        (lo, left) = (h, distance);
                    } else {
                        (hi, right) = (h, distance);
                    }
                }
                assert!(distance.abs() <= EPS, "event search failed at t={t}");
            }
            assert!(t + h > t, "time step too small at t={t}");
            t = if h == until_edge { BANDS[band] } else { t + h };
            out.b += totals.b;
            out.bands[band] += totals.b;
            out.feed += totals.feed;
            if t >= BANDS[band] {
                band += 1;
            }
            for lane in &mut lanes {
                lane.radius = lane.trial;
            }
            if distance <= EPS {
                lanes.retain_mut(|l| {
                    if l.remaining(l.radius) > EPS {
                        return true;
                    }
                    l.radius = l.current.low;
                    if l.radius > 0.0 {
                        l.current = l.next;
                        true
                    } else {
                        if out.first == 0.0 {
                            out.first = t;
                        }
                        out.seals[l.slot] = t;
                        false
                    }
                });
            }
        }
        out.end = t;
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::Instant;

    const A: [bool; 8] = [true, true, false, true, false, false, true, true];
    const B: [bool; 8] = [true, false, false, false, true, false, false, false];

    fn distance(x: Summary, y: Summary) -> f64 {
        let d = [x.first - y.first, x.end - y.end, x.b - y.b, x.feed - y.feed];
        d.into_iter()
            .chain((0..4).map(|i| x.bands[i] - y.bands[i]))
            .chain((0..4).map(|i| x.seals[i] - y.seals[i]))
            .map(f64::abs)
            .fold(0.0, f64::max)
    }

    #[test]
    fn events_mass_and_time_refinement() {
        let case = Case::default();
        let oracle = Oracle::new(case, 128, 256);
        let fine = oracle.run([&A, &B], 0.125);
        println!("fine step {fine:?}");
        assert!(fine
            .seals
            .iter()
            .all(|&v| v > 0.0 && v <= fine.end && v >= fine.first));
        assert!(fine.seals[0] < fine.seals[1] && fine.seals[2] < fine.seals[3]);
        assert_eq!(
            fine.first,
            fine.seals.iter().copied().fold(f64::INFINITY, f64::min)
        );
        assert_eq!(fine.end, fine.seals.iter().copied().fold(0.0, f64::max));
        assert!(fine.bands.iter().all(|&v| v > 0.0));
        for dt in [8.0, 4.0, 2.0, 1.0, 0.5] {
            let x = oracle.run([&A, &B], dt);
            let mass = (x.feed - x.b - case.volume()).abs();
            let error = distance(x, fine);
            println!("dt={dt}, mass residual={mass:e}, max step change={error:e}");
            assert!((x.b - x.bands.iter().sum::<f64>()).abs() < 1e-10);
            if dt <= 2.0 {
                assert!(mass < 1e-6 && error < 1e-6);
            }
        }
    }

    #[test]
    fn simultaneous_events_and_empty_slots() {
        let case = Case {
            counts: [1, 0],
            ..Case::default()
        };
        let one = Oracle::new(case, 64, 128).run([&[true], &[]], 3.3);
        assert_eq!(one.first, one.end);
        assert_eq!(one.seals, [one.end, 0.0, 0.0, 0.0]);
        assert!((one.feed - one.b - case.volume()).abs() < 1e-5);
        let split = Case {
            counts: [3, 5],
            lengths: [30.0, 30.0],
            depths: [0.375, 0.625],
            ..case
        };
        let mut many = Oracle::new(split, 64, 128).run([&[true; 3], &[true; 5]], 3.3);
        assert_eq!(many.seals, [many.end, 0.0, many.end, 0.0]);
        many.seals[2] = 0.0;
        assert!(distance(one, many) < 1e-9);
    }

    #[test]
    fn table_refinement_and_lane_permutation() {
        let case = Case::default();
        let oracle = Oracle::new(case, 128, 128);
        let low = oracle.run([&A, &B], 1.0);
        let mut a = A;
        let mut b = B;
        a.reverse();
        b.reverse();
        let other = oracle.run([&a, &b], 1.0);
        assert!(distance(low, other) < 1e-9);
        let high = Oracle::new(case, 128, 512).run([&A, &B], 1.0);
        let diff = distance(high, low);
        println!("max table change (128 vs 512 nodes) {diff:e}");
        assert!(diff < 1e-4);
    }

    #[test]
    #[ignore = "single-thread throughput and convergence sweep"]
    fn benchmark_lanes() {
        let case = Case::default();
        let start = Instant::now();
        let oracle = Oracle::new(case, 256, 512);
        println!("table build {:?}", start.elapsed());
        let high = Oracle::new(case, 512, 1024);
        let mut change = 0.0_f64;
        for i in 0..=8 {
            for j in 0..=8 {
                let a = std::array::from_fn::<_, 8, _>(|k| k < i);
                let b = std::array::from_fn::<_, 8, _>(|k| k < j);
                let x = oracle.run([&a, &b], 1.0);
                let y = high.run([&a, &b], 0.5);
                change = change.max(distance(x, y));
            }
        }
        println!(
            "max change over 81 count pairs, (n,nodes,dt)=(256,512,1) vs (512,1024,0.5) {change:e}"
        );
        assert!(change < 1e-6);
        let start = Instant::now();
        let mut checksum = 0.0;
        let mut mass = 0.0_f64;
        for i in 0..4096_u32 {
            let bits = i.wrapping_mul(0x9e3779b9);
            let a = std::array::from_fn::<_, 8, _>(|j| bits & (1 << j) != 0);
            let b = std::array::from_fn::<_, 8, _>(|j| bits & (1 << (j + 8)) != 0);
            let result = oracle.run([&a, &b], 2.0);
            checksum += result.b;
            mass = mass.max((result.feed - result.b - case.volume()).abs());
        }
        println!("4096 assignments at dt=2 took {:?}, max mass residual {mass:e}, B checksum {checksum:.9}", start.elapsed());
        assert!(mass < 1e-6);
    }
}
