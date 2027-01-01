//! Linear sufficient conditions for a whole family of omissions.
//! One pair of response trajectories per *distinct* inlet site.
use crate::certificate::{Proof, Range, Request, Unresolved};
use crate::reactor::{World, FLUID};

#[derive(Clone, Copy, Debug)]
pub enum Guard {
    RemainFluid(usize, usize),
    Capture(usize, usize),
    Deposition(usize),
}
impl Guard {
    fn tick(self) -> usize {
        match self {
            Self::RemainFluid(_, t) | Self::Capture(_, t) | Self::Deposition(t) => t,
        }
    }
}
#[derive(Debug)]
struct Row {
    guard: Guard,
    margin: f64,
    cost: Vec<f64>,
}

/// Each conductance is an upper bound throughout the episode. Multiple
/// hidden compartments at the same site can share an upper sum.
pub struct Budget {
    proof: Proof,
    ports: Vec<usize>,
    rows: Vec<Row>,
    gains: Vec<Vec<f64>>,
}
fn up_add(x: f64, y: f64) -> f64 {
    if x == 0. || y == 0. {
        x + y
    } else {
        (x + y).next_up()
    }
}
fn up_mul(x: f64, y: f64) -> f64 {
    if x == 0. || y == 0. {
        0.
    } else {
        (x * y).next_up()
    }
}
fn upper_dot(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .fold(0., |s, (&x, &y)| up_add(s, up_mul(x, y)))
}
impl Budget {
    /// The no-guest proof. Only its events and seals transfer. Use evaluate for B.
    pub fn baseline(&self) -> &Proof {
        &self.proof
    }
    pub fn constraints(&self) -> usize {
        self.rows.len()
    }
    pub fn ports(&self) -> &[usize] {
        &self.ports
    }
    /// Largest scale we certify on a nonnegative ray, rounded down.
    /// Zero can mean an inconclusive baseline margin.
    pub fn radius(&self, weights: &[f64]) -> (f64, Guard) {
        assert!(weights.iter().all(|&x| x.is_finite() && x >= 0.));
        self.rows
            .iter()
            .map(|r| {
                let cost = upper_dot(&r.cost, weights);
                let bound = if r.margin <= 0. {
                    0.
                } else if cost == 0. {
                    f64::INFINITY
                } else {
                    (r.margin / cost).next_down().max(0.)
                };
                (bound, r.guard)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .unwrap()
    }
    /// Separating constraint or guaranteed cumulative B intervals at
    /// *every* tick. A refusal is not evidence the actual outcome changes.
    pub fn evaluate(&self, g: &[f64]) -> Result<Vec<Range>, Guard> {
        assert!(g.iter().all(|&x| x.is_finite() && x >= 0.));
        for r in &self.rows {
            if upper_dot(&r.cost, g) >= r.margin {
                return Err(r.guard);
            }
        }
        Ok(self
            .proof
            .right_mass
            .iter()
            .zip(&self.gains)
            .map(|(x, gain)| {
                let d = upper_dot(gain, g);
                Range {
                    lo: (x.lo - d).next_down().max(0.),
                    hi: (x.hi + d).next_up(),
                }
            })
            .collect())
    }
}
impl World {
    /// Sufficient halfspaces for all retained events and for the required
    /// width at B. This certificate preserves the entire host.
    pub fn budget(&self, mut r: Request, ports: &[usize]) -> Result<Budget, Unresolved> {
        assert!(!ports.is_empty() && self.case.steps > 0);
        r.downstream = false;
        let proof = self.certify(r)?;
        let n = self.cells.len();
        let mut hit = vec![None; n];
        for e in &proof.events {
            hit[e.site] = Some(e.tick);
        }
        let mut rows = Vec::new();
        for (i, times) in proof.exposure.iter().enumerate() {
            for &(t, qc) in times.iter().rev().take(1 + usize::from(hit[i].is_some())) {
                let x = qc.times(proof.rates[i]);
                let (guard, margin) = if hit[i] == Some(t) {
                    (Guard::Capture(i, t), x.lo - self.capacity[i])
                } else {
                    (Guard::RemainFluid(i, t), self.capacity[i] - x.hi)
                };
                rows.push(Row {
                    guard,
                    margin: margin.next_down(),
                    cost: Vec::new(),
                });
            }
        }
        for (t, x) in proof.right_mass.iter().enumerate().skip(1) {
            // Reserve output rounding at both endpoints. Accepted expansion
            // is at most width/2 on either side.
            let pad = 16. * f64::EPSILON * (x.hi + r.width + 1.);
            let margin = ((r.width - x.width()).next_down() * 0.5 - pad).next_down();
            rows.push(Row {
                guard: Guard::Deposition(t),
                margin,
                cost: Vec::new(),
            });
        }
        rows.sort_by_key(|r| r.guard.tick());
        let mut gains = vec![Vec::new(); self.case.steps + 1];
        let tape = self.template(&proof.events);
        let mut ps = self.solver(0.42);
        let mut cs = self.solver(1.);
        for &port in ports {
            assert_eq!(self.initial[port], FLUID);
            let mut h = vec![0.; n];
            let mut k = vec![0.; n];
            let mut y = vec![0.; n];
            let mut b = vec![0.; n];
            let mut d = vec![0.; n];
            let (mut p_max, mut c_max) = (0.91f64, 0.82f64);
            let mut b_gain = 0.;
            let mut next = 0;
            gains[0].push(0.);
            for (t, f) in tape.steps.iter().enumerate() {
                p_max = (p_max / (1. + self.case.release).next_down()).next_up();
                c_max = (c_max + up_mul(self.case.release, p_max))
                    .next_up()
                    .max(self.case.bath(t));
                for (i, cell) in self.cells.iter().enumerate() {
                    let v = Range::point(cell.volume);
                    d[i] = v.add(v.scale(self.case.release)).lo;
                    b[i] = up_mul(cell.volume, h[i]);
                }
                // 0.42*g is rounded when constructing the explicit graph.
                let ratio = 0.42 * (1. + 4. * f64::EPSILON);
                b[port] = up_add(b[port], up_mul(ratio, p_max));
                ps.bound(&f.active, &d, &b, &mut h, 1e-12, true);
                for (i, cell) in self.cells.iter().enumerate() {
                    let v = Range::point(cell.volume);
                    d[i] = v
                        .add(Range::point(self.feed[i]))
                        .add(Range::point(f.q[i]).scale(proof.rates[i].lo))
                        .lo;
                    b[i] = up_mul(cell.volume, up_add(k[i], up_mul(self.case.release, h[i])));
                }
                b[port] = up_add(b[port], c_max);
                cs.bound(&f.active, &d, &b, &mut k, 1e-12, true);
                for i in 0..n {
                    if f.q[i] == 0. {
                        continue;
                    }
                    let increment = up_mul(up_mul(proof.rates[i].hi, f.q[i]), k[i]);
                    y[i] = up_add(y[i], increment);
                    if self.right[i] {
                        b_gain = up_add(b_gain, increment);
                    }
                }
                gains[t + 1].push(b_gain);
                while next < rows.len() && rows[next].guard.tick() == t + 1 {
                    let row = &mut rows[next];
                    row.cost.push(match row.guard {
                        Guard::RemainFluid(i, _) | Guard::Capture(i, _) => y[i],
                        Guard::Deposition(_) => b_gain,
                    });
                    next += 1;
                }
            }
            assert_eq!(next, rows.len());
        }
        Ok(Budget {
            proof,
            ports: ports.to_vec(),
            rows,
            gains,
        })
    }
}
