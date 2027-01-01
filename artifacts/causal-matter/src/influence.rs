//! Mixed extrema and exact finite changes of cumulative deposition on a
//! proposed sequence of fluid domains. The first disagreement ends the proof.
use crate::certificate::Range;
use crate::reactor::World;

pub(crate) struct Slice {
    pub active: Vec<bool>,
    pub q: Vec<f64>,
    pub load: Vec<Range>,
}

pub struct Template<'a> {
    pub(crate) w: &'a World,
    pub(crate) steps: Vec<Slice>,
    pub(crate) port: Option<(usize, f64)>,
}
#[derive(Debug)]
pub struct Extremes {
    pub low: Vec<f64>,
    pub high: Vec<f64>,
    pub capture: Vec<Range>,
}

impl Template<'_> {
    fn vent(&self, i: usize) -> f64 {
        self.port.filter(|&(j, _)| i == j).map_or(0., |(_, g)| g)
    }
    /// Two trajectories suffice for every prefix of the same binary target.
    pub fn extremes(&self, rates: &[Range], target: &[bool], ticks: usize) -> Extremes {
        let n = self.w.cells.len();
        assert!(ticks <= self.steps.len() && rates.len() == n && target.len() == n);
        assert!(rates
            .iter()
            .all(|r| r.lo >= 0. && r.hi >= r.lo && r.hi.is_finite()));
        let corner = |up| -> Vec<f64> {
            (0..n)
                .map(|i| {
                    if target[i] == up {
                        rates[i].hi
                    } else {
                        rates[i].lo
                    }
                })
                .collect()
        };
        let low = corner(false);
        let high = corner(true);
        let lo = self.one_sided(&low, target, ticks, false);
        let hi = self.one_sided(&high, target, ticks, true);
        let capture = lo
            .into_iter()
            .zip(hi)
            .map(|(lo, hi)| {
                assert!(lo <= hi);
                Range { lo, hi }
            })
            .collect();
        Extremes { low, high, capture }
    }
    /// Given coefficients, return one enclosure endpoint at each prefix.
    pub fn one_sided(&self, r: &[f64], target: &[bool], ticks: usize, upper: bool) -> Vec<f64> {
        let w = self.w;
        let mut cs = w.solver(1.);
        let n = w.cells.len();
        assert!(ticks <= self.steps.len() && r.len() == n && target.len() == n);
        let mut c: Vec<_> = (0..n).map(|i| w.initial_c(i)).collect();
        let mut b = vec![0.; n];
        let mut d = vec![0.; n];
        let mut mass = Range::default();
        let mut curve = vec![0.];
        for s in &self.steps[..ticks] {
            for i in 0..n {
                let v = w.cells[i].volume;
                let diag = Range::point(v)
                    .add(Range::point(w.feed[i]))
                    .add(Range::point(self.vent(i)))
                    .add(Range::point(s.q[i]).scale(r[i]));
                let rhs = Range::point(c[i]).scale(v).add(s.load[i]);
                d[i] = if upper { diag.lo } else { diag.hi };
                b[i] = if upper { rhs.hi } else { rhs.lo };
            }
            cs.bound(&s.active, &d, &b, &mut c, 1e-12, upper);
            for i in 0..n {
                if target[i] && s.q[i] > 0. {
                    mass = mass.add(Range::point(c[i]).scale(s.q[i]).scale(r[i]));
                }
            }
            curve.push(if upper { mass.hi } else { mass.lo });
        }
        curve
    }

    /// Finite difference resolved by site. For a mixed min→max pair every
    /// term is nonnegative. Used to schedule refinement, never as a bound.
    pub fn attribution(&self, r0: &[f64], r1: &[f64], target: &[bool], ticks: usize) -> Vec<f64> {
        let w = self.w;
        let mut solver = w.solver(1.);
        let n = w.cells.len();
        assert!(ticks <= self.steps.len() && r0.len() == n && r1.len() == n && target.len() == n);
        let mut c: Vec<_> = (0..n).map(|i| w.initial_c(i)).collect();
        let mut mobile = Vec::with_capacity(ticks);
        let mut b = vec![0.; n];
        let mut d = vec![0.; n];
        for s in &self.steps[..ticks] {
            for i in 0..n {
                let v = w.cells[i].volume;
                d[i] = v + w.feed[i] + self.vent(i) + s.q[i] * r1[i];
                b[i] = v * c[i] + s.load[i].mid();
            }
            solver.solve(&s.active, &d, &b, &mut c, 1e-12);
            mobile.push(c.clone());
        }
        let mut share = vec![0.; n];
        let mut z = vec![0.; n];
        for (s, c) in self.steps[..ticks].iter().zip(mobile).rev() {
            for i in 0..n {
                let v = w.cells[i].volume;
                d[i] = v + w.feed[i] + self.vent(i) + s.q[i] * r0[i];
                b[i] = v * z[i] + if target[i] { s.q[i] * r0[i] } else { 0. };
            }
            solver.solve(&s.active, &d, &b, &mut z, 1e-12);
            for i in 0..n {
                share[i] += (r1[i] - r0[i]) * s.q[i] * c[i] * (f64::from(target[i]) - z[i]);
            }
        }
        share
    }
}
