//! Two competing passages, continuous tip geometry, and irreversible growth.
//! The site geometry oracle exposes presence first, then digits of 2−length.
//! This module never constructs the unseen exterior. See NETWORK.md.
use crate::certificate::Range as R;
use std::mem::size_of;

pub const TICKS: usize = 12;
pub const GATES: [f64; 2] = [39. / 64., 31. / 32.];
pub const NO_EVENT: usize = TICKS + 1;
/// [arm,x,y,z]. Arm is zero or one. No dependence on a random generator.
pub type Tip = [usize; 4];

mod adjoint;
pub mod exchange;
pub mod memory;
pub use adjoint::{guided, sparse, Law};
const LIMIT: f64 = 1.25;
const SWEEPS: usize = 96;
fn div(r: R, d: R) -> R {
    assert!(d.lo > 0.);
    R {
        lo: (r.lo / d.hi).next_down().max(0.),
        hi: if r.hi == 0. {
            0.
        } else {
            (r.hi / d.lo).next_up()
        },
    }
}

#[derive(Clone, Copy, Default, Debug)]
struct Prefix {
    known: bool,
    present: bool,
    digits: usize,
    hi_word: u64,
}
impl Prefix {
    fn sink(self) -> R {
        if !self.present {
            return R::default();
        }
        let q = (1u64 << self.digits) as f64;
        // All endpoints in the denominator are exactly representable.
        let d = R {
            lo: 2. - (self.hi_word + 1) as f64 / q,
            hi: 2. - self.hi_word as f64 / q,
        };
        let mut y = div(R::point(1.), d);
        y.lo = y.lo.max(0.5);
        y.hi = y.hi.min(1.);
        y
    }
}
#[derive(Debug, Default, Clone)]
pub struct Cost {
    pub presences: usize,
    pub present: usize,
    pub digits: usize,
    pub updates: usize,
    pub passes: usize,
    pub radius: usize,
    /// Peak owned Vec payload during solve, excludes allocator and oracle.
    pub bytes: usize,
    /// Adjoint row updates, included in updates.
    pub adjoint: usize,
    /// Forward and backward geometry visits, including sealed and absent sites.
    pub front_updates: usize,
    /// Instance-specific lower bound at a successful adaptive stop.
    pub mandatory: usize,
    /// Separate allocation for the lower-bound diagnostic, in bytes.
    pub diagnostic_bytes: usize,
}
impl Cost {
    pub fn bits(&self) -> usize {
        self.presences + self.digits
    }
}
#[derive(Debug, Clone)]
pub struct Prediction {
    pub gates: [usize; 2],
    /// Last tick through which a gate decision is reported. In the hidden
    /// experiment only the intrinsic B curve is requested. Events then
    /// serve as diagnostics through tick 11.
    pub decision_ticks: usize,
    /// Endogenous u captures considered before disconnection (hidden law).
    pub traps: [usize; 2],
    pub mass: [R; TICKS + 1],
    pub gate_mass: [[R; TICKS + 1]; 2],
}
impl Prediction {
    pub fn cut(&self) -> usize {
        self.gates[0].max(self.gates[1])
    }
    pub fn width(&self) -> f64 {
        self.mass.iter().map(|v| v.width()).fold(0., f64::max)
    }
}
#[derive(Debug)]
pub enum Refusal {
    Gate { index: usize, tick: usize, range: R },
    Trap { index: usize, tick: usize, range: R },
    Width(f64),
}
#[derive(Debug)]
pub struct Audit {
    pub cost: Cost,
    pub output: Result<Prediction, Refusal>,
}
fn each(n: usize, radius: usize, mut f: impl FnMut(Tip)) {
    // Enumerate the diamond in order of increasing shell. Earlier prefixes
    // retain the same indices on every expansion.
    for d in 0..radius {
        for side in 0..2 {
            for z in 0..n.min(d + 1) {
                for y in 0..n.min(d + 1 - z) {
                    let x = d - y - z;
                    if x < n {
                        f([side, x, y, z]);
                    }
                }
            }
        }
    }
}
// No diffusion data shared with the reference solver. Public neighbor
// conductances are dyadic. Replacing a fluid neighbor by a unit absorber
// changes the off-diagonal alone. At most seven links of weight 1/8 and
// two unit links are required on any chamber.
#[derive(Clone, Copy)]
struct Row {
    idx: usize,
    live_through: usize,
    certain_through: usize,
    unit: [usize; 3],
    small: [usize; 7],
    count: [usize; 2],
    exterior: usize,
    diag: R,
}
impl Row {
    fn new(idx: usize, d: f64, live: usize) -> Self {
        Self {
            idx,
            live_through: live,
            certain_through: live,
            diag: R::point(d),
            unit: [0; 3],
            small: [0; 7],
            count: [0; 2],
            exterior: 0,
        }
    }
    fn link(&mut self, j: usize, small: bool) {
        if small {
            self.small[self.count[1]] = j;
            self.count[1] += 1;
        } else {
            self.unit[self.count[0]] = j;
            self.count[0] += 1;
        }
    }
    fn next(&self, rhs: R, u: &[R]) -> R {
        let mut b = rhs;
        for &j in &self.unit[..self.count[0]] {
            b = b.add(u[j]);
        }
        for &j in &self.small[..self.count[1]] {
            b = b.add(u[j].scale(0.125));
        }
        div(b, self.diag)
    }
}
struct Ball {
    rows: Vec<Row>,
    slots: usize,
    // Input to the private post-isolation recurrence in memory::read_late.
    third_solute: R,
    // When the advancing geometry changes the matrix, cache its interval
    // diagonal on each tick so a backward pass sees the same history.
    fronts: Vec<[R; TICKS]>,
}
impl Ball {
    fn new(n: usize, radius: usize, read: &[Prefix]) -> Self {
        Self::build(n, radius, read, Law::Fast)
    }
    fn build(n: usize, radius: usize, read: &[Prefix], law: Law) -> Self {
        let side = n.min(radius);
        let id = |[a, x, y, z]: Tip| 3 + 3 * (x + side * (y + side * (z + side * a)));
        let mut rows = Vec::with_capacity(3 + 3 * read.len());
        // Sites 0,1,2 are B,G1,G2. Gate rows reach their feeder and B.
        let mut b = Row::new(0, 4., TICKS);
        for a in 0..2 {
            b.link(1 + a, false);
        }
        rows.push(b);
        for a in 0..2 {
            let mut g = Row::new(1 + a, 4., TICKS);
            g.link(0, false);
            g.link(id([a, 0, 0, 0]), false);
            rows.push(g);
        }
        let mut j = 0;
        let mut fronts = if law.moving() {
            vec![[R::default(); TICKS]; read.len()]
        } else {
            Vec::new()
        };
        each(n, radius, |tip| {
            let [a, x, y, z] = tip;
            let addr = id(tip);
            let mut r = Row::new(addr, 0., TICKS);
            r.link(addr + 1, false);
            if x + y + z == 0 {
                r.link(1 + a, false);
                r.link(id([1 - a, 0, 0, 0]), true);
            }
            for k in 1..4 {
                let mut nb = tip;
                if tip[k] > 0 {
                    nb[k] -= 1;
                    r.link(id(nb), true);
                }
                if tip[k] + 1 < n {
                    nb[k] = tip[k] + 1;
                    if x + y + z + 1 == radius {
                        r.exterior += 1;
                    } else {
                        r.link(id(nb), true);
                    }
                }
            }
            r.diag = R::point(1. + r.count[0] as f64 + 0.125 * (r.count[1] + r.exterior) as f64);
            rows.push(r);
            let height = read[j];
            let persistent = law.persistent(tip);
            let fast = height.present && !persistent;
            let hidden = law.hidden() && x + y + z == 0;
            let mut u = Row::new(
                addr + 1,
                if hidden { 4. } else { 3. },
                if fast { 2 } else { TICKS },
            );
            u.link(addr, false);
            u.link(addr + 2, false);
            let mut v = Row::new(addr + 2, 2., if fast { 1 } else { TICKS });
            if law.moving() {
                // All operands here are dyadics. Outward addition covers
                // the endpoint rounding in the row diagonal.
                if !height.known {
                    v.diag = R { lo: 2., hi: 4. };
                } else if height.present {
                    let q = (1u64 << height.digits) as f64;
                    let h = R {
                        lo: height.hi_word as f64 / q,
                        hi: (height.hi_word + 1) as f64 / q,
                    };
                    v.diag = R::point(3.5).add(h.scale(0.5));
                }
                fronts[j][0] = v.diag;
            } else if height.known {
                v.diag = v.diag.add(height.sink());
            } else {
                if !persistent {
                    u.certain_through = 2;
                    v.certain_through = 1;
                }
                v.diag = R { lo: 2., hi: 3. };
            }
            v.link(addr + 1, false);
            rows.push(u);
            rows.push(v);
            j += 1;
        });
        assert_eq!(j, read.len());
        Self {
            rows,
            slots: 3 + 6 * side.pow(3),
            third_solute: R::default(),
            fronts,
        }
    }
    fn advance(
        mut self,
        thresholds: [f64; 2],
        cost: &mut Cost,
        prefix_bytes: usize,
    ) -> Result<Prediction, Refusal> {
        self.propagate(thresholds, cost, prefix_bytes, Law::Fast)
    }
    fn propagate(
        &mut self,
        thresholds: [f64; 2],
        cost: &mut Cost,
        prefix_bytes: usize,
        law: Law,
    ) -> Result<Prediction, Refusal> {
        let prefix_bytes = prefix_bytes + self.fronts.capacity() * size_of::<[R; TICKS]>();
        let mut u = vec![R::default(); self.slots];
        let mut rhs = u.clone();
        let mut c = vec![R::point(1.); self.slots];
        cost.bytes = cost.bytes.max(
            self.rows.capacity() * size_of::<Row>()
                + (u.capacity() + c.capacity() + rhs.capacity()) * size_of::<R>()
                + prefix_bytes,
        );
        let mut p = R::point(0.25);
        let mut result = Prediction {
            gates: [NO_EVENT; 2],
            decision_ticks: TICKS - usize::from(law.hidden()),
            traps: [NO_EVENT; 2],
            mass: [R::default(); TICKS + 1],
            gate_mass: [[R::default(); TICKS + 1]; 2],
        };
        let rows = &mut self.rows;
        let mut trap_mass = [R::default(); 2];
        for t in 1..=TICKS {
            p = div(p.scale(8.), R::point(9.));
            let release = p.scale(0.125);
            let sinks = 1 + result.gates.iter().filter(|&&s| s < t).count();
            if sinks == 3 {
                // B is isolated. Trapped inventories cannot return.
                c[0] = div(c[0].add(release), R::point(4.));
                cost.updates += 1;
            } else {
                for r in rows.iter() {
                    let i = r.idx;
                    if r.live_through < t {
                        u[i] = R::default();
                        continue;
                    }
                    rhs[i] = c[i].add(release).add(R {
                        lo: 0.,
                        hi: r.exterior as f64 * 0.125 * LIMIT,
                    });
                    u[i] = R { lo: 0., hi: LIMIT };
                }
                // Finite interval Gauss-Seidel. Every individual update
                // must still contain the exact solve on every possible exterior.
                for _ in 0..SWEEPS {
                    let mut tighter = false;
                    for r in rows.iter() {
                        if r.live_through < t {
                            continue;
                        }
                        let i = r.idx;
                        let y = r.next(rhs[i], &u);
                        let lo = if t > r.certain_through {
                            0.
                        } else {
                            u[i].lo.max(y.lo)
                        };
                        let hi = u[i].hi.min(y.hi);
                        assert!(lo <= hi && hi.is_finite());
                        tighter |= lo > u[i].lo || hi < u[i].hi;
                        u[i] = R { lo, hi };
                        cost.updates += 1;
                    }
                    if !tighter {
                        break;
                    }
                }
                std::mem::swap(&mut c, &mut u);
                if t < TICKS && law.moving() {
                    for (history, site) in self.fronts.iter_mut().zip(rows[3..].chunks_exact_mut(3))
                    {
                        let v = &mut site[2];
                        if v.diag.hi > 3. {
                            let dose = c[v.idx];
                            v.diag = R {
                                // An unmeasured tip may have no intrinsic loss.
                                lo: if v.diag.lo == 2. {
                                    2.
                                } else {
                                    (v.diag.lo - dose.hi).next_down().max(3.)
                                },
                                hi: (v.diag.hi - dose.lo).next_up().max(3.),
                            };
                        }
                        history[t] = v.diag;
                        cost.front_updates += 1;
                    }
                }
            }
            if t == 3 {
                self.third_solute = c[0];
            }
            result.mass[t] =
                result.mass[t - 1].add(c[0].scale(if law.hidden() { 1. } else { sinks as f64 }));
            for a in 0..2 {
                let mut m = result.gate_mass[a][t - 1];
                if t <= result.gates[a] {
                    m = m.add(c[1 + a]);
                    if t > result.decision_ticks {
                        result.gate_mass[a][t] = m;
                        continue;
                    }
                    if m.lo >= thresholds[a] {
                        rows[1 + a].live_through = t;
                        result.gates[a] = t;
                    } else if m.hi >= thresholds[a] {
                        return Err(Refusal::Gate {
                            index: a,
                            tick: t,
                            range: m,
                        });
                    }
                }
                result.gate_mass[a][t] = m;
            }
            if let Law::Hidden(levels) = law {
                if t <= result.decision_ticks && t < result.cut() {
                    for a in 0..2 {
                        if t <= result.traps[a] {
                            let row = &mut rows[4 + 3 * a];
                            let m = trap_mass[a].add(c[row.idx]);
                            if m.lo >= levels[a] {
                                result.traps[a] = t;
                                row.live_through = t;
                            } else if m.hi >= levels[a] {
                                return Err(Refusal::Trap {
                                    index: a,
                                    tick: t,
                                    range: m,
                                });
                            }
                            trap_mass[a] = m;
                        }
                    }
                }
            }
        }
        Ok(result)
    }
}
/// Adaptive growing ball. Entry 0 is presence. Subsequent digits reveal
/// a binary expansion of 2−L only for present tips, MSB first.
pub fn observe(
    n: usize,
    thresholds: [f64; 2],
    width: f64,
    max_radius: usize,
    mut read: impl FnMut(Tip, usize) -> bool,
) -> Audit {
    assert!(n > 0 && n <= 1 << 20 && width > 0. && (1..=26).contains(&max_radius));
    assert!(thresholds.iter().all(|&x| x > 0. && x.is_finite()));
    let mut cost = Cost::default();
    let mut prefixes: Vec<Prefix> = vec![];
    let mut radius = 1;
    loop {
        let mut idx = 0;
        each(n, radius, |tip| {
            if prefixes.len() == idx {
                let present = read(tip, 0);
                prefixes.push(Prefix {
                    known: true,
                    present,
                    ..Prefix::default()
                });
                cost.presences += 1;
                cost.present += usize::from(present);
            }
            let z = &mut prefixes[idx];
            if z.present {
                while z.digits < radius * 2 {
                    z.digits += 1;
                    z.hi_word = (z.hi_word << 1) | u64::from(read(tip, z.digits));
                    cost.digits += 1;
                }
            }
            idx += 1;
        });
        assert_eq!(idx, prefixes.len());
        cost.passes += 1;
        cost.radius = radius;
        let ball = Ball::new(n, radius, &prefixes);
        let output = ball
            .advance(
                thresholds,
                &mut cost,
                prefixes.capacity() * size_of::<Prefix>(),
            )
            .and_then(|y| {
                if y.width() <= width {
                    Ok(y)
                } else {
                    Err(Refusal::Width(y.width()))
                }
            });
        if output.is_ok() || radius == max_radius {
            return Audit { cost, output };
        }
        radius = (radius * 2).min(max_radius);
    }
}

impl Ball {
    // Upper column uses pilot lower rates. Lower column uses unit sinks
    // everywhere. Artificial cut edges stay in the diagonal of BOTH solves.
    fn column(mut self, cost: &mut Cost, prefix_bytes: usize) -> Vec<R> {
        let prefix_bytes = prefix_bytes + self.fronts.capacity() * size_of::<[R; TICKS]>();
        for r in self.rows[3..].chunks_exact_mut(3) {
            r[2].diag.hi = if self.fronts.is_empty() { 3. } else { 4. };
        }
        let mut x = vec![R { lo: 0., hi: 1. }; self.slots];
        for _ in 0..SWEEPS {
            let mut changed = false;
            for r in &self.rows {
                let i = r.idx;
                let y = r.next(R::point(if i == 0 { 1. } else { 0. }), &x);
                let lo = x[i].lo.max(y.lo);
                let hi = x[i].hi.min(y.hi);
                assert!(lo <= hi);
                changed |= lo > x[i].lo || hi < x[i].hi;
                x[i] = R { lo, hi };
                cost.adjoint += 1;
                cost.updates += 1;
            }
            if !changed {
                break;
            }
        }
        let col: Vec<_> = self.rows[3..]
            .chunks_exact(3)
            .map(|r| x[r[2].idx])
            .collect();
        cost.bytes = cost.bytes.max(
            prefix_bytes
                + self.rows.capacity() * size_of::<Row>()
                + (x.capacity() + col.capacity()) * size_of::<R>(),
        );
        col
    }
}

// Each unread coordinate contributes at least w to first-step diameter.
// For a present tip, after presence + k digits a fraction 1/(2*(2^(k+1)-1))
// remains even with the prefix giving the smallest possible spread.
// Discarding all marginal gains past the 30th digit weakens the lower bound.
fn required(read: &[Prefix], weights: &[R], eps: f64, cost: &mut Cost) -> usize {
    let mut gains = Vec::new();
    for (x, w) in read.iter().zip(weights) {
        let coefficient = R::point(w.lo).scale(0.5);
        if x.known && x.present {
            gains.push(coefficient.scale(0.5).lo);
            for b in 1..=30 {
                let h = R::point(1. / (1u64 << b) as f64);
                let product = R::point(2. - 2. * h.lo).times(R::point(2. - h.lo));
                gains.push(coefficient.times(div(h, product)).lo);
            }
        } else {
            // Even if the true status is unknown, full diameter is
            // unavoidable before the first query. Allow free detail after.
            gains.push(coefficient.lo);
        }
    }
    necessary(gains, eps, cost)
}
fn necessary(mut gains: Vec<f64>, eps: f64, cost: &mut Cost) -> usize {
    cost.diagnostic_bytes = cost
        .diagnostic_bytes
        .max(gains.capacity() * size_of::<f64>());
    gains.sort_unstable_by(f64::total_cmp);
    let mut s = R::default();
    for (i, &x) in gains.iter().enumerate() {
        s = s.add(R::point(x));
        if s.lo > eps {
            return gains.len() - i;
        }
    }
    0
}

/// Adaptive influence-based geometry queries. In contrast to observe,
/// a simulated row can remain speculative even inside the active ball.
/// All policy decisions are proposals. The forward enclosure alone decides.
pub fn adaptive(
    n: usize,
    thresholds: [f64; 2],
    width: f64,
    max_radius: usize,
    mut read: impl FnMut(Tip, usize) -> bool,
) -> Audit {
    assert!(n > 0 && n <= 1 << 20 && width > 0. && (1..=26).contains(&max_radius));
    assert!(thresholds.iter().all(|&x| x > 0. && x.is_finite()));
    let mut prefixes: Vec<Prefix> = vec![];
    let mut cost = Cost::default();
    let mut radius = 1;
    loop {
        cost.radius = radius;
        cost.passes += 1;
        let p = (2 * radius + 8).min(52);
        let pilot = radius.ilog2() as usize + 4;
        let mut count = 0;
        each(n, radius, |_| count += 1);
        prefixes.resize(count, Prefix::default());
        let bytes = prefixes.capacity() * size_of::<Prefix>();
        let mut weights = vec![];
        for phase in 0..2 {
            drop(weights);
            weights = Ball::new(n, radius, &prefixes).column(&mut cost, bytes);
            let mut j = 0;
            each(n, radius, |tip| {
                let z = &mut prefixes[j];
                let k = weights[j].hi;
                j += 1;
                if phase == 0 && !z.known && k * (1u64 << p) as f64 >= 1. {
                    z.present = read(tip, 0);
                    z.known = true;
                    cost.presences += 1;
                    cost.present += usize::from(z.present);
                }
                if z.known && z.present {
                    let goal = if phase == 0 {
                        pilot
                    } else {
                        ((p as f64 + k.log2()).ceil() as usize).min(52)
                    };
                    while z.digits < goal {
                        z.digits += 1;
                        z.hi_word = (z.hi_word << 1) | u64::from(read(tip, z.digits));
                        cost.digits += 1;
                    }
                }
            });
        }
        let occupied = bytes + weights.capacity() * size_of::<R>();
        let output = Ball::new(n, radius, &prefixes)
            .advance(thresholds, &mut cost, occupied)
            .and_then(|y| {
                if y.width() <= width {
                    Ok(y)
                } else {
                    Err(Refusal::Width(y.width()))
                }
            });
        if output.is_ok() || radius == max_radius {
            cost.mandatory = required(&prefixes, &weights, width, &mut cost);
            if output.is_ok() {
                assert!(cost.mandatory <= cost.bits());
            }
            return Audit { cost, output };
        }
        radius = (radius + if radius < 4 { 1 } else { 2 }).min(max_radius);
    }
}

#[cfg(test)]
mod front_bounds {
    use super::*;
    // Repeated three-row column, solved directly from the two end rows.
    fn positive_sub(x: R, y: R) -> R {
        R {
            lo: (x.lo - y.hi).next_down().max(0.),
            hi: (x.hi - y.lo).next_up().max(0.),
        }
    }
    #[test]
    fn extinction_and_bulk() {
        for b in [2., 3.] {
            let mut x = [R::point(1.); 3];
            let mut p = R::point(0.25);
            let mut sum = R::default();
            let mut heights = [R::default(); 6];
            for height in &mut heights {
                *height = positive_sub(R::point(1.), sum);
                let a = R::point(3.).add(*height);
                let b = R::point(b);
                p = div(p.scale(8.), R::point(9.));
                let [f, u, v] = x.map(|y| y.add(p.scale(0.125)));
                let rhs = u.add(div(f, b)).add(div(v, a));
                let denom =
                    positive_sub(R::point(3.), div(R::point(1.), b).add(div(R::point(1.), a)));
                let mid = div(rhs, denom);
                x = [div(f.add(mid), b), mid, div(v.add(mid), a)];
                sum = sum.add(x[2]);
                if b.lo == 2. && height.contains(46495. / 206226.) {
                    assert!(sum.contains(1. + 14021024150. / 300410754669.));
                    assert!(sum.lo > 1.0466);
                    assert!(34.53125 / (sum.lo - 1.) < 750.);
                }
                if b.lo == 3. && height.contains(0.05087756072190826) {
                    assert!(sum.lo > 1.033);
                }
            }
            eprintln!("base {b} initial heights={heights:?}");
            if b == 2. {
                assert!(heights[1].contains(44. / 81.) && heights[2].contains(46495. / 206226.));
                assert_eq!(heights[3].hi, 0.);
            } else {
                assert!(heights[4].contains(0.05087756072190826));
                assert_eq!(heights[5].hi, 0.);
            }
        }
    }
    #[test]
    fn sharp_extinction() {
        let mut p = R::point(0.25);
        let (mut a, mut b) = ([R::point(1.); 3], [R::point(1.); 3]);
        let (mut da, mut db) = (R::default(), R::default());
        let mut witness = a;
        let mut dw = R::default();
        for t in 1..=4 {
            p = div(p.scale(8.), R::point(9.));
            let column = |old: [R; 3], dose: R, base: f64, inlet: R| {
                let [f, u, v] = old.map(|y| y.add(p.scale(0.125)));
                let f = f.add(inlet);
                let h = positive_sub(R::point(1.), dose);
                let b = R::point(base);
                let a = R::point(3.).add(h);
                let right = u.add(div(f, b)).add(div(v, a));
                let mid = div(
                    right,
                    positive_sub(R::point(3.), div(R::point(1.), b).add(div(R::point(1.), a))),
                );
                [div(f.add(mid), b), mid, div(v.add(mid), a)]
            };
            a = column(
                a,
                da,
                3.,
                if t == 1 {
                    div(R::point(37.), R::point(108.))
                } else {
                    R::default()
                },
            );
            b = column(b, db, 17. / 8., a[0].scale(0.125));
            // n=1, both heights 1, both gates close at tick one.
            // Their first concentration is <=37/48, then input is zero.
            witness = column(
                witness,
                dw,
                3.,
                if t == 1 {
                    div(R::point(37.), R::point(48.))
                } else {
                    R::default()
                },
            );
            dw = dw.add(witness[2]);
            if t == 3 {
                assert!(dw.hi < 0.94);
            }
            assert!(b[0].lo > a[0].hi);
            da = da.add(a[2]);
            db = db.add(b[2]);
            eprintln!("sharp {t} feeder={da:?} other={db:?}");
            if t == 3 {
                assert!(da.lo > 0.875 && db.lo > 1.);
            }
        }
        assert!(da.lo > 1.);
    }
    #[test]
    fn fixed_threshold_bracket() {
        for (law, h) in [(Law::Hidden([16.; 2]), 299. / 512.), (Law::Fast, 39. / 64.)] {
            let first = |one: bool| {
                let mut prefixes = vec![];
                each(4, 3, |tip| {
                    prefixes.push(Prefix {
                        present: true,
                        known: true,
                        digits: 52,
                        hi_word: if one && tip == [0; 4] {
                            (1u64 << 52) - 1
                        } else {
                            0
                        },
                    })
                });
                let mut ball = Ball::build(4, 3, &prefixes, law);
                ball.propagate([16.; 2], &mut Cost::default(), 0, law)
                    .unwrap()
                    .gate_mass[0][1]
            };
            let (lower, upper) = (first(false), first(true));
            eprintln!("{law:?} first={lower:?}, {upper:?} threshold={h}");
            assert!(lower.lo > h && h > upper.hi);
        }
    }
}
