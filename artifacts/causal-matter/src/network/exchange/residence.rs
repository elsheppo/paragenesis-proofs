//! Continuous diffusion on each moving liquid connector, discrete time.
//! See TRANSIENT.md. No spatial samples in the reader.
use super::*;

pub mod bundle;
pub mod codec;
pub mod curvature;
pub mod fold;
pub mod history;

const ONE: R = R { lo: 1., hi: 1. };
fn hull(a: R, b: R) -> R {
    R {
        lo: a.lo.min(b.lo),
        hi: a.hi.max(b.hi),
    }
}
fn tighten(v: &mut R, b: R) -> bool {
    let old = *v;
    v.lo = v.lo.max(b.lo);
    v.hi = v.hi.min(b.hi);
    assert!(v.lo <= v.hi && v.hi.is_finite());
    old.lo != v.lo || old.hi != v.hi
}
fn cap(a: R, b: R) -> R {
    R {
        lo: a.lo.min(b.lo),
        hi: a.hi.min(b.hi),
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Kernel {
    /// Positive current diagonal and magnitude of the negative cross term.
    pub a: R,
    pub b: R,
    /// Magnitudes of the two negative delayed terms, indexed by lag. Slot zero unused.
    pub same: [R; TICKS],
    pub far: [R; TICKS],
    /// Inventory per unit area from either endpoint, indexed by age.
    pub held: [R; TICKS],
}

impl Kernel {
    pub fn new(sigma: f64) -> Self {
        assert!((0.0..=9.).contains(&sigma));
        let mut m = Self {
            a: ONE,
            b: ONE,
            same: [R::default(); TICKS],
            far: [R::default(); TICKS],
            held: [R::default(); TICKS],
        };
        if sigma == 0. {
            return m;
        }
        // Absolute coefficients for cosh sqrt(q), sinh sqrt(q)/sqrt(q),
        // q = sigma (1-z). Signs alternate. Bound the tail after 40.
        let mut f = [R::default(); TICKS];
        let mut s = f;
        let mut term = ONE;
        for j in 0..=40 {
            let mut choose = 1u64;
            for k in 0..=j.min(TICKS - 1) {
                let c = term.scale(choose as f64);
                f[k] = f[k].add(c);
                s[k] = s[k].add(div(c, R::point((2 * j + 1) as f64)));
                choose = choose * ((j - k) as u64) / (k as u64 + 1);
            }
            term = div(
                term.scale(sigma),
                R::point(((2 * j + 1) * (2 * j + 2)) as f64),
            );
        }
        for c in f.iter_mut().chain(&mut s) {
            c.hi = (c.hi + 1e-65).next_up()
        }
        m.a = div(f[0], s[0]);
        m.b = div(ONE, s[0]);
        m.held[0] = excess(m.a, m.b);
        // Signed series division with two positive accumulators.
        // -a_k = (-F_k + sum S_j a_{k-j})/S_0,
        //  b_k = (      - sum S_j b_{k-j})/S_0.
        for k in 1..TICKS {
            let mut near = [R::default(); 2];
            let mut far = near;
            near[(k + 1) % 2] = f[k];
            for (j, &val) in s.iter().enumerate().take(k + 1).skip(1) {
                let sign = (j + usize::from(k != j)) % 2;
                near[sign] = near[sign].add(val.times(if k == j { m.a } else { m.same[k - j] }));
                let sign = (j + 1) % 2;
                far[sign] = far[sign].add(val.times(if k == j { m.b } else { m.far[k - j] }));
            }
            m.same[k] = div(excess(near[0], near[1]), s[0]);
            m.far[k] = div(excess(far[0], far[1]), s[0]);
            m.held[k] = excess(m.held[k - 1], m.same[k].add(m.far[k]));
        }
        m
    }
    fn diagonal(&self, h: R) -> R {
        let at = |v: f64| R::point(4.).add(self.a.scale(v));
        let val = |v| excess(at(v), R::point(v).scale(2.));
        hull(val(h.lo), val(h.hi))
    }
    // Schur correction to the fixed bank diagonal. Do not subtract
    // unrelated interval endpoints when assembling the constant four.
    fn reduced(&self, h: R) -> R {
        let d = self.diagonal(h);
        let link = self.b.times(h);
        excess(d, link.times(div(link, d)))
    }
}

#[derive(Clone, Copy, Debug)]
pub enum Motion {
    Feedback {
        sigma: f64,
        theta: f64,
        speed: f64,
    },
    /// Calibrated experiment with uniform residual after the first solve.
    Fold {
        residual: f64,
        reset: Reset,
    },
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reset {
    Keep,
    /// Retire the satellite's solute after tick one, leave its precursor.
    Satellite,
    /// As above, plus retire the residual dissolved profile at tick one.
    Both,
}
impl Motion {
    fn kernel(self) -> Kernel {
        match self {
            Self::Feedback {
                sigma,
                theta,
                speed,
            } => {
                assert!(theta >= 0. && theta.is_finite() && (0.0..=1.).contains(&speed));
                Kernel::new(sigma)
            }
            Self::Fold { residual, .. } => {
                assert!((0.0..=0.25).contains(&residual));
                Kernel::new(fold::SIGMA)
            }
        }
    }
}

#[derive(Debug, Clone, Copy, Default)]
pub struct Ledger {
    pub nodes: R,
    pub precursor: R,
    pub lumen: R,
    pub gates: R,
    pub swept_liquid: R,
    pub retired: R,
    pub swept_solid: R,
    /// Every other deposit including exposed contacts.
    pub deposits: R,
}
impl Ledger {
    pub fn total(&self) -> R {
        [
            self.nodes,
            self.precursor,
            self.lumen,
            self.gates,
            self.swept_liquid,
            self.retired,
            self.swept_solid,
            self.deposits,
        ]
        .into_iter()
        .fold(R::default(), R::add)
    }
}
#[derive(Debug)]
pub struct Record {
    pub prediction: Prediction,
    /// Only on complete banks. Exterior exchange has no certified ledger.
    pub balances: Option<[Ledger; TICKS + 1]>,
    pub first_pair: [R; 2],
    /// Including tick zero. Sorted in diamond order, see network::each.
    pub heights: Vec<[R; TICKS + 1]>,
    pub updates: usize,
}
#[derive(Default, Clone)]
struct Column {
    ends: [[R; 2]; TICKS + 1],
    load: R,
    ratio: R,
    d: R,
}
impl Column {
    fn delayed(&self, k: &Kernel, t: usize) -> [R; 2] {
        let mut f = [R::default(); 2];
        for age in 1..t {
            let e = self.ends[t - age];
            for j in 0..2 {
                f[j] = f[j]
                    .add(k.same[age].times(e[j]))
                    .add(k.far[age].times(e[1 - j]));
            }
        }
        f
    }
    fn inventory(&self, k: &Kernel, t: usize) -> R {
        (0..t).fold(R::default(), |s, age| {
            let e = self.ends[t - age];
            s.add(k.held[age].times(e[0].add(e[1])))
        })
    }
}
struct Tubes {
    geom: Patch,
    columns: Vec<Column>,
    mode: Motion,
    k: Kernel,
    ceiling: f64,
}
fn empty() -> Prediction {
    Prediction {
        gates: [NO_EVENT; 2],
        traps: [NO_EVENT; 2],
        decision_ticks: TICKS,
        mass: [R::default(); TICKS + 1],
        gate_mass: [[R::default(); TICKS + 1]; 2],
    }
}
// Both ends are eliminated spatially, then the satellite unknown is
// eliminated algebraically. History on extant streamlines is NOT rescaled.
impl Tubes {
    fn new(n: usize, radius: usize, prefix: &[Prefix], mode: Motion, cost: &mut Cost) -> Self {
        let mut geom = Patch::new(n, radius, prefix, cost, 0);
        let k = mode.kernel();
        let mut ceiling = MAX;
        if let Motion::Fold { .. } = mode {
            ceiling = 5.;
            let [bank, sat, core] = fold::initial(&k);
            geom.c[..3].fill(core);
            for (p, r) in geom.pairs.iter_mut().zip(&geom.rows[3..]) {
                p.c = sat;
                geom.c[r.idx] = bank;
            }
        }
        let columns = vec![Column::default(); prefix.len()];
        Self {
            geom,
            columns,
            mode,
            k,
            ceiling,
        }
    }
    fn solve(&mut self, t: usize, release: R, cost: &mut Cost) {
        let g = &mut self.geom;
        g.u.fill(R::default());
        for (j, r) in g.rows.iter_mut().enumerate() {
            if r.live_through < t {
                continue;
            }
            let i = r.idx;
            g.u[i] = R {
                lo: 0.,
                hi: self.ceiling,
            };
            let mut b = g.c[i].add(release).add(R {
                lo: 0.,
                hi: r.exterior as f64 * 0.125 * self.ceiling,
            });
            if j >= 3 {
                let p = &g.pairs[j - 3];
                let col = &mut self.columns[j - 3];
                let [left, right] = col.delayed(&self.k, t);
                col.load = p.c.add(release).add(p.h.times(right));
                col.d = self.k.diagonal(p.h);
                col.ratio = div(self.k.b.times(p.h), col.d);
                b = b.add(p.h.times(left)).add(col.ratio.times(col.load));
                r.diag = R::point(p.fixed - 4.).add(self.k.reduced(p.h));
            }
            g.rhs[i] = b;
        }
        relax(g, t, cost);
    }
    fn run(
        &mut self,
        thresholds: [f64; 2],
        complete: bool,
        cost: &mut Cost,
    ) -> Result<Record, Refusal> {
        assert!(thresholds.iter().all(|v| v.is_finite() && *v > 0.));
        let mut y = empty();
        let mut heights = vec![[R::default(); TICKS + 1]; self.geom.pairs.len()];
        let mut book = [Ledger::default(); TICKS + 1];
        let mut prec = R::point(0.25);
        let mut first_pair = [R::default(); 2];
        for r in &self.geom.rows {
            book[0].nodes = book[0].nodes.add(self.geom.c[r.idx]);
        }
        for (v, p) in heights.iter_mut().zip(&self.geom.pairs) {
            book[0].nodes = book[0].nodes.add(p.c);
            v[0] = p.h;
        }
        let count = 3 + 2 * self.geom.pairs.len();
        book[0].precursor = prec.scale(count as f64);
        for t in 1..=TICKS {
            prec = div(prec.scale(8.), R::point(9.));
            let mut acct = book[t - 1];
            acct.nodes = R::default();
            acct.lumen = R::default();
            let sinks = y.gates.iter().filter(|&&v| v < t).count();
            self.solve(t, prec.scale(0.125), cost);
            let g = &mut self.geom;
            let take = g.c[0].scale((1 + sinks) as f64);
            y.mass[t] = y.mass[t - 1].add(take);
            acct.deposits = acct.deposits.add(take);
            acct.nodes = g.c[0];
            for (a, &limit) in thresholds.iter().enumerate() {
                let mut v = y.gate_mass[a][t - 1];
                if t <= y.gates[a] {
                    let u = g.c[1 + a];
                    acct.deposits = acct.deposits.add(u);
                    v = v.add(u);
                    if v.lo >= limit {
                        y.gates[a] = t;
                        g.rows[1 + a].live_through = t;
                        acct.gates = acct.gates.add(u).add(prec);
                    } else if v.hi >= limit {
                        return Err(Refusal::Gate {
                            index: a,
                            tick: t,
                            range: v,
                        });
                    } else {
                        acct.nodes = acct.nodes.add(u);
                    }
                }
                y.gate_mass[a][t] = v;
            }
            let gone = y.gates.iter().filter(|&&v| v <= t).count();
            acct.precursor = prec.scale((count - gone) as f64);
            for (j, (((p, r), col), hh)) in g
                .pairs
                .iter_mut()
                .zip(&g.rows[3..])
                .zip(&mut self.columns)
                .zip(&mut heights)
                .enumerate()
            {
                let bank = g.c[r.idx];
                p.c = div(col.load, col.d).add(col.ratio.times(bank));
                col.ends[t] = [bank, p.c];
                if j == 0 && t == 1 {
                    first_pair = col.ends[t]
                }
                let held = col.inventory(&self.k, t);
                let s = bank.add(p.c);
                let mut loss = excess(ONE, p.h).times(s).scale(2.);
                if r.count[0] > 0 && g.rows[r.unit[0]].live_through < t {
                    loss = loss.add(bank);
                }
                let (advance, left) = match self.mode {
                    Motion::Feedback { theta, speed, .. } => {
                        let proposal = cap(
                            ONE,
                            cap(
                                s,
                                R::point(0.125).add(excess(s, R::point(theta)).scale(20.)),
                            ),
                        )
                        .scale(speed);
                        (cap(proposal, p.h), excess(p.h, proposal))
                    }
                    Motion::Fold { residual, .. } if t == 1 => {
                        // The calibrated first bank value is at least one.
                        (excess(p.h, R::point(residual)), R::point(residual))
                    }
                    _ => (R::default(), p.h),
                };
                acct.swept_solid = acct.swept_solid.add(advance);
                acct.swept_liquid = acct.swept_liquid.add(advance.times(held));
                acct.deposits = acct.deposits.add(loss).add(excess(s, advance));
                p.h = left;
                hh[t] = left;
                if t == 1
                    && matches!(
                        self.mode,
                        Motion::Fold {
                            reset: Reset::Satellite | Reset::Both,
                            ..
                        }
                    )
                {
                    acct.retired = acct.retired.add(p.c);
                    p.c = R::default();
                }
                if t == 1
                    && matches!(
                        self.mode,
                        Motion::Fold {
                            reset: Reset::Both,
                            ..
                        }
                    )
                {
                    acct.retired = acct.retired.add(left.times(held));
                    col.ends[t] = [R::default(); 2];
                } else {
                    acct.lumen = acct.lumen.add(left.times(held));
                }
                acct.nodes = acct.nodes.add(bank).add(p.c);
                cost.front_updates += 1;
            }
            book[t] = acct;
        }
        Ok(Record {
            prediction: y,
            balances: complete.then_some(book),
            first_pair,
            heights,
            updates: cost.updates,
        })
    }
}
fn relax(g: &mut Patch, t: usize, cost: &mut Cost) {
    for _ in 0..SWEEPS {
        let mut changed = false;
        for r in &g.rows {
            if r.live_through < t {
                continue;
            }
            let v = r.next(g.rhs[r.idx], &g.u);
            changed |= tighten(&mut g.u[r.idx], v);
            cost.updates += 1;
        }
        if !changed {
            break;
        }
    }
    std::mem::swap(&mut g.u, &mut g.c);
}
/// Full tubes with x in closed intervals. Site order x + n*(y+n*(z+n*arm)).
pub fn enclose(n: usize, x: &[R], thresholds: [f64; 2], mode: Motion) -> Result<Record, Refusal> {
    assert!((1..=64).contains(&n) && x.len() == 2 * n.pow(3));
    let mut cost = Cost::default();
    let radius = 3 * (n - 1) + 1;
    let mut tubes = Tubes::new(
        n,
        radius,
        &vec![Prefix::default(); x.len()],
        mode,
        &mut cost,
    );
    let mut i = 0;
    each(n, radius, |[a, j, y, z]| {
        let v = x[j + n * (y + n * (z + n * a))];
        assert!(0. <= v.lo && v.lo <= v.hi && v.hi <= 1.);
        let mut h = ONE.add(v).scale(0.5);
        h.lo = h.lo.max(0.5);
        h.hi = h.hi.min(1.);
        tubes.geom.pairs[i].h = h;
        i += 1;
    });
    tubes.run(thresholds, true, &mut cost)
}

// One grounded column for the current upper geometry or a common height.
fn weights(g: &mut Patch, k: &Kernel, common: Option<f64>, cost: &mut Cost) -> Vec<R> {
    g.u.fill(R::default());
    g.rhs.fill(R::default());
    g.rhs[0] = ONE;
    for (j, r) in g.rows.iter_mut().enumerate() {
        g.u[r.idx] = R { lo: 0., hi: 1. };
        if j >= 3 {
            let h = common.unwrap_or(g.pairs[j - 3].h.hi);
            r.diag = R::point(g.pairs[j - 3].fixed - 4.).add(k.reduced(R::point(h)));
        }
    }
    let base = cost.updates;
    relax(g, 1, cost);
    cost.adjoint += cost.updates - base;
    g.rows[3..].iter().map(|r| g.c[r.idx]).collect()
}
#[derive(Debug)]
pub struct Reading {
    pub bits: usize,
    pub passes: usize,
    pub radius: usize,
    pub row_updates: usize,
    pub checked: Result<Prediction, Refusal>,
}
/// Charged adaptive binary reader. The early linear weight is a proposal
/// outside the low-storage regime. Only a complete enclosure authorizes a stop.
pub fn predict(
    n: usize,
    limits: [f64; 2],
    mode: Motion,
    width: f64,
    mut read: impl FnMut(Tip, usize) -> bool,
) -> Reading {
    assert!((1..=1 << 20).contains(&n) && width > 0. && width.is_finite());
    let mut cost = Cost::default();
    let mut prefix = vec![];
    let mut level = (-width.log2()).clamp(1., 52.);
    level += 3. * (level / 5.).clamp(1., n as f64).log2();
    let k = mode.kernel();
    let full = 3 * (n - 1) + 1;
    let mut through = 1usize;
    loop {
        let radius = full.min(26).min(level as usize / 3 + 2);
        let mut count = 0;
        each(n, radius, |_| count += 1);
        prefix.resize(count, Prefix::default());
        cost.passes += 1;
        let (h, linear) = match mode {
            Motion::Fold { residual, reset } => {
                assert!(limits.iter().all(|v| [0.75, 1.125].contains(v)));
                let late = limits.contains(&1.125);
                (
                    Some(if late { residual } else { 0.5 }),
                    if late && reset != Reset::Both {
                        residual
                    } else {
                        0.
                    },
                )
            }
            Motion::Feedback { .. } => (None, 1.),
        };
        let w = weights(
            &mut Patch::new(n, radius, &prefix, &mut cost, 0),
            &k,
            h,
            &mut cost,
        );
        let mut i = 0;
        each(n, radius, |tip| {
            let base = level + w[i].hi.log2();
            let target = match mode {
                Motion::Feedback { speed, .. } => {
                    let r = tip[1..].iter().sum::<usize>() as f64;
                    base + (through - 1) as f64 * (1. + r.min(speed.recip() - 1.) / 240.).log2()
                }
                Motion::Fold { .. } => (0.5 * base).max(base + linear.log2()),
            };
            let z = &mut prefix[i];
            while z.digits < (target.ceil() as usize).min(52) {
                z.digits += 1;
                z.hi_word = 2 * z.hi_word + u64::from(read(tip, z.digits));
                cost.digits += 1;
            }
            i += 1;
        });
        let attempt = match mode {
            Motion::Feedback { .. } => Tubes::new(n, radius, &prefix, mode, &mut cost)
                .run(limits, false, &mut cost)
                .map(|a| a.prediction),
            Motion::Fold { residual, reset } => Ok(fold::centered(
                n, radius, &prefix, limits, residual, reset, &mut cost,
            )),
        };
        let checked = match attempt {
            Ok(y) if y.width() > width => {
                through = y.cut().min(TICKS);
                Err(Refusal::Width(y.width()))
            }
            Err(Refusal::Gate { index, tick, range }) => {
                through = tick;
                Err(Refusal::Gate { index, tick, range })
            }
            v => v,
        };
        if checked.is_ok()
            || level >= 108.
            || (radius == full.min(26) && prefix.iter().all(|p| p.digits == 52))
        {
            return Reading {
                bits: cost.bits(),
                passes: cost.passes,
                radius,
                row_updates: cost.updates,
                checked,
            };
        }
        level += match checked {
            Err(Refusal::Width(v)) => (v / width).log2().clamp(0.5, 6.),
            _ => 2.,
        };
    }
}
