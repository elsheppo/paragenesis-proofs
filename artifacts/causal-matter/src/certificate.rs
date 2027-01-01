//! A sufficient test for leaving surface physics unread. See CUT.md.
use crate::carpet::Carpet;
use crate::influence::{Slice, Template};
use crate::reactor::{Event, World, FLUID, WALL};

#[derive(Clone, Copy, Default, Debug)]
pub struct Range {
    pub lo: f64,
    pub hi: f64,
}
impl Range {
    pub fn width(self) -> f64 {
        if self.hi == self.lo {
            0.
        } else {
            (self.hi - self.lo).next_up()
        }
    }
    pub fn mid(self) -> f64 {
        self.lo + 0.5 * self.width()
    }
    pub fn contains(self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }
    pub(crate) fn point(x: f64) -> Self {
        Self { lo: x, hi: x }
    }
    pub(crate) fn add(self, y: Self) -> Self {
        if y.hi == 0. {
            return self;
        }
        if self.hi == 0. {
            return y;
        }
        Self {
            lo: (self.lo + y.lo).next_down().max(0.),
            hi: (self.hi + y.hi).next_up(),
        }
    }
    pub(crate) fn scale(self, k: f64) -> Self {
        assert!(k >= 0.);
        if self.hi == 0. || k == 0. {
            return Self::default();
        }
        Self {
            lo: (self.lo * k).next_down().max(0.),
            hi: (self.hi * k).next_up(),
        }
    }
    pub(crate) fn times(self, y: Self) -> Self {
        if self.hi == 0. || y.hi == 0. {
            return Self::default();
        }
        Self {
            lo: (self.lo * y.lo).next_down().max(0.),
            hi: (self.hi * y.hi).next_up(),
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub enum SurfaceBound {
    Secant,
    Variance,
    Split,
}
#[derive(Clone, Copy, Debug)]
pub struct Request {
    pub levels: u32,
    pub start: u32,
    /// Absolute tolerance on the width of cumulative B deposition, every tick.
    pub width: f64,
    /// Only retain events which are still in fluid communication with B.
    pub downstream: bool,
    pub method: SurfaceBound,
    /// Tighten undecided comparisons by solving the two mixed corners.
    pub sharp: bool,
}
impl Request {
    pub fn new(levels: u32) -> Self {
        Self {
            levels,
            start: 4,
            width: 0.05,
            downstream: false,
            method: SurfaceBound::Secant,
            sharp: false,
        }
    }
}
#[derive(Debug)]
pub struct Proof {
    pub seed: u64,
    pub levels: u32,
    /// Cumulative unscaled exposure after each tick that can add deposit.
    pub exposure: Vec<Vec<(usize, Range)>>,
    pub events: Vec<Event>,
    pub last_route: Option<usize>,
    pub seal: [Option<usize>; 2],
    pub right_mass: Vec<Range>,
    /// Up to the final tick or the last tick before this site was pruned.
    pub absorbed: Vec<Range>,
    /// Zero marks an unread site. Cached entries may include speculative reads.
    pub rates: Vec<Range>,
    pub depth: Vec<u32>,
    pub passes: usize,
    pub cleared: usize,
    pub corners: usize,
    pub ambiguities: Vec<usize>,
    pub patches: u64,
    pub fluid_ticks: usize,
    pub ignored_ticks: usize,
    pub first_pruned: Vec<usize>,
}
impl Proof {
    pub fn max_width(&self) -> f64 {
        self.right_mass.iter().map(|m| m.width()).fold(0., f64::max)
    }
}
#[derive(Debug)]
pub struct Unresolved {
    pub tick: usize,
    pub site: Option<usize>,
    pub bounds: Range,
    pub passes: usize,
}
struct Chemistry {
    low: Vec<f64>,
    high: Vec<f64>,
    dl: Vec<f64>,
    dh: Vec<f64>,
    bl: Vec<f64>,
    bh: Vec<f64>,
    solver: crate::flux::Solver,
}
impl Chemistry {
    fn new(w: &World, precursor: bool) -> Self {
        let n = w.cells.len();
        let low: Vec<_> = (0..n)
            .map(|i| {
                if precursor {
                    w.initial_p(i)
                } else {
                    w.initial_c(i)
                }
            })
            .collect();
        Self {
            high: low.clone(),
            low,
            dl: vec![0.; n],
            dh: vec![0.; n],
            bl: vec![0.; n],
            bh: vec![0.; n],
            solver: w.solver(if precursor { 0.42 } else { 1. }),
        }
    }
    fn get(&self, i: usize) -> Range {
        Range {
            lo: self.low[i],
            hi: self.high[i],
        }
    }
    fn put(&mut self, i: usize, d: Range, b: Range) {
        self.dl[i] = d.lo;
        self.dh[i] = d.hi;
        self.bl[i] = b.lo;
        self.bh[i] = b.hi;
    }
    fn step(&mut self, active: &[bool], tol: f64) {
        self.solver.enclose(
            active,
            [&self.dl, &self.dh],
            [&self.bl, &self.bh],
            &mut self.low,
            &mut self.high,
            tol,
        );
    }
}

/// Components which can never reach B again, since sites can only disappear.
fn transport_links(w: &World) -> Vec<Vec<usize>> {
    let mut links = vec![vec![]; w.cells.len()];
    for e in &w.edge {
        links[e.i].push(e.j);
        links[e.j].push(e.i);
    }
    links
}
pub fn reaches_b(w: &World, state: &[u8]) -> Vec<bool> {
    connected_to_b(w, state, &transport_links(w))
}
fn connected_to_b(w: &World, state: &[u8], links: &[Vec<usize>]) -> Vec<bool> {
    let mut seen = vec![false; state.len()];
    let mut stack = Vec::new();
    for (i, &b) in w.right.iter().enumerate() {
        if b && state[i] == FLUID {
            seen[i] = true;
            stack.push(i);
        }
    }
    while let Some(i) = stack.pop() {
        for &j in &links[i] {
            if state[j] == FLUID && !seen[j] {
                seen[j] = true;
                stack.push(j);
            }
        }
    }
    seen
}

impl World {
    fn load(&self, t: usize, p: &Chemistry) -> Vec<Range> {
        self.cells
            .iter()
            .enumerate()
            .map(|(i, cell)| {
                Range::point(self.feed[i])
                    .scale(self.case.bath(t))
                    .add(p.get(i).scale(self.case.release).scale(cell.volume))
            })
            .collect()
    }
    /// Rebuild a conditional sequence of operators from a proposed ledger.
    /// Does not itself certify that a changed rate will follow that ledger.
    pub fn template(&self, events: &[Event]) -> Template<'_> {
        let mut state = self.initial.clone();
        let mut p = Chemistry::new(self, true);
        let mut steps = Vec::new();
        let mut changes = events.iter().peekable();
        for t in 0..self.case.steps {
            let f = self.front(&state);
            for (i, cell) in self.cells.iter().enumerate() {
                let v = Range::point(cell.volume);
                p.put(
                    i,
                    v.add(v.scale(self.case.release)),
                    p.get(i).scale(cell.volume),
                );
            }
            p.step(&f.active, 1e-12);
            while changes.peek().is_some_and(|e| e.tick == t + 1) {
                let e = changes.next().unwrap();
                assert!(
                    state[e.site] == FLUID
                        && f.parent[e.site] == e.parent
                        && state[e.parent] == e.grain
                );
                state[e.site] = e.grain;
            }
            steps.push(Slice {
                active: f.active,
                q: f.q,
                load: self.load(t, &p),
            });
        }
        assert!(changes.next().is_none());
        Template {
            w: self,
            steps,
            port: None,
        }
    }
    pub fn certify(&self, r: Request) -> Result<Proof, Unresolved> {
        self.certify_impl(r, None)
    }
    /// Single test before deciding whether to materialize a coupled
    /// compartment. The membrane admits both solutes but excludes grains.
    /// The unknown side may have arbitrary nonnegative internal diffusion,
    /// changing active masks and competing sinks, with the same concentration
    /// ceilings, conversion law and no other route back to the host.
    pub fn screen(&self, r: Request, site: usize, g: f64) -> Result<Proof, Unresolved> {
        assert!(g >= 0. && g.is_finite() && self.initial[site] == FLUID);
        self.certify_impl(r, Some((site, g)))
    }
    fn certify_impl(&self, r: Request, port: Option<(usize, f64)>) -> Result<Proof, Unresolved> {
        assert!(r.levels <= 32 && r.width > 0.);
        let n = self.cells.len();
        let links = if r.downstream {
            transport_links(self)
        } else {
            vec![]
        };
        let mut depth = vec![r.start.min(r.levels); n];
        let mut last_depth = vec![None; n];
        let mut rates = vec![Range::default(); n];
        let mut patches = 0;
        let mut ambiguities = Vec::new();
        let mut fluid_ticks = 0;
        let mut ignored_ticks = 0;
        let mut corners = 0;
        let mut cleared = 0;
        let mut tol = 1e-12;
        for pass in 1.. {
            let mut tape = Template {
                w: self,
                steps: Vec::new(),
                port,
            };
            let mut state = self.initial.clone();
            let (mut p_max, mut c_max) = (0.91f64, 0.82f64);
            let mut first_pruned = vec![usize::MAX; n];
            let mut seal = [None; 2];
            let mut last_route = None;
            let mut events = Vec::new();
            let mut right_mass = vec![Range::default()];
            let mut m = vec![Range::default(); n];
            let mut exposure: Vec<Vec<(usize, Range)>> = vec![vec![]; n];
            let mut c = Chemistry::new(self, false);
            let mut p = Chemistry::new(self, true);
            let mut ambiguous = Vec::new();
            let mut too_wide = None;
            let mut b_scores = vec![0.; n];
            for t in 0..self.case.steps {
                p_max = (p_max / (1. + self.case.release).next_down()).next_up();
                c_max = (c_max + (self.case.release * p_max).next_up())
                    .next_up()
                    .max(self.case.bath(t));
                if r.downstream {
                    for (i, on) in connected_to_b(self, &state, &links).into_iter().enumerate() {
                        if !on && state[i] == FLUID {
                            state[i] = WALL;
                            first_pruned[i] = t + 1;
                        }
                        if first_pruned[i] <= t + 1 {
                            ignored_ticks += 1;
                        }
                    }
                }
                let f = self.front(&state);
                for (i, cell) in self.cells.iter().enumerate() {
                    if !f.active[i] {
                        continue;
                    }
                    fluid_ticks += 1;
                    let v = Range::point(cell.volume);
                    p.put(
                        i,
                        v.add(v.scale(self.case.release)),
                        p.get(i).scale(cell.volume),
                    );
                }
                if let Some((i, g)) = port {
                    let v = self.cells[i].volume;
                    let g_p = 0.42 * g;
                    let d = Range::point(v)
                        .add(Range::point(v).scale(self.case.release))
                        .add(Range::point(g_p));
                    p.put(
                        i,
                        d,
                        p.get(i)
                            .scale(v)
                            .add(Range { lo: 0., hi: p_max }.scale(g_p)),
                    );
                }
                p.step(&f.active, tol);
                for (i, cell) in self.cells.iter().enumerate() {
                    if !f.active[i] {
                        continue;
                    }
                    if f.q[i] > 0. && last_depth[i] != Some(depth[i]) {
                        let tree = Carpet::new(self.case.seed, i, r.levels);
                        let (lo, hi) = match r.method {
                            SurfaceBound::Secant => tree.bounds(depth[i]),
                            SurfaceBound::Variance => tree.variance_bounds(depth[i]),
                            SurfaceBound::Split => tree.split_bounds(depth[i]),
                        };
                        rates[i] = Range { lo, hi };
                        last_depth[i] = Some(depth[i]);
                        patches += 1u64 << depth[i];
                    }
                    let v = Range::point(cell.volume);
                    let d = v
                        .add(Range::point(self.feed[i]))
                        .add(rates[i].scale(f.q[i]));
                    let b = c
                        .get(i)
                        .scale(cell.volume)
                        .add(Range::point(self.feed[i]).scale(self.case.bath(t)))
                        .add(p.get(i).scale(self.case.release).scale(cell.volume));
                    c.put(i, d, b);
                }
                if let Some((i, g)) = port {
                    let d = Range {
                        lo: c.dl[i],
                        hi: c.dh[i],
                    }
                    .add(Range::point(g));
                    let b = Range {
                        lo: c.bl[i],
                        hi: c.bh[i],
                    }
                    .add(Range { lo: 0., hi: c_max }.scale(g));
                    c.put(i, d, b);
                }
                c.step(&f.active, tol);
                let mut total = Range::default();
                if r.sharp {
                    let mut load = self.load(t, &p);
                    if let Some((i, g)) = port {
                        load[i] = load[i].add(Range { lo: 0., hi: c_max }.scale(g));
                    }
                    tape.steps.push(Slice {
                        active: f.active.clone(),
                        q: f.q.clone(),
                        load,
                    });
                }
                // An uncertain event may guide scheduling. The whole pass is
                // discarded on any such crossing, including all later events.
                for i in 0..n {
                    if f.q[i] > 0. {
                        let q_c = c.get(i).scale(f.q[i]);
                        let total_exposure = exposure[i].last().map_or(q_c, |&(_, s)| s.add(q_c));
                        exposure[i].push((t + 1, total_exposure));
                        m[i] = m[i].add(q_c.times(rates[i]));
                        b_scores[i] += q_c.hi * rates[i].width();
                        if m[i].lo < self.capacity[i] && m[i].hi >= self.capacity[i] {
                            ambiguous.push((i, t + 1, m[i]));
                        }
                        if m[i].mid() >= self.capacity[i] {
                            let j = f.parent[i];
                            state[i] = state[j];
                            events.push(Event {
                                site: i,
                                parent: j,
                                tick: t + 1,
                                grain: state[j],
                            });
                        }
                    }
                    if self.right[i] {
                        total = total.add(m[i]);
                    }
                }
                if total.width() > r.width && too_wide.is_none() {
                    too_wide = Some((t + 1, total));
                }
                right_mass.push(total);
                for (k, tk) in seal.iter_mut().enumerate() {
                    if tk.is_none() && !self.connected(&state, Some(k)) {
                        *tk = Some(t + 1);
                    }
                }
                if last_route.is_none()
                    && seal.iter().all(Option::is_some)
                    && !self.connected(&state, None)
                {
                    last_route = Some(t + 1);
                }
            }
            ambiguities.push(ambiguous.len());
            let selective = r.sharp && matches!(r.method, SurfaceBound::Split);
            let mut priority = None;
            if r.sharp {
                // Condition on the candidate prefix only. If a corner implies
                // a decision different from that prefix, discard the pass.
                if ambiguous.len() <= 3 {
                    let mut target = vec![false; n];
                    ambiguous.retain(|&(i, t, _)| {
                        target[i] = true;
                        let extremum = tape.extremes(&rates, &target, t);
                        corners += 2;
                        let m = extremum.capture[t];
                        let fired = events.iter().any(|e| e.site == i && e.tick == t);
                        let safe = if fired {
                            m.lo >= self.capacity[i]
                        } else {
                            m.hi < self.capacity[i]
                        };
                        cleared += usize::from(safe);
                        if !safe && selective && priority.is_none() && pass > 1 && port.is_none() {
                            let weights =
                                tape.attribution(&extremum.low, &extremum.high, &target, t);
                            let slack = (m.mid() - self.capacity[i]).abs();
                            priority =
                                Some((weights, (1. - 1.5 * slack / m.width()).clamp(0.4, 0.96)));
                        }
                        target[i] = false;
                        !safe
                    });
                }
                if too_wide.is_some() && ambiguous.is_empty() {
                    let e = tape.extremes(&rates, &self.right, self.case.steps);
                    corners += 2;
                    for (m, c) in right_mass.iter_mut().zip(e.capture) {
                        m.lo = m.lo.max(c.lo);
                        m.hi = m.hi.min(c.hi);
                        assert!(m.lo <= m.hi);
                    }
                    let (tick, &peak) = right_mass
                        .iter()
                        .enumerate()
                        .max_by(|a, b| a.1.width().total_cmp(&b.1.width()))
                        .unwrap();
                    too_wide = (peak.width() > r.width).then_some((tick, peak));
                    if too_wide.is_some() {
                        b_scores = tape.attribution(&e.low, &e.high, &self.right, tick);
                        if selective {
                            priority = Some((
                                b_scores.clone(),
                                (1. - 0.70 * r.width / peak.width()).min(0.997),
                            ));
                        }
                    }
                }
            }
            if ambiguous.is_empty() && too_wide.is_none() {
                return Ok(Proof {
                    seed: self.case.seed,
                    levels: r.levels,
                    exposure,
                    events,
                    seal,
                    last_route,
                    right_mass,
                    absorbed: m,
                    rates,
                    depth,
                    passes: pass,
                    cleared,
                    corners,
                    ambiguities,
                    patches,
                    fluid_ticks,
                    ignored_ticks,
                    first_pruned,
                });
            }
            let problem = if let Some(&(site, tick, bounds)) = ambiguous.first() {
                Unresolved {
                    tick,
                    site: Some(site),
                    bounds,
                    passes: pass,
                }
            } else {
                let (tick, bounds) = too_wide.unwrap();
                Unresolved {
                    tick,
                    site: None,
                    bounds,
                    passes: pass,
                }
            };
            // Opening more rate branches cannot remove uncertainty in the
            // unseen inlet. Return control to the caller for spatial expansion.
            if port.is_some() {
                return Err(problem);
            }
            if selective && pass <= 5 {
                if let Some((scores, fraction)) = priority {
                    if allocate(&mut depth, r.levels, scores, fraction) {
                        continue;
                    }
                } else if !ambiguous.is_empty() && pass == 1 {
                    for &(i, _, _) in &ambiguous {
                        depth[i] = (depth[i] + 1).min(r.levels);
                    }
                    continue;
                }
            }
            // Scheduling does not participate in the validity of a proof.
            // Prefer local uncertainties, then resolve competition elsewhere.
            let mut updated = false;
            let mut promote = vec![false; n];
            for &(i, _, _) in &ambiguous {
                promote[i] = true;
            }
            let peak = b_scores.iter().copied().fold(0., f64::max);
            let global = too_wide.is_some() || pass >= 2;
            for i in 0..n {
                if depth[i] < r.levels
                    && (promote[i]
                        || (global && b_scores[i] > 0. && (b_scores[i] >= 0.02 * peak || pass > 3)))
                {
                    depth[i] = (depth[i] + 2).min(r.levels);
                    updated = true;
                }
            }
            if !updated {
                if tol > 1e-13 {
                    tol = 1e-14;
                } else if pass > 3 || b_scores.iter().all(|&s| s == 0.) {
                    return Err(problem);
                }
            }
        }
        unreachable!()
    }
}

/// Plan reads with marginal score per frontier evaluation. One more level
/// reduces the unresolved variance by about 0.35². Recheck the whole prefix
/// after the reads, even if the planner expects every guard to pass.
fn allocate(depth: &mut [u32], levels: u32, scores: Vec<f64>, fraction: f64) -> bool {
    let mut offers = Vec::new();
    let mut remaining = 0.;
    for (i, &x) in scores.iter().enumerate() {
        if x <= 0. || depth[i] >= levels {
            continue;
        }
        remaining += fraction * x;
        let mut value = x;
        for d in depth[i] + 1..=levels.min(depth[i] + 3) {
            let gain = if d == levels {
                value
            } else {
                value * (1. - 0.1225)
            };
            offers.push((gain / (1u64 << d) as f64, gain, i, d));
            value -= gain;
        }
    }
    offers.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut changed = false;
    for (_, gain, i, d) in offers {
        if remaining <= 0. {
            break;
        }
        depth[i] = d;
        changed = true;
        remaining -= gain;
    }
    changed
}

/// The spatial fallback appends the explicit guest only if the comparison
/// problem could not prove the target. The rejection records where it failed.
pub struct Decision {
    pub proof: Proof,
    pub expanded: Option<Unresolved>,
    pub host_size: usize,
}
impl World {
    pub fn decide(
        mut self,
        r: Request,
        site: usize,
        g: f64,
        build: impl FnOnce() -> (World, usize),
    ) -> Result<Decision, Unresolved> {
        let host_size = self.cells.len();
        match self.screen(r, site, g) {
            Ok(proof) => Ok(Decision {
                proof,
                expanded: None,
                host_size,
            }),
            Err(reason) => {
                let (guest, entry) = build();
                crate::pocket::attach(&mut self, guest, site, entry, g);
                let proof = self.certify(r)?;
                Ok(Decision {
                    proof,
                    expanded: Some(reason),
                    host_size,
                })
            }
        }
    }
}
