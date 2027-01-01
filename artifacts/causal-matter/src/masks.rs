//! Enclose different evolving Voronoi graphs without deciding all masks.
//! See MASKS.md. Numerical iterates are guesses. Only the outward residual
//! and comparison principle are used to advance the physical enclosure.
use crate::certificate::Range as R;
use crate::reactor::{Neighbor, World, FLUID, WALL};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct States(u16);
const WATER: u16 = 1;
const ROCK: u16 = 512;
const GRAINS: u16 = 510;
fn bit(x: u8) -> u16 {
    match x {
        0..=8 => 1 << x,
        WALL => ROCK,
        _ => panic!("invalid phase"),
    }
}
impl States {
    pub fn one(x: u8) -> Self {
        Self(bit(x))
    }
    pub fn with(self, x: u8) -> Self {
        Self(self.0 | bit(x))
    }
    pub fn has(self, x: u8) -> bool {
        self.0 & bit(x) != 0
    }
    pub fn certain(self) -> bool {
        self.0.is_power_of_two()
    }
}
#[derive(Clone, Debug)]
pub struct Tick {
    pub phases: Vec<States>,
    /// Pre-freezing solutions, conditional on the site being active this tick.
    pub p: Vec<R>,
    pub c: Vec<R>,
    /// Cumulative uptake and immobilized liquid, including already frozen sites.
    pub absorbed: Vec<R>,
    pub trapped: Vec<R>,
    pub right: R,
}
#[derive(Debug)]
pub struct BoxHistory {
    pub ticks: Vec<Tick>,
    /// First post-step cut. steps+1 means no cut observed.
    pub cut: [usize; 2],
    pub sweeps: usize,
    pub max_shift: f64,
}
impl BoxHistory {
    pub fn width(&self) -> f64 {
        self.ticks
            .iter()
            .map(|t| t.right.width())
            .fold(0., f64::max)
    }
    pub fn decided(&self, width: f64) -> bool {
        self.cut[0] == self.cut[1] && self.width() <= width
    }
}
#[derive(Clone, Copy)]
struct Face {
    j: usize,
    g: f64,
    k: R,
}
struct Row {
    i: usize,
    base: R,
    rhs: R,
    diag: R,
    fixed: Vec<(usize, f64)>,
    switches: Vec<Face>,
}
impl Row {
    fn new(i: usize, base: R, rhs: R) -> Self {
        assert!(base.lo > 0. && rhs.lo >= 0.);
        Self {
            i,
            base,
            rhs,
            diag: base,
            fixed: vec![],
            switches: vec![],
        }
    }
    fn fixed(&mut self, j: usize, g: f64) {
        self.fixed.push((j, g));
        self.diag = self.diag.add(R::point(g));
    }
    // A trial policy iteration, deliberately without any rounding guarantee.
    fn guess(&self, x: &[f64], high: bool) -> f64 {
        let u = x[self.i];
        let (mut a, mut b) = if high {
            (self.diag.lo, self.rhs.hi)
        } else {
            (self.diag.hi, self.rhs.lo)
        };
        for &(j, g) in &self.fixed {
            b += g * x[j];
        }
        for &Face { j, g, k } in &self.switches {
            let sink = if high { k.lo } else { k.hi };
            if (g * (u - x[j]) < sink * u) == high {
                a += g;
                b += g * x[j];
            } else {
                a += sink;
            }
        }
        b / a
    }
    // Shift required on this row to prove the comparison inequality.
    // Compare positive sides separately. For an optional fluid face
    // g*(u-v) competes with k*u, never with an independent sink plus flux.
    fn shift(&self, x: &[f64], high: bool) -> f64 {
        let u = x[self.i];
        let lhs = self.diag.scale(u);
        let mut rhs = self.rhs;
        for &(j, g) in &self.fixed {
            rhs = rhs.add(R::point(g).scale(x[j]));
        }
        let mut deficit = if high {
            rhs.hi - lhs.lo
        } else {
            lhs.hi - rhs.lo
        };
        deficit = deficit.next_up();
        for &Face { j, g, k } in &self.switches {
            let kk = k.scale(u);
            let d = if high {
                ((x[j] - u).next_up() * g).next_up().max(-kk.lo)
            } else {
                ((u - x[j]).next_up() * g).next_up().max(kk.hi)
            };
            deficit = (deficit + d).next_up();
        }
        assert!(deficit.is_finite());
        (deficit.max(0.) / self.base.lo).next_up()
    }
}
fn solve(rows: &[Row], components: &[usize], prev: &[R], book: &mut BoxHistory) -> Vec<R> {
    let mut out = vec![R::default(); prev.len()];
    let mut shift = vec![0.; prev.len()];
    for high in [false, true] {
        let mut x: Vec<_> = prev
            .iter()
            .map(|r| if high { r.hi } else { r.lo })
            .collect();
        // The bound remains valid on early exit or a stalled policy.
        for step in 0..320 {
            let mut change = 0f64;
            for r in rows {
                let old = x[r.i];
                // A policy switch may spoil overrelaxation. After the
                // fast phase use a monotone Gauss-Seidel update obtained
                // by uniformizing every optional mode in this row.
                let speed = if step < 70 || r.switches.is_empty() {
                    if step < 70 {
                        1.38
                    } else {
                        1.
                    }
                } else {
                    let mut a = if high { r.diag.lo } else { r.diag.hi };
                    let mut d = a;
                    for &Face { j, g, k } in &r.switches {
                        let sink = if high { k.lo } else { k.hi };
                        a += if (g * (old - x[j]) < sink * old) == high {
                            g
                        } else {
                            sink
                        };
                        d += g.max(sink);
                    }
                    a / d
                };
                let next = (old + speed * (r.guess(&x, high) - old)).max(0.);
                change = change.max((next - old).abs());
                x[r.i] = next;
            }
            book.sweeps += 1;
            if change < 2e-12 {
                break;
            }
        }
        shift.fill(0f64);
        for r in rows {
            let a = components[r.i];
            shift[a] = r.shift(&x, high).max(shift[a]);
        }
        for r in rows {
            let i = r.i;
            let delta = shift[components[i]];
            book.max_shift = book.max_shift.max(delta);
            if high {
                out[i].hi = (x[i] + delta).next_up();
                assert!(out[i].lo <= out[i].hi && out[i].hi.is_finite());
            } else {
                out[i].lo = (x[i] - delta).next_down().max(0.);
            }
        }
    }
    out
}
fn components(w: &World, masks: &[States]) -> Vec<usize> {
    let mut id = vec![usize::MAX; masks.len()];
    let mut stack = vec![];
    for (i, s) in masks.iter().enumerate() {
        if !s.has(FLUID) || id[i] != usize::MAX {
            continue;
        }
        id[i] = i;
        stack.push(i);
        while let Some(a) = stack.pop() {
            for nb in &w.adj[a] {
                if masks[nb.j].has(FLUID) && id[nb.j] == usize::MAX {
                    id[nb.j] = i;
                    stack.push(nb.j);
                }
            }
        }
    }
    id
}
fn hull(x: R, y: R) -> R {
    R {
        lo: x.lo.min(y.lo),
        hi: x.hi.max(y.hi),
    }
}
fn merge(x: &mut Option<R>, y: R) {
    *x = Some(x.map_or(y, |z| hull(z, y)));
}

fn activity(w: &World, i: usize, nb: Neighbor, s: States) -> R {
    let mut x = R {
        lo: if s.has(WALL) { 0. } else { f64::INFINITY },
        hi: 0.,
    };
    let mut bits = s.0 & GRAINS;
    while bits != 0 {
        let g = bits.trailing_zeros() as u8;
        let v = w.activity(i, nb, g);
        assert!(v >= 0. && v.is_finite());
        x.lo = x.lo.min(v);
        x.hi = x.hi.max(v);
        bits &= bits - 1;
    }
    x
}
fn promoters(w: &World, i: usize, s: &[States]) -> u16 {
    // Strongest face wins. Retain every tie and every candidate capable of
    // beating the lower bound on the winner from mandatory grain contacts.
    let mut lower = 0f64;
    for &nb in &w.adj[i] {
        let t = s[nb.j];
        if !t.has(FLUID) && !t.has(WALL) {
            lower = lower.max(activity(w, i, nb, t).lo);
        }
    }
    let mut possible = 0;
    for &nb in &w.adj[i] {
        let mut bits = s[nb.j].0 & GRAINS;
        while bits != 0 {
            let g = bits.trailing_zeros() as u8;
            let rate = w.activity(i, nb, g);
            if rate > 0. && rate >= lower {
                possible |= bit(g);
            }
            bits &= bits - 1;
        }
    }
    possible
}

/// Inputs are phase sets and independently safe per-site kinetic intervals.
/// Shared hidden constraints are permitted. The relaxation may forget them.
/// The simple mesh, diffusion, capacities and time law are public World data.
/// The constructor's initial phase vector is deliberately never read.
pub fn enclose(w: &World, mut phases: Vec<States>, rates: &[R]) -> BoxHistory {
    let n = w.cells.len();
    assert_eq!(phases.len(), n);
    assert_eq!(rates.len(), n);
    assert!(w.case.release >= 0.);
    let mut links = vec![Vec::new(); n];
    for e in &w.edge {
        assert!(e.g >= 0. && e.g.is_finite());
        links[e.i].push((e.j, e.g));
        links[e.j].push((e.i, e.g));
    }
    let mut conduct = vec![vec![]; n];
    for i in 0..n {
        assert_eq!(links[i].len(), w.adj[i].len());
        assert!(
            w.feed[i] >= 0.
                && w.capacity[i] > 0.
                && rates[i].lo > 0.
                && rates[i].lo <= rates[i].hi
                && rates[i].hi.is_finite()
        );
        for (idx, nb) in w.adj[i].iter().enumerate() {
            assert!(
                nb.j != i && !w.adj[i][..idx].iter().any(|a| a.j == nb.j),
                "expected simple graph"
            );
            conduct[i].push(
                links[i]
                    .iter()
                    .find(|z| z.0 == nb.j)
                    .expect("common supergraph")
                    .1,
            );
        }
    }
    let mut out = BoxHistory {
        ticks: vec![],
        cut: [w.case.steps + 1; 2],
        sweeps: 0,
        max_shift: 0.,
    };
    let mut c: Vec<_> = (0..n).map(|i| R::point(w.initial_c(i))).collect();
    let mut p: Vec<_> = (0..n).map(|i| R::point(w.initial_p(i))).collect();
    let mut live = vec![R::default(); n];
    let mut frozen: Vec<_> = phases
        .iter()
        .map(|s| (s.0 != WATER).then_some(R::default()))
        .collect();
    let mut locked = frozen.clone();
    let mut uptake = vec![R::default(); n];
    for t in 0..w.case.steps {
        let comp = components(w, &phases);
        let mut pr = vec![];
        let mut cr = vec![];
        for (i, s) in phases.iter().enumerate() {
            if !s.has(FLUID) {
                continue;
            }
            let v = R::point(w.cells[i].volume);
            let lambda = v.scale(w.case.release);
            let mut precursor = Row::new(i, v.add(lambda), v.times(p[i]));
            let f = R::point(w.feed[i]);
            let load = v.times(c[i]).add(f.scale(w.case.bath(t)));
            let mut mobile = Row::new(i, v.add(f), load);
            let mut all = R::default();
            // Also cover a binary64 sequential front sum and final product.
            // In the real model rates are coefficients per grain face.
            let pad = 4. * (w.adj[i].len() + 2) as f64 * f64::EPSILON;
            let r = rates[i].times(R {
                lo: 1. - pad,
                hi: 1. + pad,
            });
            for (&nb, &g) in w.adj[i].iter().zip(&conduct[i]) {
                let j = nb.j;
                let z = phases[j];
                if z.0 == WATER {
                    precursor.fixed(j, 0.42 * g);
                    mobile.fixed(j, g);
                    continue;
                }
                let k = activity(w, i, nb, z).times(r);
                if z.has(FLUID) {
                    precursor.switches.push(Face {
                        j,
                        g: 0.42 * g,
                        k: R::default(),
                    });
                    mobile.switches.push(Face { j, g, k });
                    all = all.add(R { lo: 0., hi: k.hi });
                } else {
                    mobile.diag = mobile.diag.add(k);
                    all = all.add(k);
                }
            }
            uptake[i] = all;
            pr.push(precursor);
            cr.push(mobile);
        }
        p = solve(&pr, &comp, &p, &mut out);
        for r in &mut cr {
            let i = r.i;
            r.rhs = r
                .rhs
                .add(p[i].scale(w.case.release).scale(w.cells[i].volume));
        }
        c = solve(&cr, &comp, &c, &mut out);
        let mut next = phases.clone();
        let mut absorbed = vec![R::default(); n];
        let mut trapped = absorbed.clone();
        let mut right = R::default();
        for i in 0..n {
            if phases[i].has(FLUID) {
                let m = live[i].add(uptake[i].times(c[i]));
                if m.hi >= w.capacity[i] {
                    let winners = promoters(w, i, &phases);
                    if winners != 0 {
                        next[i].0 |= winners;
                        merge(
                            &mut frozen[i],
                            R {
                                lo: m.lo.max(w.capacity[i]),
                                hi: m.hi,
                            },
                        );
                        merge(&mut locked[i], p[i].add(c[i]).scale(w.cells[i].volume));
                    }
                }
                if m.lo >= w.capacity[i] {
                    next[i].0 &= !WATER;
                    assert_ne!(next[i].0, 0);
                } else {
                    live[i] = R {
                        lo: m.lo,
                        hi: m.hi.min(w.capacity[i]),
                    };
                }
            }
            let wet = next[i].has(FLUID);
            absorbed[i] = if wet {
                frozen[i].map_or(live[i], |v| hull(live[i], v))
            } else {
                frozen[i].unwrap()
            };
            trapped[i] = if wet {
                R {
                    lo: 0.,
                    hi: locked[i].unwrap_or_default().hi,
                }
            } else {
                locked[i].unwrap()
            };
            if w.right[i] {
                right = right.add(absorbed[i]);
            }
        }
        phases = next;
        for k in 0..2 {
            if out.cut[k] > t + 1 {
                let state: Vec<_> = phases
                    .iter()
                    .map(|s| {
                        if s.0 == WATER || (k == 1 && s.has(FLUID)) {
                            FLUID
                        } else {
                            WALL
                        }
                    })
                    .collect();
                if !w.connected(&state, None) {
                    out.cut[k] = t + 1;
                }
            }
        }
        out.ticks.push(Tick {
            phases: phases.clone(),
            p: p.clone(),
            c: c.clone(),
            absorbed,
            trapped,
            right,
        });
    }
    out
}
