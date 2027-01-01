//! Independent balances and interventions for the moving Voronoi experiment.
//! The kinetic law, geometry and unit tick convention are shared. This file
//! does not import flux, reuse solver edges or call the production integrator
//! except to obtain the comparison history.
use causal_matter::carpet::Carpet;
use causal_matter::certificate::Range;
use causal_matter::reactor::{Case, Event, History, World, FLUID};

const DEPTH: u32 = 8;

// Rebuild every directed row from its own cell faces. This even uses the
// other copy of an interface on alternate fluxes.
struct Geometry {
    faces: Vec<Vec<(usize, f64)>>,
    inlet: Vec<f64>,
    rates: Vec<f64>,
}
impl Geometry {
    fn new(w: &World) -> Self {
        let n = w.cells.len();
        let mut inlet = vec![0.; n];
        let mut faces = vec![vec![]; n];
        let mut rates = vec![0.; n];
        for (i, cell) in w.cells.iter().enumerate() {
            for face in &cell.faces {
                if let Some(j) = face.other {
                    let q = w.cells[j].p;
                    let p = cell.p;
                    let length = (p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2]);
                    faces[i].push((j, face.area * (w.case.diffusion / length)));
                } else if face.vertices.iter().all(|p| p[0] == 0.) {
                    inlet[i] += face.area * (w.case.diffusion / cell.p[0]);
                }
            }
            rates[i] = Carpet::new(w.case.seed, i, DEPTH).exact();
        }
        Self {
            faces,
            inlet,
            rates,
        }
    }

    // Flood inward from all surviving cells in the downstream chamber.
    // Once none of these can reach A, their combined inventory is closed.
    fn downstream(&self, w: &World, state: &[u8]) -> Option<Vec<usize>> {
        let mut reached = vec![false; state.len()];
        let mut island = vec![];
        for (i, &s) in state.iter().enumerate() {
            if s == FLUID && w.right[i] {
                island.push(i);
                reached[i] = true;
            }
        }
        let mut k = 0;
        while k < island.len() {
            let i = island[k];
            if w.left[i] {
                return None;
            }
            assert_eq!(self.inlet[i], 0.);
            for &(j, _) in &self.faces[i] {
                if !reached[j] && state[j] == FLUID {
                    reached[j] = true;
                    island.push(j);
                }
            }
            k += 1;
        }
        Some(island)
    }
}

struct Row {
    i: usize,
    start: usize,
    end: usize,
    den_p: f64,
    den_c: f64,
    source_p: f64,
    source_c: f64,
    release: f64,
    uptake: f64,
}

// Block successive over-relaxation. The two species share a neighbor scan
// and the local release term is evaluated at the latest precursor value.
// Front changes are simultaneous after both transport balances converge.
fn step(rows: &[Row], edges: &[(usize, f64)], cp: &mut [[f64; 2]]) {
    for _ in 0..700 {
        let mut change = 0_f64;
        for r in rows {
            let mut a = r.source_c;
            let mut b = r.source_p;
            for &(j, g) in &edges[r.start..r.end] {
                a += g * cp[j][0];
                b += 0.42 * g * cp[j][1];
            }
            let cell = &mut cp[r.i];
            let dp = 1.55 * (b / r.den_p - cell[1]);
            cell[1] += dp;
            let dc = 1.55 * ((a + cell[1] * r.release) / r.den_c - cell[0]);
            cell[0] += dc;
            change = change.max(dp.abs()).max(dc.abs());
        }
        if change < 1e-13 {
            return;
        }
    }
    panic!("coupled relaxation did not converge");
}

fn advance(
    w: &World,
    geom: &Geometry,
    state: &[u8],
    t: usize,
    cp: &mut [[f64; 2]],
) -> (Vec<Row>, Vec<usize>) {
    let case = w.case;
    let front = w.front(state);
    let n = state.len();
    let mut rows = Vec::with_capacity(n);
    let mut edges = Vec::with_capacity(n * 16);
    for i in (0..n).rev().filter(|&i| state[i] == FLUID) {
        let start = edges.len();
        let mut sum = 0.;
        for &(j, g) in &geom.faces[i] {
            if state[j] == FLUID {
                edges.push((j, g));
                sum += g;
            }
        }
        let v = w.cells[i].volume;
        let sink = front.q[i] * geom.rates[i];
        rows.push(Row {
            i,
            start,
            end: edges.len(),
            den_p: v * (1. + case.release) + 0.42 * sum,
            den_c: v + geom.inlet[i] + sink + sum,
            source_p: v * cp[i][1],
            source_c: v * cp[i][0] + case.bath(t) * geom.inlet[i],
            release: v * case.release,
            uptake: sink,
        });
    }
    step(&rows, &edges, cp);
    (rows, front.parent)
}

fn audited(case: Case) -> History {
    audited_world(World::new(case))
}

fn audited_world(w: World) -> History {
    let case = w.case;
    let production = w.full(DEPTH);
    let geom = Geometry::new(&w);
    let mut state = w.initial.clone();
    let n = state.len();
    let mut cp: Vec<_> = (0..n).map(|i| [w.initial_c(i), w.initial_p(i)]).collect();
    let mut stored: Vec<_> = (0..n)
        .map(|i| {
            if state[i] == FLUID {
                w.cells[i].volume * (cp[i][0] + cp[i][1])
            } else {
                0.
            }
        })
        .collect();
    let mut uptake = vec![0.; n];
    let mut trapped = vec![0.; n];
    let mut events = vec![];
    let mut cut = None;
    let mut downstream = vec![];
    let initial = stored.iter().sum::<f64>();
    let mut local_initial = 0.;
    let mut supplied = 0.;
    let (mut global_err, mut local_err, mut species_err, mut mass_err) =
        (0_f64, 0_f64, 0_f64, 0_f64);
    for t in 0..case.steps {
        let (rows, parent_site) = advance(&w, &geom, &state, t, &mut cp);
        let mut added = vec![];
        for r in rows.iter().rev() {
            let i = r.i;
            let [c, p] = cp[i];
            assert!(c >= 0. && p >= 0.);
            let other = &production.frames[t];
            species_err = species_err
                .max((c - other.c[i]).abs())
                .max((p - other.p[i]).abs());
            supplied += geom.inlet[i] * (case.bath(t) - c);
            uptake[i] += c * r.uptake;
            let residual = w.cells[i].volume * (c + p);
            stored[i] = uptake[i] + residual;
            if uptake[i] >= w.capacity[i] {
                trapped[i] = residual;
                let parent = parent_site[i];
                added.push(Event {
                    tick: t + 1,
                    site: i,
                    grain: state[parent],
                    parent,
                });
            }
        }
        for e in added {
            state[e.site] = e.grain;
            events.push(e);
        }
        let current: f64 = stored.iter().sum();
        global_err = global_err.max((current - initial - supplied).abs() / initial);
        let mineral_b: f64 = (0..n).filter(|&j| w.right[j]).map(|j| uptake[j]).sum();
        mass_err = mass_err.max((mineral_b - production.right_mass[t + 1]).abs());
        if cut.is_none() {
            if let Some(ids) = geom.downstream(&w, &state) {
                cut = Some(t + 1);
                downstream = ids;
                local_initial = downstream.iter().map(|&i| stored[i]).sum();
                assert!(local_initial > 0.);
            }
        } else {
            let now = downstream.iter().map(|&i| stored[i]).sum::<f64>();
            local_err = local_err.max((now - local_initial).abs() / local_initial);
        }
    }
    for i in 0..n {
        mass_err = mass_err
            .max((uptake[i] - production.absorbed[i]).abs())
            .max((trapped[i] - production.trapped[i]).abs());
    }
    mass_err = mass_err.max((supplied - production.supply).abs());
    eprintln!("seed={} off={} switch={:?} events={} cut={cut:?} B={:.6} max field={species_err:.3e} mass={mass_err:.3e} global={global_err:.3e} downstream={local_err:.3e}",
        case.seed,case.off,case.switch,events.len(),production.right_mass.last().unwrap());
    assert_eq!(cut, production.cut());
    assert_eq!(events, production.events);
    assert_eq!(state, production.state);
    assert!(global_err < 1e-9 && local_err < 1e-9 && species_err < 1e-9 && mass_err < 1e-7);
    production
}

#[test]
fn independent_time_integration_closes_downstream_inventory() {
    let h = audited(Case::new(1));
    let t = h.cut().unwrap();
    assert!(h.right_mass.last().unwrap() - h.right_mass[t] > 1.);
}

#[test]
fn competition_and_one_tick_impulses() {
    let case = Case::new(1);
    let base = audited(case);
    let t = base.cut().unwrap();
    for off in 1..=6 {
        let h = audited(Case { off, ..case });
        let changed = base
            .events
            .iter()
            .filter(|e| e.grain != off && !h.events.contains(e))
            .count();
        eprintln!("remove {off}, changed events in surviving grains {changed}");
        assert!(changed > 0 && h.events.iter().all(|e| e.grain != off));
    }
    // Two step changes a tick apart differ by exactly one input sample.
    for tick in [1, t] {
        let a = audited(Case {
            switch: (tick, 2.),
            ..case
        });
        let b = audited(Case {
            switch: (tick + 1, 2.),
            ..case
        });
        let effect = a
            .right_mass
            .iter()
            .zip(&b.right_mass)
            .map(|(x, y)| (x - y).abs())
            .fold(0., f64::max);
        eprintln!("one-tick bath impulse after tick {tick}, max change B {effect:.7e}");
        assert!((a.supply - b.supply).abs() > 1e-3);
        if tick < t {
            assert!(effect > 1e-4);
        } else {
            assert_eq!(effect, 0.);
            assert_eq!(a.cut(), base.cut());
            assert_eq!(b.cut(), base.cut());
            let w = World::new(case);
            let ids = Geometry::new(&w)
                .downstream(&w, &base.state_at(&w, t))
                .unwrap();
            for changed in [&a, &b] {
                for &i in &ids {
                    for k in t..case.steps {
                        let x = &base.frames[k];
                        let y = &changed.frames[k];
                        assert_eq!(x.p[i].to_bits(), y.p[i].to_bits());
                        assert_eq!(x.c[i].to_bits(), y.c[i].to_bits());
                    }
                    assert_eq!(base.state[i], changed.state[i]);
                    assert_eq!(base.absorbed[i].to_bits(), changed.absorbed[i].to_bits());
                    assert_eq!(base.trapped[i].to_bits(), changed.trapped[i].to_bits());
                }
                let captures = |h: &History| {
                    h.events
                        .iter()
                        .copied()
                        .filter(|e| ids.contains(&e.site))
                        .collect::<Vec<_>>()
                };
                assert_eq!(captures(&base), captures(changed));
            }
            eprintln!(
                "{} downstream cells, {} ticks, two switched inputs, both fields bit-identical",
                ids.len(),
                case.steps - t
            );
        }
    }
}

#[test]
fn finite_horizon_can_remain_unsealed() {
    let h = audited(Case {
        density: 20.,
        ..Case::new(3)
    });
    assert!(h.cut().is_none() && !h.events.is_empty());
}

// An independent concentration check on the complete moving graph. Unlike a
// per-tick walk, this only reads the initial data, history of geometry,
// kinetic rates and bath. No concentration snapshot is an input.
struct Transition {
    neighbors: std::ops::Range<usize>,
    total_c: f64,
    total_p: f64,
    v: f64,
    feed: f64,
    uptake: f64,
}

struct Chain {
    rows: Vec<Vec<Transition>>,
    edges: Vec<(f64, usize)>,
    envelope: Vec<[f64; 2]>,
}

impl Chain {
    fn new(w: &World, h: &History) -> Self {
        let g = Geometry::new(w);
        let mut rows = vec![];
        let mut edges = vec![];
        let mut envelope = vec![[0_f64; 2]];
        let k = w.case.release;
        let mut state = w.initial.clone();
        for i in 0..w.cells.len() {
            envelope[0][0] = envelope[0][0].max(w.initial_c(i));
            envelope[0][1] = envelope[0][1].max(w.initial_p(i));
        }
        for t in 0..w.case.steps {
            envelope[0][0] = envelope[0][0].max(w.case.bath(t));
        }
        // Dissolved concentration gains release, precursor loses it. Dividing
        // by these time-dependent majorants makes every walk payoff bounded.
        for t in 0..w.case.steps {
            let p = envelope[t][1] / (1. + k);
            envelope.push([envelope[t][0] + k * p, p]);
            let f = w.front(&state);
            let mut current = vec![];
            for (i, cell) in w.cells.iter().enumerate() {
                let start = edges.len();
                let mut sum = 0.;
                if f.active[i] {
                    for &(j, weight) in &g.faces[i] {
                        if f.active[j] {
                            sum += weight;
                            edges.push((sum, j));
                        }
                    }
                }
                let v = cell.volume;
                let feed = g.inlet[i];
                let uptake = f.q[i] * g.rates[i];
                current.push(Transition {
                    neighbors: start..edges.len(),
                    total_c: v + feed + uptake + sum,
                    total_p: v * (1. + k) / 0.42 + sum,
                    v,
                    feed,
                    uptake,
                });
            }
            rows.push(current);
            for event in h.events.iter().filter(|e| e.tick == t + 1) {
                state[event.site] = event.grain;
            }
        }
        Self {
            rows,
            edges,
            envelope,
        }
    }

    fn sample(&self, w: &World, tick: usize, site: usize, rng: &mut u64) -> (f64, Option<usize>) {
        let mut i = site;
        let mut t = tick;
        let mut precursor = false;
        let scale = self.envelope[t][0];
        for _ in 0..1_000_000 {
            if t == 0 {
                let y = if precursor {
                    w.initial_p(i) / self.envelope[0][1]
                } else {
                    w.initial_c(i) / self.envelope[0][0]
                };
                return (scale * y, None);
            }
            // xorshift64* draws differ from the per-operator probe stream.
            *rng ^= *rng >> 12;
            *rng ^= *rng << 25;
            *rng ^= *rng >> 27;
            let uniform =
                (rng.wrapping_mul(2685821657736338717) >> 11) as f64 / (1u64 << 53) as f64;
            let r = &self.rows[t - 1][i];
            let edges = &self.edges[r.neighbors.clone()];
            let s = edges.last().map_or(0., |p| p.0);
            let u = uniform * if precursor { r.total_p } else { r.total_c };
            if u < s {
                let dst = edges.partition_point(|&(c, _)| c <= u);
                i = edges[dst].1;
            } else if precursor || u - s < r.v * self.envelope[t - 1][0] / self.envelope[t][0] {
                t -= 1;
            } else if u - s < r.v {
                precursor = true;
            } else if u - s < r.v + r.feed {
                return (scale * w.case.bath(t - 1) / self.envelope[t][0], Some(t));
            } else {
                return (0., None);
            }
        }
        panic!("unresolved spacetime walk");
    }
}

#[test]
fn spacetime_walks_check_reactive_sites_across_the_seal() {
    let w = World::new(Case::new(1));
    let h = w.full(DEPTH);
    let cut = h.cut().unwrap();
    let walk = Chain::new(&w, &h);
    let mut seed = 0x157aca11d0bdddb1;
    let n = 16384;
    for tick in [cut - 8, cut + 8] {
        let site = walk.rows[tick - 1]
            .iter()
            .enumerate()
            .filter(|(i, _)| w.right[*i])
            .max_by(|(_, a), (_, b)| a.uptake.total_cmp(&b.uptake))
            .unwrap()
            .0;
        assert!(walk.rows[tick - 1][site].uptake > 0.);
        let mut bath_hits = 0;
        let mut mean = 0.;
        let mut s = 0.;
        for k in 1..=n {
            let (x, bath) = walk.sample(&w, tick, site, &mut seed);
            if let Some(at) = bath {
                // After the global cut the only reachable bath values are
                // stored in the history from before the severed connection.
                assert!(at <= cut);
                bath_hits += 1;
            }
            let delta = x - mean;
            mean += delta / k as f64;
            s += delta * (x - mean);
        }
        let stderr = (s / f64::from(n * (n - 1))).sqrt();
        let expected = h.frames[tick - 1].c[site];
        let z = (mean - expected).abs() / stderr;
        eprintln!("spacetime tick={tick} site={site} walks={n} early bath={bath_hits} mean={mean:.7} SE={stderr:.7} PCG={expected:.7} |z|={z:.3}");
        assert!(bath_hits > 0 && stderr > 0. && z < 4.5);
    }
}

// The same fixed sequence of domains for every rate vector. The mixed-corner
// result is conditional on this prefix. A free evolution can change it.
fn frozen(w: &World, h: &History, geom: &mut Geometry, rates: &[f64]) -> Vec<f64> {
    geom.rates.copy_from_slice(rates);
    let mut state = w.initial.clone();
    let mut cp: Vec<_> = (0..state.len())
        .map(|i| [w.initial_c(i), w.initial_p(i)])
        .collect();
    let mut out = vec![0.];
    let mut mass = 0.;
    for t in 0..w.case.steps {
        let (rows, _) = advance(w, geom, &state, t, &mut cp);
        for row in rows {
            if w.right[row.i] {
                mass += row.uptake * cp[row.i][0];
            }
        }
        out.push(mass);
        for event in h.events.iter().filter(|e| e.tick == t + 1) {
            state[event.site] = event.grain;
        }
    }
    out
}

#[test]
fn independent_mixed_corners_and_signed_changes() {
    let w = World::new(Case::new(1));
    let h = w.full(DEPTH);
    let mut geom = Geometry::new(&w);
    let n = w.cells.len();
    let cut = h.cut().unwrap();
    let strongest = |right: bool| {
        let score = |i: usize| {
            h.frames[cut..]
                .iter()
                .map(|frame| frame.front.q[i])
                .sum::<f64>()
        };
        (0..n)
            .filter(|&i| w.right[i] == right)
            .max_by(|&a, &b| score(a).total_cmp(&score(b)))
            .unwrap()
    };
    let (_, route) =
        causal_matter::routes::path(&w.cells, &h.frames[cut - 1].front.active, &w.left, &w.right)
            .unwrap();
    let blocker = h
        .events
        .iter()
        .find(|e| e.tick == cut && !w.right[e.site] && route.contains(&e.site))
        .unwrap()
        .site;
    let varied = [strongest(true), strongest(false), blocker];
    assert_ne!(blocker, varied[1]);
    let mut bounds: Vec<_> = geom.rates.iter().map(|&r| Range { lo: r, hi: r }).collect();
    for &i in &varied {
        bounds[i] = Range { lo: 0.05, hi: 0.95 };
    }
    let template = w.template(&h.events);
    let extremes = template.extremes(&bounds, &w.right, w.case.steps);
    let rates = |weights: [f64; 3]| {
        let mut result = extremes.low.clone();
        for (i, t) in varied.into_iter().zip(weights) {
            result[i] = bounds[i].lo * (1. - t) + bounds[i].hi * t;
        }
        result
    };
    let mut curves = vec![];
    for mask in 0..8 {
        let r = rates(std::array::from_fn(|j| ((mask >> j) & 1) as f64));
        let curve = frozen(&w, &h, &mut geom, &r);
        for (t, (&value, m)) in curve.iter().zip(&extremes.capture).enumerate() {
            assert!(
                m.contains(value),
                "corner {mask}, t={t}, SOR={value} outside {m:?}"
            );
        }
        curves.push(curve);
    }
    let mut maximum = 0_f64;
    for t in 1..=w.case.steps {
        // One target (bit 0), two competitors (bits 1 and 2).
        let lo = curves[6][t];
        let hi = curves[1][t];
        maximum = maximum
            .max((lo - extremes.capture[t].lo).abs())
            .max((hi - extremes.capture[t].hi).abs());
        for curve in &curves {
            assert!(curve[t] >= lo - 1e-9 && curve[t] <= hi + 1e-9);
        }
    }
    assert!(maximum < 1e-6);
    // Increase all three rates. Two competitors must have signed negative
    // contributions, while the target must have a positive contribution.
    let a = rates([0.23, 0.14, 0.41]);
    let b = rates([0.86, 0.72, 0.83]);
    let y0 = frozen(&w, &h, &mut geom, &a);
    let y1 = frozen(&w, &h, &mut geom, &b);
    for t in [cut - 1, cut + 1, w.case.steps] {
        let shares = template.attribution(&a, &b, &w.right, t);
        let by_site = varied.map(|i| shares[i]);
        let delta = y1[t] - y0[t];
        let err = (shares.iter().sum::<f64>() - delta).abs();
        eprintln!("frozen SOR sites={varied:?} corners=8 max endpoint defect={maximum:.3e} tick={t} shares={by_site:?} delta={delta:.9} signed residual={err:.3e}");
        assert!(err < 1e-8);
        assert!(by_site[0] > 0. && by_site[1] < 0. && by_site[2] < 0.);
        assert_eq!(delta > 0., t == w.case.steps);
    }
}

#[test]
fn cross_route_in_frozen_challenge_case_976() {
    let mut c = Case::new(11598681462826413197);
    c.dims = [13, 12, 6];
    c.anisotropy = 0.;
    c.diffusion = 1.8;
    c.release = 0.09;
    let w = World::new(c);
    let h = audited(c);
    let deep = w.full(10);
    assert_eq!(h.seal, [Some(31), Some(30)]);
    assert_eq!(h.cut(), Some(32));
    assert_eq!(h.events, deep.events);
    let (radius, path) =
        causal_matter::routes::path(&w.cells, &h.frames[31].front.active, &w.left, &w.right)
            .unwrap();
    eprintln!("Mixed route after both labelled closures at tick 31 radius {radius:.10}, {path:?}");
    assert!(radius > 0.);
    assert!(
        causal_matter::routes::path(&w.cells, &h.frames[32].front.active, &w.left, &w.right)
            .is_none()
    );
}

#[test]
#[ignore = "separate time integrator for both sides of a minimax refusal"]
fn replay_switches() {
    for seed in [90018, 90035] {
        for mask in 0..16 {
            let mut w = World::new(Case {
                steps: 60,
                dims: [13, 12, 6],
                density: 2.45,
                diffusion: 1.8,
                anisotropy: 0.72,
                release: 0.039,
                ..Case::new(seed)
            });
            for (i, j) in [6 + 13 * (3 + 12 * 3), 6 + 13 * (8 + 12 * 3), 14, 0]
                .into_iter()
                .enumerate()
            {
                if mask >> i & 1 == 1 {
                    w.initial[j] = causal_matter::reactor::WALL;
                }
            }
            let h = audited_world(w);
            assert_eq!(h.cut(), Some(33));
            assert!(h.right_mass[60] - h.right_mass[33] > 1.);
        }
    }
}
