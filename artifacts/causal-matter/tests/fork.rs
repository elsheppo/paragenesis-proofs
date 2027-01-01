//! Constructive counterexample for a coarse observation of surface kinetics.
//! Development case selected by a scan of seeds 1 through 4.
use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    carpet::Carpet,
    certificate::{Range, Request},
    reactor::{Case, History, World},
};

const L: u32 = 10;

fn enclosure(w: &World, depth: u32) -> Vec<Range> {
    (0..w.cells.len())
        .map(|i| {
            let (lo, hi) = Carpet::new(w.case.seed, i, L).split_bounds(depth);
            Range { lo, hi }
        })
        .collect()
}

// Each row constrains one site to a feasible input pair. Another test
// checks arbitrary completions with the outer split envelope.
fn pair(w: &World, site: usize, depth: u32, hashed_background: bool) -> Vec<Range> {
    (0..w.cells.len())
        .map(|i| {
            let tree = Carpet::new(w.case.seed, i, L);
            if i != site && hashed_background {
                let x = tree.exact();
                return Range { lo: x, hi: x };
            }
            let low = tree.continuation(depth, false);
            assert_eq!(tree.split_bounds(depth), low.split_bounds(depth));
            let lo = low.exact();
            if i != site {
                return Range { lo, hi: lo };
            }
            let high = tree.continuation(depth, true);
            assert_eq!(tree.split_bounds(depth), high.split_bounds(depth));
            for prefix in 0..=1u64 << depth {
                let end = prefix << (L - depth);
                assert_eq!(low.prefix_mass(end), high.prefix_mass(end));
            }
            let hi = high.exact();
            assert!(lo < hi);
            Range { lo, hi }
        })
        .collect()
}

fn out(x: f64, upper: bool) -> f64 {
    if upper {
        x.next_up()
    } else {
        x.next_down().max(0.)
    }
}

fn resolve(w: &World, h: &History, rates: &[Range], i: usize, t: usize, fired: bool) {
    let mut target = vec![false; w.cells.len()];
    target[i] = true;
    let extremum = w.template(&h.events).extremes(rates, &target, t).capture[t];
    eprintln!(
        "corner check t{t} site {i} {extremum:?} vs {}",
        w.capacity[i]
    );
    if fired {
        assert!(extremum.lo >= w.capacity[i]);
    } else {
        assert!(extremum.hi < w.capacity[i]);
    }
}

// Validate the complete proposed front history one side at a time. For
// fixed rates this bounds every witness decision, including non-events.
// With interval rates it can also verify a common prefix. No side of a
// comparison beyond its first disagreement is usable.
fn check_side(w: &World, h: &History, rates: &[Range], ticks: usize, upper: bool) -> Vec<f64> {
    let n = w.cells.len();
    let mut p: Vec<_> = (0..n).map(|i| w.initial_p(i)).collect();
    let mut c: Vec<_> = (0..n).map(|i| w.initial_c(i)).collect();
    let mut d = vec![0.; n];
    let mut b = vec![0.; n];
    let mut precursor = w.solver(0.42);
    let mut solute = w.solver(1.);
    let mut m = vec![0.; n];
    let mut mass = vec![0.];
    let mut state = w.initial.clone();
    let mut events = h.events.iter().peekable();
    let round = |x| out(x, upper);
    let opposite = |x| out(x, !upper);
    for t in 0..ticks {
        let f = w.front(&state);
        for i in 0..n {
            let v = w.cells[i].volume;
            d[i] = opposite(v * opposite(1. + w.case.release));
            b[i] = round(v * p[i]);
        }
        precursor.bound(&f.active, &d, &b, &mut p, 1e-12, upper);
        for i in 0..n {
            let v = w.cells[i].volume;
            let rate = if upper { rates[i].lo } else { rates[i].hi };
            d[i] = opposite(opposite(v + w.feed[i]) + opposite(f.q[i] * rate));
            let bath = round(w.feed[i] * w.case.bath(t));
            let local = round(v * round(c[i] + round(w.case.release * p[i])));
            b[i] = round(bath + local);
        }
        solute.bound(&f.active, &d, &b, &mut c, 1e-12, upper);
        let mut total = 0.;
        for i in 0..n {
            if f.q[i] > 0. {
                let rate = if upper { rates[i].hi } else { rates[i].lo };
                m[i] = round(m[i] + round(c[i] * round(f.q[i] * rate)));
                if events
                    .peek()
                    .is_some_and(|e| e.tick == t + 1 && e.site == i)
                {
                    let e = events.next().unwrap();
                    assert_eq!(e.parent, f.parent[i]);
                    assert_eq!(e.grain, state[e.parent]);
                    if !upper && m[i] < w.capacity[i] {
                        resolve(w, h, rates, i, t + 1, true);
                    }
                    state[i] = e.grain;
                } else if upper && m[i] >= w.capacity[i] {
                    resolve(w, h, rates, i, t + 1, false);
                }
            }
            if w.right[i] {
                total = round(total + m[i]);
            }
        }
        assert!(events.peek().is_none_or(|e| e.tick > t + 1));
        mass.push(total);
    }
    mass
}

#[test]
fn one_unread_suffix_changes_the_free_boundary() {
    let w = World::new(Case::new(3));
    let end = w.case.steps;
    for (depth, site, fork, hashed) in
        [(1, 1162, 8, false), (1, 1162, 8, true), (2, 1416, 35, true)]
    {
        let outer = enclosure(&w, depth);
        let rates = pair(&w, site, depth, hashed);
        for (i, r) in rates.iter().enumerate() {
            assert!(outer[i].contains(r.lo) && outer[i].contains(r.hi));
            assert_eq!(r.lo < r.hi, i == site);
        }
        let low = w.evolve(|i| rates[i].lo);
        let high = w.evolve(|i| rates[i].hi);
        let h = [&low, &high];
        let mut target = vec![false; w.cells.len()];
        target[site] = true;
        assert_eq!(low.state_at(&w, fork - 1), high.state_at(&w, fork - 1));
        let changes = h.map(|x| {
            x.events
                .iter()
                .filter(|e| e.tick < fork)
                .collect::<Vec<_>>()
        });
        assert_eq!(changes[0], changes[1]);
        assert!(!low.events.iter().any(|e| e.site == site && e.tick == fork));
        assert!(high.events.iter().any(|e| e.site == site && e.tick == fork));

        let tape = w.template(&low.events);
        let e = tape.extremes(&rates, &target, fork);
        let l_hi = tape.one_sided(&e.low, &target, fork, true)[fork];
        let h_lo = tape.one_sided(&e.high, &target, fork, false)[fork];
        let cap = w.capacity[site];
        assert!(e.capture[fork].lo <= l_hi && l_hi < cap);
        assert!(cap < h_lo && h_lo <= e.capture[fork].hi);
        eprintln!("site={site} hashed={hashed} F={:?}, mass [{:.12},{l_hi:.12}] < capacity {cap:.12} < [{h_lo:.12},{:.12}]",rates[site],e.capture[fork].lo,e.capture[fork].hi);
        if depth == 2 || !hashed {
            // This is an all-site statement about every admissible suffix.
            // The one-site alternatives agree up to the last guaranteed tick.
            for upper in [false, true] {
                check_side(&w, &low, &outer, fork - 1, upper);
                if depth == 1 {
                    // Even without the first split the prefix is guaranteed.
                    check_side(&w, &low, &enclosure(&w, 0), fork - 1, upper);
                }
            }
        }
        let mut post = [Range::default(); 2];
        for (i, r) in [e.low, e.high].iter().enumerate() {
            let fixed: Vec<_> = r.iter().map(|&x| Range { lo: x, hi: x }).collect();
            let lower = check_side(&w, h[i], &fixed, end, false);
            let upper = check_side(&w, h[i], &fixed, end, true);
            let cut = h[i].cut().unwrap();
            assert!(cut <= 38);
            assert!(w.connected(&h[i].state_at(&w, cut - 1), None));
            assert!(!w.connected(&h[i].state_at(&w, cut), None));
            post[i] = Range {
                lo: (lower[end] - upper[38]).next_down(),
                hi: (upper[end] - lower[38]).next_up(),
            };
            assert!(h[i].balance < 1e-9);
            eprintln!(
                "seal={:?} B=[{:.10},{:.10}] post={:?}",
                h[i].seal, lower[end], upper[end], post[i]
            );
            assert!(upper[end] - lower[end] < 1e-6);
        }
        if depth == 1 {
            assert!(post[0].lo > post[1].hi + 0.3);
            assert_ne!(low.seal, high.seal);
            if !hashed {
                assert_eq!(h.map(History::cut), [Some(38), Some(37)]);
            }
        } else {
            assert!(low
                .events
                .iter()
                .any(|e| e.site == site && e.tick == fork + 1));
        }
    }
}

#[test]
fn three_splits_already_determine_the_event_ledger() {
    let w = World::new(Case::new(3));
    for (depth, width) in [(3, 0.05), (4, 0.01)] {
        let p = w
            .certify(Request {
                start: depth,
                width,
                method: SurfaceBound::Variance,
                sharp: true,
                ..Request::new(L)
            })
            .unwrap();
        assert_eq!(p.passes, 1);
        assert!(p.depth.iter().all(|&d| d == depth));
        assert!(p.max_width() <= width);
        for alternative in [None, Some(false), Some(true)] {
            let h = w.evolve(|i| {
                let tree = Carpet::new(w.case.seed, i, L);
                alternative
                    .map_or(tree, |up| tree.continuation(depth, up))
                    .exact()
            });
            assert_eq!(h.events, p.events);
            assert_eq!(h.seal, p.seal);
            for (&actual, range) in h.right_mass.iter().zip(&p.right_mass) {
                assert!(range.contains(actual));
            }
        }
        eprintln!(
            "d={depth} certifies {} events, seal {:?}, peak width {:.10}, {} patches",
            p.events.len(),
            p.seal,
            p.max_width(),
            p.patches
        );
    }
}
