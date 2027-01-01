use causal_matter::{
    carpet::Carpet,
    certificate::Range,
    masks::{enclose, BoxHistory, States},
    reactor::{Case, History, World, FLUID, WALL},
};
use rayon::prelude::*;
fn crop(w: &World, sites: &[(usize, u8)]) -> BoxHistory {
    let rates: Vec<_> = (0..w.cells.len())
        .map(|i| {
            let r = Carpet::new(w.case.seed, i, 8).exact();
            Range { lo: r, hi: r }
        })
        .collect();
    let mut s: Vec<_> = w.initial.iter().map(|&x| States::one(x)).collect();
    for &(i, x) in sites {
        s[i] = s[i].with(x);
    }
    enclose(w, s, &rates)
}
fn check(w: &World, h: &History, b: &BoxHistory) {
    let n = w.cells.len();
    assert_eq!(h.frames.len(), b.ticks.len());
    let mut m = vec![0.; n];
    let mut state = w.initial.clone();
    let near = |r: Range, x: f64| r.lo - 1e-8 <= x && x <= r.hi + 1e-8;
    for (t, (tick, frame)) in b.ticks.iter().zip(&h.frames).enumerate() {
        for e in h.events.iter().filter(|e| e.tick == t + 1) {
            state[e.site] = e.grain;
        }
        for i in 0..n {
            if frame.front.active[i] {
                m[i] += frame.c[i] * h.response[i] * frame.front.q[i];
                assert!(
                    near(tick.c[i], frame.c[i]) && near(tick.p[i], frame.p[i]),
                    "seed {} tick {} site {} {:?} {} {:?} {}",
                    w.case.seed,
                    t,
                    i,
                    tick.c[i],
                    frame.c[i],
                    tick.p[i],
                    frame.p[i]
                );
            }
            assert!(tick.phases[i].has(state[i]));
            assert!(near(tick.absorbed[i], m[i]));
            assert!(near(
                tick.trapped[i],
                if state[i] == FLUID { 0. } else { h.trapped[i] }
            ));
        }
        assert!(near(tick.right, h.right_mass[t + 1]));
    }
    let cut = h.cut().unwrap_or(w.case.steps + 1);
    assert!(b.cut[0] <= cut && cut <= b.cut[1]);
    assert!(h.balance < 1e-9);
}
fn make(seed: u64) -> World {
    World::new(Case {
        steps: 52,
        dims: [13, 12, 6],
        density: 3.,
        diffusion: 1.8,
        ..Case::new(seed)
    })
}
fn at(x: usize, y: usize, z: usize) -> usize {
    x + 13 * (y + 12 * z)
}
fn compare(seed: u64, ty: usize) -> String {
    let mut w = make(seed);
    let sites = match ty {
        0 => vec![],
        1 => vec![(0, WALL), (at(1, 1, 0), WALL)],
        2 => vec![(at(6, 3, 3), WALL), (at(6, 8, 3), WALL)],
        3 => vec![(at(1, 0, 0), 1), (at(6, 3, 3), 4)],
        _ => unreachable!(),
    };
    for &(i, _) in &sites {
        assert_eq!(w.initial[i], FLUID);
    }
    let start = std::time::Instant::now();
    let b = crop(&w, &sites);
    let ms = start.elapsed().as_millis();
    let mut histories = vec![];
    for mask in 0..1 << sites.len() {
        for (j, &(i, g)) in sites.iter().enumerate() {
            w.initial[i] = if mask >> j & 1 == 0 { FLUID } else { g };
        }
        let h = w.full(8);
        check(&w, &h, &b);
        histories.push(h);
    }
    let mut cuts: Vec<_> = histories
        .iter()
        .map(|h| h.cut().unwrap_or(w.case.steps + 1))
        .collect();
    cuts.sort();
    let mut width = 0f64;
    let mut diff = 0;
    let mut cross = 0;
    let mut post = 0f64;
    for h in &histories {
        diff = diff.max(
            h.events
                .iter()
                .filter(|e| !histories[0].events.contains(e))
                .count(),
        );
        cross += h
            .events
            .iter()
            .filter(|e| {
                sites.iter().any(|&(i, _)| i == e.parent) != sites.iter().any(|&(i, _)| i == e.site)
            })
            .count();
        if let Some(t) = h.cut() {
            post = post.max(h.right_mass.last().unwrap() - h.right_mass[t]);
        }
        for j in &histories {
            for (&x, &y) in h.right_mass.iter().zip(&j.right_mass) {
                width = width.max((x - y).abs());
            }
        }
    }
    if ty == 0 {
        assert!(b.decided(0.05));
    }
    format!("{seed}\t{ty}\t{}\t{}\t{}\t{}\t{width:.9e}\t{:.9e}\t{diff}\t{cross}\t{post:.6}\t{}\t{:.4e}\t{ms}",cuts[0],cuts.last().unwrap(),b.cut[0],b.cut[1],b.width(),b.sweeps,b.max_shift)
}
#[test]
fn divergent_growth() {
    for ty in 0..=3 {
        eprintln!("{}", compare(70090, ty));
    }
}
#[test]
#[ignore = "frozen ensemble on distinct uncertain initial openings"]
fn ensemble() {
    let results: Vec<_> = (70090..70122u64)
        .into_par_iter()
        .map(|s| (0..=2).map(|ty| compare(s, ty)).collect::<Vec<_>>())
        .collect();
    eprintln!("seed\tgroup\tcut_min\tcut_max\tlo\thi\ttrue_width\tbound\tchanged\tcross\tpost\tsweeps\tshift\tms");
    for x in results.into_iter().flatten() {
        eprintln!("{x}");
    }
}
#[test]
#[should_panic(expected = "expected simple graph")]
fn reject_parallel_grain_faces() {
    let mut w = make(7);
    let mut e = w.edge[0];
    e.g *= 2.;
    w.edge.push(e);
    for (i, j) in [(e.i, e.j), (e.j, e.i)] {
        let nb = *w.adj[i].iter().find(|a| a.j == j).unwrap();
        w.adj[i].push(nb);
    }
    crop(&w, &[]);
}

use causal_matter::decisions::{Cover, Cube, Outcome};
fn direct_depth(h: &[History], worlds: &[usize], bits: usize, eps: f64) -> usize {
    if worlds.iter().all(|&i| {
        worlds.iter().all(|&j| {
            h[i].cut() == h[j].cut()
                && h[i]
                    .right_mass
                    .iter()
                    .zip(&h[j].right_mass)
                    .all(|(a, b)| (a - b).abs() <= eps)
        })
    }) {
        return 0;
    }
    (0..bits)
        .filter_map(|i| {
            let (a, b): (Vec<_>, Vec<_>) = worlds.iter().copied().partition(|x| x >> i & 1 == 0);
            if a.is_empty() || b.is_empty() {
                None
            } else {
                Some(1 + direct_depth(h, &a, bits, eps).max(direct_depth(h, &b, bits, eps)))
            }
        })
        .min()
        .unwrap()
}
fn decision(seed: u64) -> Vec<String> {
    let mut w = World::new(Case {
        seed,
        steps: 60,
        dims: [13, 12, 6],
        density: 2.45,
        diffusion: 1.8,
        anisotropy: 0.72,
        release: 0.039,
        ..Case::new(seed)
    });
    let ids = [at(6, 3, 3), at(6, 8, 3), at(1, 1, 0), 0];
    let original = w.initial.clone();
    let mut histories = vec![];
    let mut crossings = 0;
    let mut cuts = vec![];
    let mut after = 0f64;
    for mask in 0..16 {
        for (i, &j) in ids.iter().enumerate() {
            assert_eq!(original[j], FLUID);
            w.initial[j] = if mask >> i & 1 == 0 { FLUID } else { WALL };
        }
        let h = w.full(8);
        crossings += h
            .events
            .iter()
            .filter(|e| ids.contains(&e.site) != ids.contains(&e.parent))
            .count();
        let s = h.cut().unwrap_or(61);
        cuts.push(s);
        if s < 60 {
            after = after.max(h.right_mass[60] - h.right_mass[s]);
        }
        assert!(h.balance < 1e-9);
        histories.push(h);
    }
    cuts.sort();
    let mut cache = std::collections::HashMap::new();
    let mut lines = vec![];
    let mut simulate = |q: Cube| {
        cache
            .entry(q)
            .or_insert_with(|| {
                w.initial = original.clone();
                let mut undecided = vec![];
                for (i, &site) in ids.iter().enumerate() {
                    if q.read >> i & 1 == 0 {
                        undecided.push((site, WALL));
                    } else if q.ones >> i & 1 == 1 {
                        w.initial[site] = WALL;
                    }
                }
                let b = crop(&w, &undecided);
                for (mask, h) in histories.iter().enumerate() {
                    if mask & q.read == q.ones {
                        for (i, &site) in ids.iter().enumerate() {
                            w.initial[site] = if mask >> i & 1 == 0 { FLUID } else { WALL };
                        }
                        check(&w, h, &b);
                    }
                }
                Outcome {
                    cut: b.cut,
                    mass: b.ticks.iter().map(|t| t.right).collect(),
                }
            })
            .clone()
    };
    for eps in [5., 0.5, 0.05] {
        let early = Cover::build(4, eps, &mut simulate);
        let quick = early.solve(eps);
        let (l, u) = quick.gap();
        let all = Cover::build(4, 0., &mut simulate);
        let opt = all.solve(eps);
        let (ll, uu) = opt.gap();
        let brute = direct_depth(&histories, &(0..16).collect::<Vec<_>>(), 4, eps);
        assert!(l <= brute && brute <= u.unwrap());
        assert!(ll <= brute && brute <= uu.unwrap());
        let mut calls = [0; 2];
        let mut unread_cross = 0;
        for (mask, h) in histories.iter().enumerate() {
            for (j, (policy, cover)) in [(&quick, &early), (&opt, &all)].iter().enumerate() {
                let mut used = 0;
                let (q, out) = policy
                    .run(cover, |i| {
                        assert_eq!(used >> i & 1, 0);
                        used |= 1 << i;
                        mask >> i & 1 == 1
                    })
                    .unwrap();
                assert_eq!(used, q.read);
                calls[j] += q.read.count_ones();
                assert!(out.decided(eps) && out.cut[0] == h.cut().unwrap_or(61));
                for (&v, r) in h.right_mass[1..].iter().zip(&out.mass) {
                    assert!(v >= r.lo - 1e-8 && v <= r.hi + 1e-8);
                }
                if j == 1 {
                    let hidden = |k: usize| {
                        ids.iter()
                            .enumerate()
                            .any(|(i, &site)| k == site && used >> i & 1 == 0)
                    };
                    unread_cross += h
                        .events
                        .iter()
                        .filter(|e| hidden(e.site) != hidden(e.parent))
                        .count();
                }
            }
        }
        lines.push(format!("{seed}\t{eps}\t{}\t{}\t{crossings}\t{after:.6}\t{brute}\t{l}\t{}\t{}\t{}\t{ll}\t{}\t{}\t{}\t{unread_cross}",cuts[0],cuts[15],u.unwrap(),calls[0],early.solves,uu.unwrap(),calls[1],all.solves));
    }
    lines
}
#[test]
#[ignore = "exhaustive counterfactual, adaptive and independent brute policy comparison"]
fn competition() {
    let results: Vec<_> = (90017..90049u64).into_par_iter().map(decision).collect();
    eprintln!("seed\teps\tmin\tmax\tcross\tpost\tbrute\tlo\thi\treads16\tboxes\tloFull\thiFull\treadsFull16\tboxesFull\tunreadCross");
    for line in results.into_iter().flatten() {
        eprintln!("{line}");
    }
}
#[test]
#[ignore = "certified counterfactuals on original remote cases"]
fn recover() {
    let list: Vec<_> = (70090..70122u64)
        .into_par_iter()
        .map(|seed| {
            let mut w = make(seed);
            let c = Cover::build(2, 0., |q| {
                let mut unknown = vec![];
                for (i, j) in [0, 14].into_iter().enumerate() {
                    w.initial[j] = if q.ones >> i & 1 == 1 { WALL } else { FLUID };
                    if q.read >> i & 1 == 0 {
                        unknown.push((j, WALL));
                    }
                }
                let b = crop(&w, &unknown);
                Outcome {
                    cut: b.cut,
                    mass: b.ticks.iter().map(|t| t.right).collect(),
                }
            });
            let (lo, hi) = c.solve(0.05).gap();
            assert_eq!(Some(lo), hi);
            (seed, lo)
        })
        .collect();
    eprintln!(
        "Recovered {} / 32 with no queries",
        list.iter().filter(|x| x.1 == 0).count()
    );
    assert_eq!(list.iter().filter(|x| x.1 == 0).count(), 23);
}

#[test]
fn uncertain_kinetics_and_capacity_tie() {
    let mut w = make(81342452);
    w.case.steps = 8;
    let mut phases: Vec<_> = w.initial.iter().copied().map(States::one).collect();
    phases[0] = phases[0].with(WALL);
    let rates: Vec<_> = (0..phases.len())
        .map(|i| {
            let (lo, hi) = Carpet::new(w.case.seed, i, 8).split_bounds(4);
            Range { lo, hi }
        })
        .collect();
    let b = enclose(&w, phases, &rates);
    for s in [FLUID, WALL] {
        w.initial[0] = s;
        for end in [false, true] {
            let h = w.evolve(|i| if end { rates[i].hi } else { rates[i].lo });
            check(&w, &h, &b);
        }
    }
    w.case.steps = 1;
    let h = w.full(8);
    let i = h.absorbed.iter().position(|&x| x > 0.02).unwrap();
    let x = h.absorbed[i];
    for a in [x.next_down(), x, x.next_up()] {
        w.capacity[i] = a;
        let t = crop(&w, &[]);
        let z = t.ticks[0].phases[i];
        assert!(
            z.has(FLUID) && !z.certain(),
            "near tie must retain both possibilities"
        );
        check(&w, &w.full(8), &t);
    }
}
