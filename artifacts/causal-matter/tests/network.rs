//! Compare local adaptive boxes to independently assembled full systems.
#[path = "../examples/network_reference.rs"]
mod direct;
use causal_matter::network::{adaptive, observe, Audit, Prediction, Tip, GATES, TICKS};
use rayon::prelude::*;
use std::collections::HashSet;
const ALT: [f64; 2] = [39. / 64., 63. / 64.];
fn index(n: usize, [side, x, y, z]: Tip) -> usize {
    x + n * (y + n * (z + n * side))
}
fn digit(h: Option<f64>, d: usize) -> bool {
    if d == 0 {
        return h.is_some();
    }
    let v = h.expect("queried a length despite known absence");
    v == 1. || ((v * (1u64 << d) as f64) as u64) & 1 == 1
}
fn compare(n: usize, thresholds: [f64; 2], inputs: &[Option<f64>], eps: f64, a: &Audit) {
    let prediction = a.output.as_ref().unwrap();
    let (times, b, g) = direct::reference(n, thresholds, inputs);
    assert_eq!(times, prediction.gates);
    assert!(prediction.width() <= eps);
    for t in 0..=TICKS {
        for (x, y) in [
            (b[t], prediction.mass[t]),
            (g[0][t], prediction.gate_mass[0][t]),
            (g[1][t], prediction.gate_mass[1][t]),
        ] {
            assert!(
                y.lo - 1e-12 <= x && x <= y.hi + 1e-12,
                "n={n} t={t} x={x} {y:?}"
            );
        }
    }
}
fn run(n: usize, g: [f64; 2], inputs: &[Option<f64>], eps: f64) -> Audit {
    let mut seen = HashSet::new();
    let result = adaptive(n, g, eps, 20, |s, d| {
        assert!(s[0] < 2 && s[1..].iter().all(|&k| k < n));
        assert!(seen.insert((s, d)));
        assert!(d == 0 || seen.contains(&(s, d - 1)));
        digit(inputs[index(n, s)], d)
    });
    assert_eq!(seen.len(), result.cost.bits());
    compare(n, g, inputs, eps, &result);
    result
}
#[test]
fn same_uniform_cut_and_wrong_in_both_directions() {
    let mut results = vec![];
    for s in 0..4 {
        let input = [0, 1].map(|j| {
            if s >> (1 - j) & 1 == 0 {
                None
            } else {
                Some(1.)
            }
        });
        let r = run(1, GATES, &input, 1e-8).output.unwrap();
        let full = observe(1, GATES, 1e-8, 18, |tip, d| digit(input[tip[0]], d));
        compare(1, GATES, &input, 1e-8, &full);
        eprintln!(
            "geometry={s:02b} gates={:?} B(12)={:?}",
            r.gates, r.mass[12]
        );
        results.push(r);
    }
    assert_eq!(
        results.iter().map(Prediction::cut).collect::<Vec<_>>(),
        [2, 3, 2, 2]
    );
    assert!(results[1].mass[12].lo > results[0].mass[12].hi.max(results[3].mass[12].hi) + 0.033);
}
#[test]
fn arbitrary_exterior_cannot_repair_the_corner_rule() {
    for n in [2, 3, 4, 5, 6, 7, 8, 9, 1 << 20] {
        for (mask, expected) in [[1, 2], [1, 3], [2, 2], [2, 2]].into_iter().enumerate() {
            let a = observe(n, ALT, 1., 8, |tip, d| {
                d > 0 || mask >> (1 - tip[0]) & 1 == 1
            });
            assert_eq!(a.output.unwrap().gates, expected);
            if n >= 9 {
                assert!(a.cost.presences < 2 * n.pow(3));
            }
        }
    }
}
fn synthetic(seed: u64, j: usize) -> Option<f64> {
    let mut x = seed.wrapping_add((j as u64).wrapping_mul(0x9e3779b97f4a7c15));
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^= x >> 31;
    (x & 1 != 0).then_some((x >> 12) as f64 / (1u64 << 52) as f64)
}
#[test]
#[ignore = "fresh continuous input controls and reversed probes"]
fn spectrum() {
    for n in [2usize, 3, 5] {
        let data: Vec<_> = (0xD36A00..=0xD36A3Fu64)
            .into_par_iter()
            .map(|seed| {
                let v: Vec<_> = (0..2 * n.pow(3)).map(|i| synthetic(seed, i)).collect();
                let mut z = vec![];
                for g in [GATES, ALT] {
                    let r = run(n, g, &v, 1e-6);
                    let uniform = observe(n, g, 1e-6, 20, |s, d| digit(v[index(n, s)], d));
                    compare(n, g, &v, 1e-6, &uniform);
                    let p = r.output.as_ref().unwrap();
                    let mut changed = v.clone();
                    let mut left = vec![true; v.len()];
                    let repeat = adaptive(n, g, 1e-6, 20, |tip, d| {
                        let i = index(n, tip);
                        left[i] = false;
                        digit(v[i], d)
                    });
                    assert_eq!(repeat.output.unwrap().gates, p.gates);
                    for (idx, &unread) in left.iter().enumerate() {
                        if unread {
                            changed[idx] = if v[idx].is_none() { Some(1.) } else { None };
                        }
                    }
                    compare(n, g, &changed, 1e-6, &r);
                    z.push((
                        p.cut(),
                        r.cost.bits(),
                        uniform.cost.bits(),
                        r.cost.mandatory,
                        left.iter().filter(|&&x| x).count(),
                    ));
                }
                z
            })
            .collect();
        for (k, g) in [GATES, ALT].iter().enumerate() {
            let mut totals = [0; 4];
            let mut hist = [0; 14];
            for row in &data {
                let (cut, a, u, m, l) = row[k];
                hist[cut] += 1;
                totals[0] += a;
                totals[1] += u;
                totals[2] += m;
                totals[3] += l;
            }
            eprintln!(
                "n={n} threshold={} cut2={} cut3={} bits={} uniform={} lower={} unseen={}",
                g[1], hist[2], hist[3], totals[0], totals[1], totals[2], totals[3]
            );
        }
    }
}
#[test]
#[ignore = "65536 local predictions versus independently solved growing networks"]
fn every_binary_shape() {
    let totals = (0..1usize << 16)
        .into_par_iter()
        .map(|mask| {
            let inputs: Vec<_> = (0..16)
                .map(|i| (mask >> i & 1 == 1).then_some(1.))
                .collect();
            let proof = adaptive(2, GATES, 0.001, 18, |s, d| digit(inputs[index(2, s)], d));
            compare(2, GATES, &inputs, 0.001, &proof);
            let p = proof.output.as_ref().unwrap();
            assert_eq!(p.cut(), 2);
            (
                usize::from(p.gates[0] == 1),
                proof.cost.bits(),
                proof.cost.mandatory,
            )
        })
        .reduce(|| (0, 0, 0), |(x, y, z), (a, b, c)| (x + a, y + b, z + c));
    eprintln!(
        "n=2 exhaustive first={} bits={} mandatory={}",
        totals.0, totals.1, totals.2
    );
    assert_eq!(totals.0, 32806);
}
#[test]
fn numerical_gate_equality_must_refuse() {
    let a = adaptive(1, [3589. / 5832., 31. / 32.], 0.1, 10, |_, _| false);
    assert!(a.output.is_err());
}

use causal_matter::network::{guided, sparse, Law, NO_EVENT};

fn fresh(n: usize, g: [f64; 2], law: Law, input: &[Option<f64>], width: f64) -> Audit {
    control(n, g, law, input, width, false)
}
fn control(
    n: usize,
    g: [f64; 2],
    law: Law,
    input: &[Option<f64>],
    width: f64,
    selective: bool,
) -> Audit {
    let cube = n.pow(3);
    let mut depth = vec![None; 2 * cube];
    let read = |s, d| {
        let pos = index(n, s);
        assert_eq!(d, depth[pos].map_or(0, |i: usize| i + 1));
        depth[pos] = Some(d);
        digit(input[pos], d)
    };
    let a = if selective {
        sparse(n, g, width, 20, law, read)
    } else {
        guided(n, g, width, 20, law, read)
    };
    assert_eq!(
        a.cost.bits(),
        depth.iter().flatten().map(|d| d + 1).sum::<usize>()
    );
    let pred = a.output.as_ref().unwrap();
    assert!(pred.width() <= width);
    assert!(a.cost.mandatory <= a.cost.bits());
    let hidden = if let Law::Hidden(h) = law {
        Some(h)
    } else {
        None
    };
    let persistent = |i: usize| match law {
        Law::Fast => false,
        Law::Persistent => true,
        _ => (i % n + i / n % n + i / n / n % n + i / cube) % 2 == 1,
    };
    // Perturb all unread presences. Visit both endpoints of every known
    // cylinder (including dyadic endpoints with two expansions).
    for mode in 0..3 {
        let mut other = input.to_vec();
        if mode != 0 {
            for (v, d) in other.iter_mut().zip(&depth) {
                if let Some(k) = d {
                    if let Some(x) = v {
                        let q = (1u64 << k) as f64;
                        *x = ((*x * q).floor().min(q - 1.) + f64::from(mode == 2)) / q;
                    }
                } else {
                    *v = if v.is_none() { Some(1.) } else { None };
                }
            }
        }
        let (gates, b, curves, traps) = if matches!(law, Law::Moving) {
            direct::moving(n, g, &other).0
        } else {
            direct::replay(n, g, &other, &persistent, hidden)
        };
        assert_eq!(
            pred.gates,
            gates.map(|t| if t > pred.decision_ticks { NO_EVENT } else { t })
        );
        if hidden.is_some() {
            assert_eq!(
                pred.traps,
                traps.map(|t| if t >= pred.cut() || t > pred.decision_ticks {
                    NO_EVENT
                } else {
                    t
                })
            );
        }
        for (t, x) in b.into_iter().enumerate() {
            let r = pred.mass[t];
            assert!(r.lo - 1e-12 <= x && x <= r.hi + 1e-12, "B({t})={x} {r:?}");
            for (curve, bounds) in curves.iter().zip(&pred.gate_mass) {
                let y = curve[t];
                let r = bounds[t];
                assert!(r.lo - 1e-12 <= y && y <= r.hi + 1e-12);
            }
        }
    }
    a
}
#[test]
fn unknown_kinetics_change_an_unreported_trap() {
    // Calibrate a threshold on an interior length. Approach it from both
    // directions. The reported gate schedules remain unchanged.
    let g = [8., 0.5];
    let sim = |x: f64, h: f64| direct::replay(1, g, &[Some(x), None], &|_| true, Some([h, 8.]));
    let mut low = 0.;
    let mut high = 2.;
    for _ in 0..52 {
        let h = (high + low) / 2.;
        if sim(1. / 3., h).3[0] == 1 {
            low = h
        } else {
            high = h
        }
    }
    for d in [10, 16, 22, 28] {
        let dx = 2f64.powi(-d);
        let pair = [1. / 3. - dx, 1. / 3. + dx].map(|x| {
            let input = [Some(x), None];
            fresh(1, g, Law::Hidden([low, 8.]), &input, 1e-7)
        });
        let [a, b] = pair.each_ref().map(|r| r.output.as_ref().unwrap());
        assert_eq!(a.gates, b.gates);
        assert_eq!(a.traps[0], 1);
        assert!(b.traps[0] > 1);
        assert!(b.mass[2].lo > a.mass[2].hi + 9e-7);
        eprintln!(
            "hidden d={d} h={low} depths={:?} gates={:?} trap={:?} gap={}",
            pair.each_ref().map(|r| r.cost.digits),
            a.gates,
            [a.traps, b.traps],
            b.mass[2].lo - a.mass[2].hi
        );
        assert!(pair.iter().all(|r| r.cost.digits >= d as usize - 2));
    }
    for k in 1..40 {
        let _ = fresh(
            1,
            g,
            Law::Hidden([k as f64 / 32., 1.]),
            &[Some(0.75), None],
            1e-6,
        );
    }
}
#[test]
fn near_tie_refuses_under_feedback() {
    let proof = guided(
        1,
        [3589. / 5832., 31. / 32.],
        1e-3,
        8,
        Law::Checkerboard,
        |_, _| false,
    );
    assert!(proof.output.is_err());
}
#[test]
#[ignore = "fresh response controls including no-capture, late-capture, mixed and hidden growth"]
fn history_specific_adjoint() {
    for n in [1usize, 2, 4] {
        for law in [
            Law::Fast,
            Law::Checkerboard,
            Law::Persistent,
            Law::Hidden([0.5625, 0.875]),
        ] {
            let hidden = matches!(law, Law::Hidden(_));
            let seed = if hidden { 0x71a9d600 } else { 0xa1317000 };
            let widths = if hidden { 1e-7 } else { 1e-6 };
            let cases = if hidden { 128 } else { 64 };
            let spectra: Vec<_> = (0..cases)
                .into_par_iter()
                .map(|j| {
                    let s = if j < 64 {
                        seed + j
                    } else {
                        0x40b75d00u64 + j - 64
                    };
                    let mut out = vec![];
                    let v: Vec<_> = (0..2 * n.pow(3)).map(|i| synthetic(s, i)).collect();
                    for gate in [GATES, ALT, [1.375, 1.625], [8., 8.]]
                        .into_iter()
                        .chain(hidden.then_some([0.5, 8.]))
                    {
                        for kinetic in [law]
                            .into_iter()
                            .chain(hidden.then_some(Law::Hidden([39. / 64.; 2])))
                        {
                            let a = fresh(n, gate, kinetic, &v, widths);
                            let p = a.output.unwrap();
                            out.push((a.cost.bits(), a.cost.mandatory, p.gates, p.traps));
                        }
                    }
                    out
                })
                .collect();
            let mut count = [0usize; 4];
            let mut routes = std::collections::BTreeMap::new();
            let mut traps = std::collections::BTreeMap::new();
            for (bits, lower, g, h) in spectra.into_iter().flatten() {
                count[0] += 1;
                count[1] += bits;
                count[2] += lower;
                count[3] += usize::from(g[0].max(g[1]) == NO_EVENT);
                *routes.entry(g).or_insert(0) += 1;
                *traps.entry(h).or_insert(0) += 1;
            }
            let label = if hidden {
                "Hidden (two settings)".to_owned()
            } else {
                format!("{law:?}")
            };
            eprintln!("n={n} law={label} [runs,reads,necessary,uncut]={count:?} gates={routes:?} traps={traps:?}");
            assert!(routes.len() >= 3 && count[3] >= 64);
            if hidden {
                assert!(traps.len() >= 2);
            }
        }
    }
}

#[test]
fn rational_tie_and_separated_neighbors() {
    // x=260/1853, r=1853/3446. In symmetric arms the exact first
    // B,F,G,u,v numerators below all solve the same five-row system.
    let [b, f, g, u, v] = [2579, 3845, 2790, 4009, 3446];
    let load = 37 * 128;
    assert_eq!(
        [
            4 * b - 2 * g,
            3 * f - u - g,
            4 * g - f - b,
            3 * u - v - f,
            2 * v + 1853 - u
        ],
        [load; 5]
    );
    assert_eq!(g * 256, 155 * 4608);
    let h = 155. / 256.;
    let solve = |threshold| {
        guided(1, [threshold, 2.], 1e-3, 8, Law::Checkerboard, |_, d| {
            d == 0 || ((260u64 << d) / 1853) & 1 == 1
        })
    };
    assert!(matches!(
        solve(h).output,
        Err(causal_matter::network::Refusal::Gate {
            index: 0,
            tick: 1,
            ..
        })
    ));
    assert_eq!(solve(h - 2f64.powi(-44)).output.unwrap().gates, [1, 13]);
    assert_eq!(solve(h + 2f64.powi(-44)).output.unwrap().gates, [2, 13]);
}

#[test]
#[ignore = "full moving-domain oracle checks and altered geometry"]
fn moving_domains() {
    for n in [1usize, 2, 4] {
        let ensemble: Vec<_> = (0x97701100..=0x9770113fu64)
            .into_par_iter()
            .map(|s| {
                let original: Vec<_> = (0..2 * n.pow(3)).map(|i| synthetic(s, i)).collect();
                let mut records = Vec::new();
                for g in [GATES, ALT, [1.375, 1.625], [8., 8.]] {
                    let a = fresh(n, g, Law::Moving, &original, 1e-6);
                    let p = a.output.unwrap();
                    let (_, local) = direct::moving(n, g, &original);
                    let mut hist = [0; 14];
                    for (&x, t) in original.iter().zip(local) {
                        if x.is_some() {
                            hist[t] += 1;
                        }
                    }
                    records.push((a.cost.bits(), a.cost.mandatory, p.gates, hist));
                }
                records
            })
            .collect();
        let mut total = [0usize; 2];
        let mut seals = [0; 14];
        let mut gates = std::collections::BTreeMap::new();
        for (reads, lower, p, q) in ensemble.into_iter().flatten() {
            total[0] += reads;
            total[1] += lower;
            *gates.entry(p).or_insert(0) += 1;
            for (t, s) in seals.iter_mut().zip(q) {
                *t += s;
            }
        }
        eprintln!("moving n={n} [reads,necessary]={total:?} local={seals:?} gates={gates:?}");
        assert!(seals.iter().filter(|&&v| v > 0).count() >= 2);
        assert!(gates.len() >= 3);
    }
}

#[test]
fn moving_extinction_and_inventory() {
    for n in 1usize..=5 {
        let full = vec![Some(1.); 2 * n.pow(3)];
        for g in [[0.01; 2], [16.; 2]] {
            let (_, events) = direct::moving(n, g, &full);
            assert!(events.iter().all(|&s| s <= 4));
            assert!(events
                .iter()
                .enumerate()
                .all(|(j, &s)| s <= 3 || j % n.pow(3) == 0));
            if n == 1 {
                assert_eq!(events, [4, 4]);
            }
            fresh(n, g, Law::Moving, &full, 1e-6);
            eprintln!(
                "extinction n={n} gates={g:?} max={}",
                events.iter().max().unwrap()
            );
        }
    }
}

#[test]
fn last_exception_needs_both_prefixes() {
    let d = 20;
    let z = 4625. / 7632.;
    let q = 4f64.powi(-4) / 32.;
    let delta = 37. / 72. * q * 2f64.powi(-d) / 8.;
    let g = [z - delta, 16.];
    let b = 2f64.powi(-2 * d) / 3.;
    let mut visits = Vec::new();
    let base = guided(1, g, 45., 4, Law::Fast, |s, k| {
        if k == d as usize {
            visits.push(s[0]);
        }
        digit(Some(b), k)
    });
    assert_eq!(base.output.unwrap().gates, [1, NO_EVENT]);
    assert_eq!(visits.len(), 2);
    let last = visits[1];
    let mut v = [Some(b); 2];
    v[last] = Some(b + 2f64.powi(-d));
    let other = fresh(1, g, Law::Fast, &v, 45.);
    assert_eq!(other.output.unwrap().gates, [2, NO_EVENT]);
    assert!(other.cost.bits() >= 2 * (d as usize + 1));
    eprintln!(
        "exception index={last} d={d} charged={} sufficient={}",
        other.cost.bits(),
        2 + d
    );
}

#[test]
#[ignore = "sparse assignment and hidden suffix comparisons"]
fn sparse_audit() {
    for n in [1usize, 2, 4, 6] {
        for law in [
            Law::Fast,
            Law::Checkerboard,
            Law::Persistent,
            Law::Moving,
            Law::Hidden([39. / 64.; 2]),
        ] {
            let data: Vec<_> = (0xa4c50100..=0xa4c5012fu64)
                .into_par_iter()
                .map(|seed| {
                    let input: Vec<_> = (0..2 * n.pow(3)).map(|j| synthetic(seed, j)).collect();
                    [GATES, [1.375, 1.625]].map(|g| {
                        let a = control(n, g, law, &input, 1e-6, true);
                        let b =
                            guided(n, g, 1e-6, 20, law, |tip, d| digit(input[index(n, tip)], d));
                        assert_eq!(
                            a.output.as_ref().unwrap().gates,
                            b.output.as_ref().unwrap().gates
                        );
                        assert!(
                            b.cost.bits() >= a.cost.mandatory && a.cost.bits() >= b.cost.mandatory
                        );
                        [
                            a.cost.bits(),
                            b.cost.bits(),
                            a.cost.mandatory,
                            2 * n.pow(3) - a.cost.presences,
                            a.cost.updates,
                            b.cost.updates,
                        ]
                    })
                })
                .collect();
            let mut totals = [0usize; 6];
            for row in data.into_iter().flatten() {
                for (tot, val) in totals.iter_mut().zip(row) {
                    *tot += val;
                }
            }
            eprintln!(
                "sparse {n} {law:?} bits/full/necessary/unseen/updates/full_updates={totals:?}"
            );
        }
    }
    let r = sparse(1, [155. / 256., 2.], 1e-3, 8, Law::Checkerboard, |_, d| {
        d == 0 || ((260u64 << d) / 1853) & 1 == 1
    });
    assert!(matches!(
        r.output,
        Err(causal_matter::network::Refusal::Gate {
            index: 0,
            tick: 1,
            ..
        })
    ));
}

#[test]
fn moving_tie_and_adjacent_decisions() {
    // x=112/131 gives h=243/262, so the v diagonal is 1029/262.
    let [b, f, g, u, v] = [319, 457, 342, 437, 262];
    assert_eq!(
        [
            4 * b - 2 * g,
            3 * f - u - g,
            4 * g - f - b,
            3 * u - v - f,
            1029 - u
        ],
        [592; 5]
    );
    assert_eq!(g * 32, 19 * 576);
    let h = 19. / 32.;
    for selective in [false, true] {
        let solve = |a| {
            let read = |_: Tip, d: usize| d == 0 || ((112u64 << d) / 131) & 1 == 1;
            if selective {
                sparse(1, [a, 2.], 1e-6, 8, Law::Moving, read)
            } else {
                guided(1, [a, 2.], 1e-6, 8, Law::Moving, read)
            }
        };
        assert!(matches!(
            solve(h).output,
            Err(causal_matter::network::Refusal::Gate {
                index: 0,
                tick: 1,
                ..
            })
        ));
        assert_eq!(solve(h - 2f64.powi(-44)).output.unwrap().gates, [1, 13]);
        assert_eq!(solve(h + 2f64.powi(-44)).output.unwrap().gates, [2, 13]);
    }
}

#[test]
fn sparse_hidden_unread_below_jump() {
    // The broader sparse cohort uses a looser width than the jump
    // threshold. Protect the fixed-presence lower audit separately.
    let cells = [None, Some(0.), Some(1.), Some(1. / 3.), Some(0.5)];
    let inputs: Vec<_> = (0..432).map(|i| cells[(31 * i) % 5]).collect();
    let law = Law::Hidden([39. / 64., 0.875]);
    let a = control(6, GATES, law, &inputs, 1e-7, true);
    let b = guided(6, GATES, 1e-7, 20, law, |tip, d| {
        digit(inputs[index(6, tip)], d)
    });
    let p = a.output.unwrap();
    assert_eq!(p.traps, b.output.unwrap().traps);
    assert!(p.traps.iter().all(|&t| t < p.cut()));
    assert!(a.cost.presences < inputs.len());
    assert!(
        a.cost.mandatory > 0
            && a.cost.mandatory <= b.cost.bits()
            && b.cost.mandatory <= a.cost.bits()
    );
    eprintln!(
        "sparse-hidden necessary={} spent={} unseen={}",
        a.cost.mandatory,
        a.cost.bits(),
        inputs.len() - a.cost.presences
    );
}

use causal_matter::network::memory::{read_late, CLOCKS};
#[test]
fn same_topology_different_after_seal() {
    let interval = |value| {
        read_late(1, 4, 2f64.powi(-30), |_, _| value)
            .increment
            .unwrap()
    };
    let lo = interval(true);
    let hi = interval(false);
    assert!(hi.lo > lo.hi);
    for (z, range) in [(0., hi), (1., lo)] {
        let ((times, b, _, _), traps) = direct::moving(1, CLOCKS, &[Some((1. + z) / 8.); 2]);
        assert_eq!(times, [2, 3]);
        assert_eq!(traps, [2, 2]);
        assert!(range.contains(b[4] - b[3]));
    }
    eprintln!(
        "memory same_clocks low={lo:?} high={hi:?} gap={}",
        hi.lo - lo.hi
    );
    for t in [18, 64, 128, 256] {
        let proof = read_late(1 << 20, t, 2f64.powi(-26), |_, _| {
            panic!("long lag should need no geometry")
        });
        assert_eq!(proof.cost.bits(), 0);
        assert!(proof.increment.unwrap().width() <= 2f64.powi(-26));
    }
}
#[test]
#[ignore = "independent post-isolation observations on all cylinders"]
fn post_seal_measurement() {
    for n in [1usize, 2, 4] {
        for t in [4, 7, 12] {
            let totals = (0x7d0c00..=0x7d0c1fu64)
                .into_par_iter()
                .map(|seed| {
                    let input: Vec<_> = (0..2 * n.pow(3))
                        .map(|j| {
                            synthetic(seed, j)
                                .unwrap_or_else(|| ((17 * j + seed as usize) % 257) as f64 / 257.)
                        })
                        .collect();
                    let mut depths = vec![0usize; input.len()];
                    let eps = 2f64.powi(-26);
                    let a = read_late(n, t, eps, |site, d| {
                        let j = index(n, site);
                        assert_eq!(d, depths[j] + 1);
                        depths[j] = d;
                        digit(Some(input[j]), d)
                    });
                    let y = a.increment.unwrap();
                    assert_eq!(a.cost.bits(), depths.iter().sum::<usize>());
                    assert!(y.width() <= eps && a.cost.mandatory <= a.cost.bits());
                    for end in [None, Some(0.), Some(1.)] {
                        let values: Vec<_> = input
                            .iter()
                            .zip(&depths)
                            .map(|(&x, &d)| {
                                let q = (1u64 << d) as f64;
                                let z = if let Some(b) = end {
                                    ((x * q).floor() + b) / q
                                } else {
                                    x
                                };
                                Some((1. + z) / 8.)
                            })
                            .collect();
                        let ((times, b, _, _), seals) = direct::moving(n, CLOCKS, &values);
                        assert_eq!(times, [2, 3]);
                        assert!(seals.iter().all(|&s| s == 2));
                        assert!(y.lo - 1e-13 <= b[t] - b[t - 1] && b[t] - b[t - 1] <= y.hi + 1e-13);
                    }
                    (
                        a.cost.bits(),
                        a.cost.mandatory,
                        depths.iter().filter(|&&d| d == 0).count(),
                    )
                })
                .reduce(|| (0, 0, 0), |(a, b, c), (x, y, z)| (a + x, b + y, c + z));
            eprintln!("memory n={n} t={t} reads/necessary/unseen={totals:?}");
        }
    }
}
