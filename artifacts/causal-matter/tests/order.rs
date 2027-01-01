use causal_matter::{
    aperture::{envelope, Slit, CRITICAL, STEPS},
    certificate::Range,
    decisions::{Cover, Outcome},
    order::{scan, Swap},
};
fn finite_game(n: i32, num: i32, den: i32, s: i32) -> f64 {
    // All 4 decisions optimized independently in integer arithmetic.
    // The residual is piecewise affine, so its knots suffice.
    let mut worst = 0;
    for a in 0..=n {
        let mut best = i32::MAX;
        for b in 0..=n {
            let mut reply = 0;
            for y in 0..=n {
                let mut error = i32::MAX;
                for x in 0..=n {
                    if (a.max(y) - x.max(b)).abs() > s {
                        continue;
                    }
                    let e = [0, a, b, x, y]
                        .map(|z| {
                            (den * ((a - z).max(0) - (x - z).max(0))
                                + num * ((y - z).max(0) - (b - z).max(0)))
                            .abs()
                        })
                        .into_iter()
                        .max()
                        .unwrap();
                    error = error.min(e);
                }
                reply = reply.max(error);
                if reply >= best {
                    break;
                }
            }
            best = best.min(reply);
        }
        worst = worst.max(best);
    }
    worst as f64 / (n * den) as f64
}

#[test]
fn exact_constrained_four_move_game() {
    let n = 32;
    for (num, den) in [
        (1, 20),
        (1, 4),
        (1, 3),
        (2, 5),
        (1, 2),
        (3, 5),
        (5, 6),
        (19, 20),
        (1, 1),
    ] {
        let p = num as f64 / den as f64;
        for s in [0, 5, 15, 16, 17, 31, 32] {
            let sigma = s as f64 / n as f64;
            let theory = Swap::new(p, sigma, 0.).bound();
            let grid = finite_game(n, num, den, s);
            assert!(
                grid + 1e-14 >= theory && grid <= theory + 0.5 / n as f64 + 1e-14,
                "{p} {sigma} {grid} {theory}"
            );
            if den == 20 && num == 1 {
                eprintln!("support={sigma} bound={theory} grid={grid}");
            }
        }
    }
}
#[test]
fn continuous_exchange_strategy_at_contacts() {
    for j in 1..=77 {
        let p = j as f64 / 77.;
        for s in [0., 0.17, 0.4999999999, 0.5, 0.75, 1.] {
            for ai in 0..=100 {
                let a = ai as f64 / 100.;
                let policy = Swap::new(p, s, a);
                let b = policy.b;
                for yi in 0..=130 {
                    let y = yi as f64 / 130.;
                    let x = policy.reply(y);
                    assert!((a.max(y) - b.max(x)).abs() <= s + 1e-15);
                    for z in [0., a, b, x, y, 1.] {
                        let h = |t: f64| (t - z).max(0.);
                        let error = (h(a) + p * h(y) - h(x) - p * h(b)).abs();
                        assert!(error <= policy.bound() + 2e-15);
                    }
                }
            }
        }
    }
}
#[test]
fn compare_to_all_adaptive_strategies() {
    let n = 9;
    let known = [Slit::main(CRITICAL)];
    for steep in [false, true] {
        for nc in [1, 2, 4] {
            let mut depths = std::collections::BTreeSet::new();
            let mut chains = vec![vec![]; nc];
            let mut choices = vec![];
            for i in 0..n {
                let mut s = Slit::branch(i + 1, 0.0625);
                s.height.hi = 0.1875;
                if steep {
                    let w = 0.25 / 8f64.powi(i as i32);
                    s.span = Range { lo: w, hi: w };
                }
                s.alpha = 0.75 + ((n - i - 1) % nc) as f64 / 16. + (i / nc) as f64 / 128.;
                s.beta = 0.125 + ((n - i - 1) % nc) as f64 / 16.;
                choices.push(s);
                chains[i % nc].push(i);
            }
            let cover = Cover::build(n, 0., |q| {
                let mut v = known.to_vec();
                for (i, &original) in choices.iter().enumerate() {
                    let mut s = original;
                    if q.read >> i & 1 == 1 {
                        if q.ones >> i & 1 == 1 {
                            s.height.lo = s.height.hi;
                        } else {
                            s.height.hi = s.height.lo;
                        }
                    }
                    v.push(s);
                }
                let t = envelope(&v);
                Outcome {
                    cut: t.cut,
                    mass: t.mass.to_vec(),
                }
            });
            assert_eq!(cover.cells.len(), 1 << n);
            assert!(cover.cells.iter().any(|x| x.1.cut == [6, 6]));
            assert!(cover.cells.iter().any(|x| x.1.cut == [7, 7]));
            for eps in [1., 1e-2, 2e-3, 5e-4, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8] {
                let tree = cover.solve(eps);
                let (lb, ub) = tree.gap();
                assert_eq!(Some(lb), ub);
                let mut worst = 0;
                for (q, out) in &cover.cells {
                    let mut seen = 0;
                    let run = scan(&known, &choices, &chains, eps, |i| {
                        assert_eq!(seen >> i & 1, 0);
                        seen |= 1usize << i;
                        if q.ones >> i & 1 == 1 {
                            0.1875
                        } else {
                            0.0625
                        }
                    });
                    assert!(run.receipt.decided(eps));
                    assert_eq!(run.receipt.cut, out.cut);
                    for t in 0..=STEPS {
                        assert!(
                            run.receipt.mass[t].lo <= out.mass[t].lo
                                && run.receipt.mass[t].hi >= out.mass[t].hi
                        );
                    }
                    worst = worst.max(run.calls.len());
                }
                eprintln!(
                    "chains={nc} eps={eps} minimax={lb} rounds-depth={worst} states={}",
                    tree.states()
                );
                assert!(lb <= worst && worst <= nc * lb);
                depths.insert(lb);
            }
            if steep {
                assert!(depths.len() >= 4 && depths.contains(&1));
            }
        }
    }
}
#[test]
fn equal_amplitude_convex_branches_replay_the_joint_sum() {
    for num in 1..=16 {
        let p = num as f64 / 16.;
        for ai in 0..=16 {
            for yi in 0..=16 {
                let (a, y) = (ai as f64 / 16., yi as f64 / 16.);
                let b = a;
                let x = (1. - p) * a + p * y;
                for z in [0., 0.13, 0.24, 0.33] {
                    let response =
                        |v: f64| v * (0.375_f64 - z).max(0.) + (1. - v) * (0.21875_f64 - z).max(0.);
                    assert!(
                        (response(a) + p * response(y) - response(x) - p * response(b)).abs()
                            < 1e-15
                    );
                }
            }
        }
    }
    let r = Range { lo: 0., hi: 1. };
    let c = Cover::build(1, 0., |_| Outcome {
        cut: [1, 2],
        mass: vec![r],
    });
    assert_eq!(c.solve(0.1).gap(), (0, None));
}
