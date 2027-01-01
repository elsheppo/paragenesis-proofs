use causal_matter::{
    certificate::Range as R,
    network::{exchange::residence::*, Refusal, Tip, TICKS},
};
fn run(n: usize, x: &[f64], limits: [f64; 2], mode: Motion) -> Record {
    let xx = x.iter().map(|&v| R { lo: v, hi: v }).collect::<Vec<_>>();
    let y = enclose(n, &xx, limits, mode).unwrap();
    let b = y.balances.unwrap();
    for u in b {
        let q = u.total();
        assert!(
            q.lo <= b[0].total().hi && q.hi >= b[0].total().lo,
            "{q:?} != {:?}",
            b[0].total()
        );
        assert!(q.width() < 1e-8 * q.hi, "{q:?}");
    }
    y
}
#[test]
fn lag_coefficients() {
    for s in [0., 1e-8, 0.03125, 0.125, 1., 4., fold::SIGMA, 9.] {
        let k = Kernel::new(s);
        let r = s.sqrt();
        let (a, b) = if s == 0. {
            (1., 1.)
        } else {
            (r / r.tanh(), r / r.sinh())
        };
        for (v, x) in [
            (k.a, a),
            (k.b, b),
            (k.same[1], (a - b * b) * 0.5),
            (k.far[1], b * (a - 1.) * 0.5),
        ] {
            assert!(v.lo <= x + 1e-15 && v.hi >= x - 1e-15, "{v:?} {x}");
        }
        // Independent spectral sum after the first lag. O(N^-3) tail or better.
        for age in 2..TICKS {
            let mut r = [0.; 2];
            for j in (1..=30000).rev() {
                let u = s / (s + (std::f64::consts::PI * j as f64).powi(2));
                r[j % 2] += 2. * (1. - u) * u.powi(age as i32);
            }
            for (v, x) in [(k.same[age], r[1] + r[0]), (k.far[age], r[1] - r[0])] {
                assert!(
                    v.lo <= x + 5e-14 && v.hi >= x - 5e-14,
                    "{v:?} {x} {s} {age}"
                );
                assert!(v.width() < 1e-8);
            }
        }
    }
}
#[test]
fn reversal_and_unsound_corners_persist() {
    for sigma in [0., 1. / 65536.] {
        let mode = Motion::Feedback {
            sigma,
            theta: 23. / 16.,
            speed: 1.,
        };
        let y = |x: [f64; 2]| run(1, &x, [9. / 16., 101. / 128.], mode).prediction;
        let interior = y([1. / 2048., 15. / 16.]);
        assert_eq!(interior.gates, [2, 2]);
        for x in [0., 1. / 1024.] {
            for z in [0., 1.] {
                let a = y([x, z]);
                assert_eq!(a.gates, [2, 3]);
                assert!(a.mass[2].hi + 0.004 < interior.mass[2].lo);
            }
        }
        let mut x = [1.; 16];
        x[1] = 0.;
        let [a, b] = [x, [1.; 16]].map(|v| {
            run(
                2,
                &v,
                [233. / 256., 31. / 32.],
                Motion::Feedback {
                    sigma,
                    theta: 75. / 128.,
                    speed: 1.,
                },
            )
            .prediction
        });
        assert!(a.mass[1].hi < b.mass[1].lo && a.mass[2].lo > b.mass[2].hi);
        assert_eq!([a.gates, b.gates], [[4, 5], [5, 5]]);
    }
}
#[test]
fn one_sided_gate() {
    let exact = 389. / 792.;
    let sim = |sigma, gate| {
        run(
            1,
            &[1.; 2],
            [gate, 0.5],
            Motion::Feedback {
                sigma,
                theta: 0.,
                speed: 1.,
            },
        )
        .prediction
    };
    let a = sim(0., exact - 1e-10);
    let b = sim(0., exact + 1e-10);
    assert!(a.gate_mass[0][1].contains(exact));
    assert_eq!(a.gates, [1, 1]);
    assert_eq!(b.gates, [2, 1]);
    for l in [6, 12, 20, 28, 36] {
        let s = 2f64.powi(-l);
        let c = sim(s, exact);
        assert_eq!(c.gates, b.gates);
        assert!(c.gate_mass[0][1].hi < exact.next_down());
        assert!((c.mass[2].mid() - b.mass[2].mid()).abs() < s);
        assert!((a.mass[2].mid() - c.mass[2].mid()).abs() > 1e-3);
    }
    let v = R { lo: 1., hi: 1. };
    assert!(matches!(
        enclose(
            1,
            &[v; 2],
            [exact, 0.5],
            Motion::Feedback {
                sigma: 0.,
                theta: 0.,
                speed: 1.
            }
        ),
        Err(Refusal::Gate {
            index: 0,
            tick: 1,
            ..
        })
    ));
}
#[test]
fn order_of_lost_signal() {
    for reset in [Reset::Keep, Reset::Satellite, Reset::Both] {
        for residual in [0., 0.25] {
            let mode = Motion::Fold { residual, reset };
            let mut last = [R::default(); 2];
            let base = run(1, &[0.; 2], [1.125; 2], mode).prediction;
            for d in 3..=12 {
                let x = 2f64.powi(-d);
                let y = run(1, &[x; 2], [1.125; 2], mode);
                assert_eq!(y.prediction.gates, [2, 2]);
                for (j, v) in last.iter_mut().enumerate() {
                    let a = y.prediction.mass[1 + j];
                    let b = base.mass[1 + j];
                    let u = R {
                        lo: (a.lo - b.hi).next_down(),
                        hi: (a.hi - b.lo).next_up(),
                    };
                    assert!(u.lo > 0.);
                    if d >= 9 {
                        let factor = if j == 0 || residual == 0. || reset == Reset::Both {
                            4.
                        } else {
                            2.
                        };
                        let lo = (v.lo / u.hi).next_down();
                        let hi = (v.hi / u.lo).next_up();
                        assert!(
                            lo > factor - 0.08 && hi < factor + 0.08,
                            "{d} {j} {reset:?} {residual} {lo} {hi}"
                        );
                    }
                    *v = u;
                }
            }
        }
    }
}
fn check_cylinder(n: usize, pattern: usize, mode: Motion, g: [f64; 2], l: i32) {
    let mut depths = vec![0; 2 * n.pow(3)];
    let mut words = vec![0usize; depths.len()];
    let mut x = vec![0.; depths.len()];
    for (i, v) in x.iter_mut().enumerate() {
        *v = match pattern {
            0 => 0.,
            1 => 1.,
            _ => ((17 * pattern + 317 * i + i * i) % 1024) as f64 / 1024.,
        }
    }
    let w = 2f64.powi(-l);
    let a = predict(n, g, mode, w, |[a, i, j, k]: Tip, d| {
        let r = i + n * (j + n * (k + n * a));
        assert_eq!(depths[r] + 1, d);
        let b = x[r] == 1. || (x[r] * (1usize << d) as f64) as usize % 2 == 1;
        depths[r] = d;
        words[r] = 2 * words[r] + usize::from(b);
        b
    });
    assert_eq!(depths.iter().sum::<usize>(), a.bits);
    let y = a.checked.unwrap();
    if let Motion::Fold { residual, reset } = mode {
        if pattern == 0 && g[0] == g[1] {
            assert!(a.bits >= fold::required(n, y.cut() == 2, residual, reset, w, a.radius));
        }
    }
    assert!(y.width() <= w);
    for corner in 0..=3 {
        let mut alt = x.clone();
        if corner != 0 {
            for (j, v) in alt.iter_mut().enumerate() {
                let bit = match corner {
                    1 => 0,
                    2 => 1,
                    _ => j % 2,
                };
                *v = (words[j] + bit) as f64 / (1usize << depths[j]) as f64;
            }
        }
        let other = run(n, &alt, g, mode).prediction;
        assert_eq!(other.gates, y.gates);
        for t in 1..=TICKS {
            for (v, s) in [
                (y.mass[t], other.mass[t]),
                (y.gate_mass[0][t], other.gate_mass[0][t]),
                (y.gate_mass[1][t], other.gate_mass[1][t]),
            ] {
                assert!(v.lo <= s.hi && v.hi >= s.lo, "{v:?} {s:?} {mode:?} {t}");
            }
        }
    }
}
#[test]
fn readings_cover_hidden_completions() {
    for n in [1, 3] {
        for p in 0..5 {
            for reset in [Reset::Keep, Reset::Satellite, Reset::Both] {
                for g in [[0.75; 2], [1.125; 2], [0.75, 1.125]] {
                    check_cylinder(
                        n,
                        p,
                        Motion::Fold {
                            residual: 0.25,
                            reset,
                        },
                        g,
                        26,
                    );
                }
            }
            for sigma in [0., 0.125, 1., 4., 9.] {
                check_cylinder(
                    n,
                    p,
                    Motion::Feedback {
                        sigma,
                        theta: 0.5625,
                        speed: 0.25,
                    },
                    [0.5, 0.875],
                    24,
                );
            }
        }
    }
}
