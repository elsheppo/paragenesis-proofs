//! Protocol against the independently assembled, uneliminated solver.
#[path = "../examples/exchange_reference.rs"]
mod full;
use causal_matter::network::{
    exchange::{predict, weighted},
    Prediction, Tip, TICKS,
};
use rayon::prelude::*;

fn inspect(
    n: usize,
    x: &[f64],
    g: [f64; 2],
    theta: f64,
    speed: f64,
    width: f64,
) -> (Prediction, [usize; 6]) {
    assess(n, x, g, theta, speed, width, false)
}
fn assess(
    n: usize,
    x: &[f64],
    g: [f64; 2],
    theta: f64,
    speed: f64,
    width: f64,
    adjusted: bool,
) -> (Prediction, [usize; 6]) {
    let mut depths = vec![0; x.len()];
    let mut prefixes = vec![0u64; x.len()];
    let index = |[a, i, j, k]: Tip| i + n * (j + n * (k + n * a));
    let query = |tip: Tip, d: usize| {
        let j = index(tip);
        assert_eq!(d, depths[j] + 1);
        assert!(d <= 52);
        depths[j] = d;
        let value = x[j] == 1. || ((x[j] * (1u64 << d) as f64) as u64 & 1) != 0;
        prefixes[j] = 2 * prefixes[j] + u64::from(value);
        value
    };
    let audit = if adjusted {
        weighted(n, g, theta, speed, width, query)
    } else {
        predict(n, g, theta, speed, width, query)
    };
    let c = audit.cost;
    assert_eq!(depths.iter().sum::<usize>(), c.bits());
    assert!(c.mandatory <= c.bits());
    let y = audit.output.unwrap();
    assert!(y.width() <= width);
    let mut outcomes = [1, c.bits(), c.mandatory, usize::from(y.cut() > TICKS), 0, 0];
    let mut closures = vec![];
    for side in [None, Some(0), Some(1)] {
        let mut alt = x.to_vec();
        if let Some(b) = side {
            for (j, v) in alt.iter_mut().enumerate() {
                *v = (prefixes[j] + b) as f64 / (1u64 << depths[j]) as f64;
            }
        }
        let r = full::paced(n, &alt, g, theta, speed);
        assert_eq!(r.gates, y.gates);
        for t in 0..=TICKS {
            for (q, u) in [
                (r.mass[t], y.mass[t]),
                (r.gate_mass[0][t], y.gate_mass[0][t]),
                (r.gate_mass[1][t], y.gate_mass[1][t]),
            ] {
                assert!(
                    u.lo - 1e-12 <= q && q <= u.hi + 1e-12,
                    "t={t} ref={q} vs {u:?}"
                );
            }
        }
        if side.is_none() {
            outcomes[4] = r.closed.iter().filter(|&&t| t <= TICKS).count();
            closures = r.closed;
        } else if closures != r.closed {
            outcomes[5] += 1;
        }
    }
    (y, outcomes)
}

#[test]
fn a_dyadic_rectangle_with_the_wrong_cut_at_every_corner() {
    let mut values = vec![];
    for u in [0., 1. / 1024.] {
        for z in [0., 1., 15. / 16.] {
            let (y, _) = inspect(1, &[u, z], [9. / 16., 101. / 128.], 23. / 16., 1., 1e-10);
            eprintln!(
                "corner x={u},{z} events={:?} B2={:?} B12={:?}",
                y.gates, y.mass[2], y.mass[12]
            );
            values.push(y);
        }
    }
    let mid = inspect(
        1,
        &[1. / 2048., 15. / 16.],
        [9. / 16., 101. / 128.],
        23. / 16.,
        1.,
        1e-10,
    )
    .0;
    eprintln!(
        "corner interior events={:?} B2={:?} B12={:?}",
        mid.gates, mid.mass[2], mid.mass[12]
    );
    assert_eq!(mid.gates, [2, 2]);
    for j in [0, 1, 3, 4] {
        assert_eq!(values[j].gates, [2, 3]);
        assert!(mid.mass[2].lo > values[j].mass[2].hi + 0.004);
    }
}
#[test]
fn reversal_and_ledger() {
    let mut x = [1.; 16];
    x[1] = 0.;
    let args = [233. / 256., 31. / 32.];
    let [a, b] = [x, [1.; 16]].map(|v| inspect(2, &v, args, 75. / 128., 1., 1e-9).0);
    assert!(a.mass[1].hi < b.mass[1].lo && a.mass[2].lo > b.mass[2].hi);
    assert_eq!([a.gates, b.gates], [[4, 5], [5, 5]]);
}

fn add(mut a: [usize; 6], b: [usize; 6]) -> [usize; 6] {
    for j in 0..6 {
        a[j] += b[j]
    }
    a
}

#[test]
fn dyadic_square() {
    let mut totals = [0; 6];
    for i in 0..=16 {
        for j in 0..=16 {
            let x = [i as f64 / 16., j as f64 / 16.];
            totals = add(
                totals,
                inspect(1, &x, [9. / 16., 101. / 128.], 23. / 16., 1., 1e-6).1,
            );
        }
    }
    eprintln!("exchange dyadics {totals:?}");
}

#[test]
#[ignore = "independent fresh controls with simultaneous adversarial alternatives"]
fn exchange_holdout() {
    cohort(0xb85000, false);
}
#[test]
#[ignore = "second, paired seed set for acquisition comparison"]
fn weighted_holdout() {
    cohort(0xd41000, false);
    cohort(0xd41000, true);
}
fn cohort(first: u64, adjusted: bool) {
    for n in [1usize, 2, 4] {
        for speed in [1., 0.25, 1. / 64., 0.] {
            let totals = (first..first + 32)
                .into_par_iter()
                .map(|seed| {
                    let mut z = seed;
                    let x: Vec<_> = (0..2 * n.pow(3))
                        .map(|_| {
                            z = z.wrapping_add(0x9e3779b97f4a7c15);
                            let mut a = z;
                            a = (a ^ (a >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
                            a = (a ^ (a >> 27)).wrapping_mul(0x94d049bb133111eb);
                            ((a ^ (a >> 31)) >> 12) as f64 / (1u64 << 52) as f64
                        })
                        .collect();
                    let mut total = [0; 6];
                    for theta in [13. / 16., 9. / 16.] {
                        for g in [[0.5, 7. / 8.], [13. / 16., 9. / 8.]] {
                            total = add(total, assess(n, &x, g, theta, speed, 1e-6, adjusted).1);
                        }
                    }
                    total
                })
                .reduce(|| [0; 6], add);
            let label = if first == 0xb85000 {
                "exchange"
            } else if adjusted {
                "weighted"
            } else {
                "paired"
            };
            eprintln!("{label} n={n} speed={speed} {totals:?}");
        }
    }
}

#[test]
fn hidden_side_seal() {
    let g = [13. / 16., 16.];
    let theta = 23. / 16.;
    let close = |z| full::reference(1, &[0., z], g, theta).closed[1] <= 2;
    let (mut lo, mut hi) = (15. / 16., 1.);
    assert!(!close(lo) && close(hi));
    for _ in 0..32 {
        let z = (lo + hi) / 2.;
        if close(z) {
            hi = z
        } else {
            lo = z
        }
    }
    let [left, right] = [lo - 1e-9, hi + 1e-9].map(|z| {
        let x = [0., z];
        let mut trace = vec![];
        let a = predict(1, g, theta, 1., 1e-5, |[arm, ..], d| {
            let b = (x[arm] * (1u64 << d) as f64) as u64 & 1 != 0;
            trace.push((arm, d, b));
            b
        });
        let y = a.output.unwrap();
        let r = full::reference(1, &x, g, theta);
        assert_eq!(r.gates, y.gates);
        assert!(y.width() <= 1e-5);
        assert_eq!(y.gates[1], 13);
        for t in 0..=TICKS {
            assert!(y.mass[t].contains(r.mass[t]));
        }
        eprintln!(
            "exchange hidden z={z:.15} reads={} gates={:?} closed={:?} h2={:.10e} B12={:.12}",
            trace.len(),
            r.gates,
            r.closed,
            r.opening[1][2],
            r.mass[12]
        );
        (trace, r.closed[1])
    });
    assert_eq!(left.0, right.0);
    assert!(left.1 > 2 && right.1 == 2);
}

#[test]
fn boundary_and_impossible_precision() {
    let g = [15. / 32., 7. / 8.];
    let x = 565. / 2507.;
    let w = 2f64.powi(-10);
    let p = predict(1, g, 0.25, 1., w, |[arm, ..], d| {
        arm == 0 && ((x * (1u64 << d) as f64) as u64 & 1 != 0)
    });
    assert!(matches!(
        p.output,
        Err(causal_matter::network::Refusal::Gate {
            index: 0,
            tick: 1,
            ..
        })
    ));
    assert_eq!(p.cost.bits(), 104);
    for (sign, expected) in [(-1., [2, 6]), (1., [1, 10])] {
        let a = inspect(1, &[x + sign * 2f64.powi(-32), 0.], g, 0.25, 1., w).0;
        assert_eq!(a.gates, expected);
    }
    inspect(1, &[0., 1.], g, 0., 1., w);
}

#[test]
fn both_stores_may_separate_on_different_ticks() {
    let x = [1. / 8., 215. / 512.];
    let g = [0.5, 7. / 8.];
    let theta = 297. / 256.;
    let w = 2f64.powi(-10);
    let (y, stats) = inspect(1, &x, g, theta, 1., w);
    assert_eq!(stats[1], 16);
    assert_eq!(y.gates, [2, 5]);
    assert!(stats[5] > 0);
    let mut d = [0; 2];
    let a = predict(1, g, theta, 1., w, |[arm, ..], k| {
        d[arm] += 1;
        ((x[arm] * (1u64 << k) as f64) as u64 & 1) != 0
    });
    assert!(a.output.is_ok());
    assert_eq!(d, [8; 2]);
    let [left, right] = [107., 108.].map(|b| full::reference(1, &[x[0], b / 256.], g, theta));
    assert_eq!((left.closed[1], right.closed[1]), (2, 1));
    for r in [left, right] {
        for t in 0..=TICKS {
            assert!(y.mass[t].contains(r.mass[t]));
        }
    }
}

// Compare the full forward path from one bank/satellite pair to B against
// the symmetry-reduced backward product. Every plane and arm is explicit.
#[test]
fn direct_transport_products() {
    for n in 1usize..=3 {
        let m = 2 * n.pow(3);
        let solve = |mut source: Vec<f64>, h: f64| {
            let nstates = 2 * m + 3;
            let mut a = vec![vec![0.; nstates]; nstates];
            for (i, row) in a.iter_mut().enumerate() {
                row[i] = if i < 2 * m { 4. - 2. * h } else { 2. };
            }
            let mut connect = |i: usize, j: usize, v: f64| {
                a[i][i] += v;
                a[j][j] += v;
                a[i][j] -= v;
                a[j][i] -= v;
            };
            for i in 0..m {
                connect(i, m + i, h);
                for s in [1, n, n * n] {
                    if (i / s) % n + 1 < n {
                        connect(i, i + s, 0.125);
                    }
                }
            }
            connect(0, m / 2, 0.125);
            for g in 0..2 {
                connect(g * (m / 2), 2 * m + g, 1.);
                connect(2 * m + g, 2 * m + 2, 1.);
            }
            for k in 0..nstates {
                for i in k + 1..nstates {
                    let c = a[i][k] / a[k][k];
                    source[i] -= c * source[k];
                    let (before, remaining) = a.split_at_mut(i);
                    for (d, &v) in remaining[0][k..].iter_mut().zip(&before[k][k..]) {
                        *d -= c * v;
                    }
                }
            }
            for k in (0..nstates).rev() {
                for j in k + 1..nstates {
                    source[k] -= a[k][j] * source[j];
                }
                source[k] /= a[k][k];
            }
            source
        };
        for speed in [0., 1. / 64., 0.25, 1.] {
            let q = causal_matter::network::exchange::profile::ratios(n, speed);
            for (i, y) in q.into_iter().enumerate() {
                let mut rhs = vec![0.; 2 * m + 3];
                rhs[i] = 1.;
                rhs[i + m] = 1.;
                let k1 = solve(rhs, 1.);
                let z = k1[2 * m + 2];
                let ratio = solve(k1, 1. - speed / 8.)[2 * m + 2] / z;
                assert!(y.contains(ratio), "n={n} r={i} {y:?} vs {ratio}");
            }
        }
    }
}
