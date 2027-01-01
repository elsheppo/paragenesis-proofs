use causal_matter::branching::{
    limits, live_price, observe, Bath, Decision, Kernel, Model, Probe, GAMMA,
};
use causal_matter::certificate::Range;
use std::collections::HashMap;

fn point(v: f64) -> Range {
    Range { lo: v, hi: v }
}
fn uniform(m: usize, k: usize, x: f64) -> Model {
    Model {
        m,
        k,
        x: vec![x; k * m],
        y: vec![0.5; k * m],
        z: vec![0.5; m],
    }
}
fn close(x: f64, y: f64) {
    assert!(
        (x - y).abs() < 3e-11 * (1. + x.abs().max(y.abs())),
        "{x} vs {y}"
    );
}
// Rebuild equations edge by edge and solve by dense Gaussian elimination.
// No use of analytic path elimination or chain thresholds.
fn dense(b: &Bath, label: bool) -> Vec<f64> {
    let n = b.k * b.m;
    let mut a = vec![vec![0.; n + 3]; n + 2];
    for (i, row) in a.iter_mut().enumerate() {
        let v = if i < n {
            1.
        } else {
            b.storage[i - n] * n as f64
        };
        row[i] = if label { v } else { 2. * v };
        row[n + 2] = if label {
            f64::from(i == n)
        } else {
            b.fluid[i] * v
        };
    }
    let t = if label {
        6. * (1. + b.storage[0] + b.storage[1]) * (n * (3 * b.k + 1)) as f64
    } else {
        1.
    };
    for r in 0..b.m {
        let mut prev = n;
        for j in (r * b.k..(r + 1) * b.k).chain([n + 1]) {
            if (prev == n || b.live[prev]) && (j == n + 1 || b.live[j]) {
                a[j][j] += t;
                a[prev][prev] += t;
                a[j][prev] -= t;
                a[prev][j] -= t;
            }
            prev = j;
        }
    }
    for i in 0..n + 2 {
        let diag = a[i][i];
        for v in &mut a[i] {
            *v /= diag;
        }
        let p = a[i].clone();
        for (j, row) in a.iter_mut().enumerate() {
            if i != j {
                let scale = row[i];
                for (v, u) in row.iter_mut().zip(&p) {
                    *v -= scale * u;
                }
            }
        }
    }
    a.into_iter().map(|row| row[n + 2]).collect()
}

#[test]
fn all_fragmentations_against_dense_storage_and_label() {
    for (m, k) in [(1, 1), (2, 1), (2, 4), (3, 3), (1, 9)] {
        let n = m * k;
        let mut w = uniform(m, k, 0.);
        for (j, v) in w.y.iter_mut().enumerate() {
            *v = ((j * 41) % 47) as f64 / 47.;
        }
        for mask in 0..1 << n {
            let mut b = w.start(true);
            for i in 0..n {
                if mask & (1 << i) != 0 {
                    b.live[i] = false;
                    b.fluid[i] = 0.;
                }
            }
            let before = b.mass();
            let old = dense(&b, false);
            b.tick(&w.x, false);
            close(before, b.mass());
            for (&x, y) in b.fluid.iter().zip(old) {
                close(x, y);
            }
            let label = b.pulse();
            close(label.iter().sum(), 1.);
            for (i, (&u, v)) in label.iter().zip(dense(&b, true)).enumerate() {
                close(u, if i < n { v } else { v * n as f64 });
            }
            assert_eq!(label[n + 1] > 0.25, b.paths() > 0);
            if b.paths() == 0 {
                assert_eq!(label[n + 1], 0.);
            }
        }
    }
}

// Tensor Gauss rule is exact for the separate degrees through five.
#[test]
fn subset_integral_and_derivative_against_tensor_quadrature() {
    for k in 1..=5 {
        let matrix = Kernel::new(k);
        for u in [-0.03125, 0., 0.03125] {
            for sign in [-1, 0, 1] {
                let mut sum = 0.;
                let mut neg = 0.;
                for mut code in 0..3usize.pow(k as u32) {
                    let mut mass = 1.;
                    let mut y = vec![];
                    for _ in 0..k {
                        let j = code % 3;
                        code /= 3;
                        mass *= [5., 8., 5.][j] / 18.;
                        y.push(0.5 + 0.5 * 0.6f64.sqrt() * (j as f64 - 1.));
                    }
                    let mut inv = 0.;
                    for i in 0..k {
                        let t = matrix.bias[i].mid() - u
                            + matrix.error[i].mid() * sign as f64
                            + matrix.a[i]
                                .iter()
                                .zip(&y)
                                .map(|(c, v)| c.mid() * (1. - v))
                                .sum::<f64>();
                        mass *= t;
                        inv += 1. / t;
                    }
                    sum += mass;
                    neg += mass * inv;
                }
                let raw = matrix.pressure(u, sign);
                close(raw.p.mid(), sum);
                close(raw.slope.mid(), neg / (k as f64 * sum));
                assert!(raw.p.width() < 1e-10 * sum);
            }
        }
    }
}
#[test]
fn boundary_decay_and_tie() {
    for k in 1..100 {
        let a = Kernel::new(k);
        assert!(a.error.iter().map(|e| e.hi).sum::<f64>() <= 0.078126 / k as f64);
        for i in 0..k {
            assert!(a.a[i][i].lo > 1. / 32.);
            close(
                a.bias[i].mid()
                    + a.bias[k - 1 - i].mid()
                    + a.a[i].iter().map(|v| v.mid()).sum::<f64>(),
                0.75,
            );
        }
    }
    let mut w = uniform(1, 1, 0.375);
    let mut bath = w.start(false);
    bath.tick(&w.x, true);
    bath.tick(&w.x, true);
    close(bath.deposit[0], 0.75);
    // Use exact dyadic comparisons in the observer. Reference f64 does
    // not decide mathematical equality at a growth threshold.
    for minus in [true, false] {
        w.x[0] = 0.375 + if minus { -1e-7 } else { 1e-7 };
        let mut b = w.start(false);
        b.tick(&w.x, true);
        b.tick(&w.x, true);
        assert_eq!(b.paths() == 1, minus);
    }
    assert_eq!(
        observe(&Kernel::new(1), 1, false, 64, {
            let mut i = 0;
            let mut j = 0;
            move |p| match p {
                Probe::X(_) => {
                    i += 1;
                    matches!(i, 2 | 3)
                }
                Probe::Y(_) => {
                    j += 1;
                    j == 1
                }
                Probe::Z(_) => unreachable!(),
            }
        })
        .answer,
        Decision::Refuse
    );
}

#[test]
fn no_hidden_inspection_and_mixed_queries() {
    let k = 3;
    let m = 3;
    let matrix = Kernel::new(k);
    let mut tally = [0; 3];
    for pattern in 0..64usize {
        for shared in [false, true] {
            for q in [0, 1, 3, 8, 40, 90, 120, 180, 300] {
                let mut prefix: HashMap<Probe, Range> = HashMap::new();
                let mut count = 0;
                let r = observe(&matrix, m, shared, q, |p| {
                    count += 1;
                    let v = prefix.entry(p).or_insert(Range { lo: 0., hi: 1. });
                    let b = match p {
                        Probe::X(j) => pattern & (1 << (j / k)) != 0 && j % k == 1,
                        Probe::Y(j) => pattern & (1 << (3 + j / k)) != 0,
                        Probe::Z(j) => {
                            assert!(shared);
                            j % 2 == 0
                        }
                    };
                    let mid = (v.lo + v.hi) / 2.;
                    if b {
                        v.lo = mid;
                    } else {
                        v.hi = mid;
                    }
                    b
                });
                assert_eq!(count, r.local_bits + r.supply_bits);
                assert!(count <= q);
                tally[r.answer as usize] += 1;
                if r.answer == Decision::Refuse {
                    continue;
                }
                for code in 0..8 {
                    let fill = |p, mask| {
                        let v = prefix.get(&p).copied().unwrap_or(Range { lo: 0., hi: 1. });
                        if code & mask == 0 {
                            v.lo
                        } else {
                            v.hi
                        }
                    };
                    let mut w = uniform(m, k, 0.);
                    for i in 0..m * k {
                        w.x[i] = fill(Probe::X(i), 1);
                        w.y[i] = fill(Probe::Y(i), 2);
                    }
                    for i in 0..m {
                        w.z[i] = fill(Probe::Z(i), 4);
                    }
                    let mut b = w.start(shared);
                    for _ in 0..2 {
                        b.tick(&w.x, true);
                    }
                    assert_eq!(b.paths() > 0, r.answer == Decision::Open);
                }
            }
        }
    }
    assert!(tally.into_iter().all(|n| n > 0));
}

#[test]
fn conditional_survival_test_under_adversarial_end_loading() {
    for k in [1, 2, 4, 7, 17] {
        let a = Kernel::new(k);
        for i in 0..k {
            for y in [0., 1.] {
                let mut w = uniform(5, k, 0.);
                for v in &mut w.y {
                    *v = y;
                }
                for v in &mut w.z {
                    *v = 1. - y;
                }
                let g = GAMMA * (0.5 - y);
                let score = a.score(&vec![point(0.); k], &vec![point(y); k]);
                assert!(score.lo > g);
                for bad in [false, true] {
                    for intercept in [0., 0.625, 1.] {
                        w.x[k..].fill(intercept);
                        w.x[i] = a.bias[i].mid() - g
                            + a.a[i].iter().map(|v| v.mid() * (1. - y)).sum::<f64>()
                            + if bad {
                                a.error[i].hi + 1e-6
                            } else {
                                -a.error[i].hi - 1e-6
                            };
                        let mut b = w.start(true);
                        let before = b.mass();
                        for _ in 0..2 {
                            b.tick(&w.x, true);
                        }
                        close(b.mass(), before);
                        assert_eq!(b.live[..k].iter().all(|v| *v), !bad);
                        w.x[i] = 0.;
                    }
                }
            }
        }
    }
}
#[test]
fn moving_hazard_quadrature_and_likelihoods() {
    for c in -5..=5 {
        for a in [2.655, 2.661] {
            for lambda in [0.1, 1., 4.] {
                let (oracle, live) = limits(c, a, lambda);
                let n = 1 << 16;
                let hazard = (0..n)
                    .map(|i| {
                        let s = (i as f64 + 0.5) / n as f64;
                        (-a * GAMMA * live_price(c as f64 - 2. * s)).exp()
                    })
                    .sum::<f64>()
                    / n as f64;
                let absent = (-lambda * hazard).exp();
                close(
                    live,
                    absent - (-lambda * (a * GAMMA * live_price(c as f64 - 2.)).exp()).exp(),
                );
                assert!(oracle > 0. && live > oracle && live <= 1.);
            }
        }
    }
}

#[test]
fn quadratic_enclosure_contains_exponential_integral() {
    for k in 1..=10 {
        let kit = Kernel::new(k);
        for sign in [-1, 0, 1] {
            for shift in [-0.075, 0., 0.075] {
                let interval = kit.tilt(shift, sign);
                let exact = kit.pressure(shift, sign);
                for (x, y) in [
                    (interval.p, exact.p),
                    (interval.slope, exact.slope),
                    (interval.entrance, exact.entrance),
                ] {
                    assert!(
                        x.contains(y.mid()),
                        "k {k} shift {shift} sign {sign} {x:?} vs {y:?}"
                    );
                    assert!(x.width() < 0.002 * x.mid());
                }
            }
        }
    }
}

#[test]
fn unequal_storage_and_marks_against_dense() {
    for storage in [[1., 2.], [2., 1.], [1.375, 1.625]] {
        for mask in 0..256 {
            let mut w = uniform(2, 4, 0.);
            for (i, x) in w.x.iter_mut().enumerate() {
                *x = if mask & (1 << i) == 0 { 0. } else { 1. };
                w.y[i] = ((mask + i * 13) % 11) as f64 / 10.;
            }
            let mut b = w.reservoirs(false, 0.5, storage);
            let mass = b.mass();
            let thresholds = [-1. / 1024., 1. / 1024.];
            b.grow_marked(&w.x, &thresholds);
            let c = dense(&b, false);
            b.grow_marked(&w.x, &thresholds);
            for (&v, y) in b.fluid.iter().zip(c) {
                close(v, y);
            }
            close(mass, b.mass());
            let pulse = b.pulse();
            for (i, (v, y)) in pulse.iter().zip(dense(&b, true)).enumerate() {
                close(*v, if i < 8 { y } else { y * storage[i - 8] * 8. });
            }
            assert_eq!(pulse[9] > 0.125, b.paths() > 0);
        }
    }
}
#[test]
fn pressure_is_affine_in_the_mark() {
    for k in 1..=9 {
        for y in [0.495, 0.5, 0.505] {
            let base = Kernel::with_loading(k, y);
            let p = base.pressure(0., 0);
            for u in [-1. / 512., 1. / 1024., 1. / 512.] {
                let mut other = Kernel::with_loading(k, y);
                other.bias[0].lo = (other.bias[0].lo + u).next_down();
                other.bias[0].hi = (other.bias[0].hi + u).next_up();
                let marked = other.pressure(0., 0);
                close(marked.p.mid() / p.p.mid(), 1. + u / p.entrance.mid());
            }
        }
    }
}

#[test]
fn ordered_observer_matches_marked_bath() {
    use causal_matter::branching::{ranked, W};
    let k = 5;
    let m = 149;
    let n = m * k;
    let marks = (0..m)
        .map(|i| W * ((2 * ((i * 71) % m) + 1) as f64 / m as f64 - 1.))
        .collect::<Vec<_>>();
    let mut seed = 42u64;
    let mut uniform01 = || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (seed >> 11) as f64 * 2f64.powi(-53)
    };
    let matrix = Kernel::with_loading(k, 0.5);
    let mut decided = [0usize; 3];
    for t in 0..512 {
        let mut w = uniform(m, k, 0.);
        for x in w.x.iter_mut().chain(&mut w.y) {
            *x = uniform01();
        }
        let mut b = w.reservoirs(false, 0.5, if t % 2 == 0 { [1., 2.] } else { [2., 1.] });
        for _ in 0..2 {
            b.grow_marked(&w.x, &marks);
        }
        for q in [m, 3 * m, 12 * m] {
            let mut d = vec![0; 2 * n];
            let mut last = f64::INFINITY;
            let r = ranked(&matrix, &marks, q, |p| {
                let (j, v) = match p {
                    Probe::X(i) => (i, w.x[i]),
                    Probe::Y(i) => (i + n, w.y[i]),
                    Probe::Z(_) => panic!("unexpected supply query"),
                };
                let u = marks[j % n / k];
                assert!(u <= last);
                last = u;
                d[j] += 1;
                (v * 2f64.powi(d[j])) as u64 & 1 != 0
            });
            assert!(r.local_bits <= q && r.supply_bits == 0);
            assert_eq!(d.iter().sum::<i32>() as usize, r.local_bits);
            if r.answer != Decision::Refuse {
                assert_eq!(r.answer == Decision::Open, b.paths() > 0);
            }
            decided[r.answer as usize] += 1;
        }
    }
    assert!(decided.into_iter().all(|v| v > 0));
}
