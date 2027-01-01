//! External checks. The reference retains the hidden nodes, solves the
//! whole linear system and never uses the reduced response.
use causal_matter::certificate::Range;
use causal_matter::transfer::{
    distortion3, realize, realize_row, support, Collar, Error, Fraction, State, Step,
};

fn pt(x: f64) -> Range {
    Range { lo: x, hi: x }
}
fn val(x: Fraction) -> f64 {
    x.num as f64 / x.den as f64
}
fn near(x: f64, y: f64) {
    assert!(
        (x - y).abs() <= 1e-12 * (1. + x.abs() + y.abs()),
        "{x} vs {y}"
    );
}

struct Stream(u64);
impl Stream {
    fn draw(&mut self, n: u64) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 32) % n) as usize
    }
}

#[test]
fn product_collars_include_the_closed_form() {
    let mut rng = Stream(172918);
    for _ in 0..1024 {
        let area = (1 + rng.draw(128)) as f64 / 32.;
        let length = (1 + rng.draw(128)) as f64 / 16.;
        let k = (1 + rng.draw(64)) as f64 / 32.;
        let rho = rng.draw(256) as f64 / 32.;
        let c = Collar::prism(area, length, k, rho).unwrap();
        let x = length * (rho / k).sqrt();
        let d = if x == 0. {
            k * area / length
        } else {
            k * area * x / length / x.tanh()
        };
        assert!(c.d.contains(d));
        assert!(c.s.contains(1. / x.cosh()));
        assert!(c.d.width() < 1e-11 * d);
    }
    let stiff = Collar::prism(1., 1024., 1., 1.).unwrap();
    assert!(stiff.d.contains(1.) && stiff.s.lo == 0. && stiff.s.hi > 0.);
    assert!(distortion3(1., 1.).unwrap() == 0.);
    assert!(distortion3(0.9, 1.1).unwrap() >= 1.1 * 1.1 / 0.9 - 1.);
}

#[test]
fn splitting_beats_one_lumped_junction() {
    let ports = [Collar::new(1., 1.).unwrap(); 3];
    let result = support(&ports, 0, &[0., 1., 0.36]).unwrap();
    assert!(result.relief.contains(38. / 75.));
    assert!(result.relief.lo > 0.5); // max of all lumped pairs and triples
    near(result.split[1], 7. / 8.);
    near(result.split[2], 1. / 8.);
    let p = [Collar::new(1., 0.5).unwrap(), ports[1]];
    let h = support(&p, 0, &[1., 1.]).unwrap();
    // Open tip N_00=3/4. The short lowers row sum to 5/8.
    assert!(h.relief.contains(3. / 8.));
    assert!(1. - h.relief.lo < 0.75);
}

#[test]
fn independent_primal_grid_and_dual() {
    let mut rng = Stream(0x2d419321);
    for _ in 0..512 {
        let p: Vec<_> = (0..4)
            .map(|_| {
                Collar::new(
                    (rng.draw(16) + 1) as f64 / 8.,
                    (rng.draw(8) + 1) as f64 / 8.,
                )
                .unwrap()
            })
            .collect();
        let u: Vec<_> = (0..4).map(|_| rng.draw(128) as f64 / 64.).collect();
        let y: Vec<_> = p.iter().zip(&u).map(|(c, u)| c.s.lo * u).collect();
        let d = p[0].d.lo;
        let ans = support(&p, 0, &u).unwrap();
        let witness = |r: &[f64]| {
            let mut flux = (d - r.iter().sum::<f64>()) * y[0];
            for j in 1..4 {
                let k = p[j].d.lo;
                flux += r[j] * (r[j] * y[0] + k * y[j]) / (r[j] + k);
            }
            p[0].s.lo * flux
        };
        assert!(ans.split.iter().sum::<f64>() <= d);
        let lower = witness(&ans.split);
        near(lower, ans.relief.lo);
        near(lower, ans.relief.hi);
        for a in 0..=16 {
            for b in 0..=16 - a {
                for c in 0..=16 - a - b {
                    let v = witness(&[
                        0.,
                        a as f64 * d / 16.,
                        b as f64 * d / 16.,
                        c as f64 * d / 16.,
                    ]);
                    assert!(v <= ans.relief.hi + 1e-14);
                }
            }
        }
    }
}

// Independent Sylvester check on every principal minor using integer
// cofactor expansion. No Schur complements or eigenvalue tolerances.
fn det(a: &[Vec<i64>], rows: u32, cols: u32) -> i64 {
    if rows == 0 {
        return 1;
    }
    let i = rows.trailing_zeros();
    let mut sum = 0;
    let mut sign = 1;
    let mut unvisited = cols;
    while unvisited != 0 {
        let j = unvisited.trailing_zeros();
        sum += sign * a[i as usize][j as usize] * det(a, rows ^ (1 << i), cols ^ (1 << j));
        unvisited &= unvisited - 1;
        sign = -sign;
    }
    sum
}

#[test]
fn every_small_four_cycle_and_one_odd_cycle() {
    let mut feasible = 0;
    let mut impossible = 0;
    for n in [4, 5] {
        for mut code in 0..(if n == 4 { 12u64.pow(4) } else { 5u64.pow(5) }) {
            let mut d = vec![0; n];
            let mut h = vec![vec![0i64; n]; n];
            for (i, v) in d.iter_mut().enumerate() {
                let radix = if n == 4 { 4 } else { 5 };
                *v = 1 + code % radix;
                code /= radix;
                h[i][i] = *v as i64;
            }
            let mut edges = Vec::new();
            for i in 0..n {
                let j = (i + 1) % n;
                let x = if n == 4 { code % 3 } else { 1 };
                code /= 3;
                edges.push((i, j, x));
                h[i][i] -= x as i64;
                h[j][j] -= x as i64;
                h[i][j] = -(x as i64);
                h[j][i] = -(x as i64);
            }
            let expected = (1..1 << n).all(|set| det(&h, set, set) >= 0);
            match realize(&d, &edges) {
                Ok(plan) => {
                    assert!(expected);
                    feasible += 1;
                    let mut used: Vec<_> = plan.spare.iter().copied().map(val).collect();
                    for p in plan.pairs {
                        let x = edges[p.i].2 as u128;
                        assert_eq!(
                            p.a.num * p.b.num,
                            x * (p.a.num * p.b.den + p.b.num * p.a.den)
                        );
                        used[p.i] += val(p.a);
                        used[p.j] += val(p.b);
                    }
                    for i in 0..n {
                        near(used[i], d[i] as f64);
                    }
                }
                Err(Error::Impossible) => {
                    assert!(!expected);
                    impossible += 1;
                }
                other => panic!("{other:?}"),
            }
        }
    }
    assert_eq!(feasible + impossible, 23861);
    assert!(feasible > 100 && impossible > 100);
}

#[test]
fn odd_cycle_defeats_laplacian_and_individual_rows() {
    let cycle: Vec<_> = (0..5).map(|i| (i, (i + 1) % 5, 27)).collect();
    let d = [100; 5];
    // Ordinary Laplacian passes. Q has eigenvalue 4*27>100.
    assert!(27. * (5. + 5f64.sqrt()) / 2. < 100.);
    for i in 0..5 {
        let mut row = [0; 5];
        row[i] = 46;
        row[(i + 1) % 5] = 27;
        row[(i + 4) % 5] = 27;
        realize_row(&d, i, &row).unwrap();
    }
    assert!(matches!(realize(&d, &cycle), Err(Error::Impossible)));
    // Three ideal shafts joined at one tip realize all three x=1.
    // The restricted solver must not assert impossibility.
    assert!(matches!(
        realize(&[3; 3], &[(0, 1, 1), (1, 2, 1), (0, 2, 1)]),
        Err(Error::Triangle)
    ));
}

#[test]
fn prescribed_diagonal_splits_between_ground_and_free() {
    let plan = realize_row(&[12, 6, 9], 0, &[4, 2, 3]).unwrap();
    near(val(plan.free), 1.5);
    near(val(plan.grounded), 3.);
    near(val(plan.pairs[0].a), 3.);
    near(val(plan.pairs[1].a), 4.5);
    for row in [[2, 2, 3], [8, 2, 3], [0, 6, 0]] {
        assert!(matches!(
            realize_row(&[12, 6, 9], 0, &row),
            Err(Error::Impossible)
        ));
    }
    // Both target mouths individually claim the same sole donor.
    let ports = [Collar::new(2., 1.).unwrap(); 3];
    for i in 0..2 {
        assert!(support(&ports, i, &[0., 0., 1.])
            .unwrap()
            .relief
            .contains(1.));
    }
    assert!(matches!(
        realize(&[2; 3], &[(0, 2, 1), (1, 2, 1)]),
        Err(Error::Impossible)
    ));
}

#[test]
fn arithmetic_refusals_are_distinct_from_physical_infeasibility() {
    assert!(matches!(Collar::prism(1., 0., 1., 0.), Err(Error::Invalid)));
    assert!(matches!(Collar::new(f64::NAN, 1.), Err(Error::Invalid)));
    assert!(matches!(distortion3(1.2, 1.5), Err(Error::Invalid)));
    assert!(matches!(
        realize(&[3, 3], &[(0, 1, 1), (1, 0, 2)]),
        Err(Error::Invalid)
    ));
    assert!(matches!(
        realize(
            &[u64::MAX; 5],
            &[(0, 1, 3), (1, 2, 5), (2, 3, 7), (3, 4, 11)]
        ),
        Err(Error::Arithmetic)
    ));
    let port = Collar::new(1., 1.).unwrap();
    assert!(matches!(support(&[port], 0, &[-1.]), Err(Error::Invalid)));
    let x = support(&[port, port], 0, &[0., f64::from_bits(1)]).unwrap();
    assert!(x.relief.hi > 0.);
}

// Gaussian elimination on the original frozen network. Test systems are SPD.
fn dense(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    for i in 0..b.len() {
        let diag = a[i][i];
        assert!(diag > 0.);
        b[i] /= diag;
        for x in &mut a[i] {
            *x /= diag;
        }
        for j in 0..b.len() {
            if i != j {
                let scale = a[j][i];
                b[j] -= scale * b[i];
                let source = a[i].clone();
                for (x, s) in a[j].iter_mut().zip(source) {
                    *x -= scale * s;
                }
            }
        }
    }
    b
}

fn link(a: &mut [Vec<f64>], i: usize, j: usize, g: f64) {
    a[i][i] += g;
    a[j][j] += g;
    a[i][j] -= g;
    a[j][i] -= g;
}

#[test]
fn reconnecting_hidden_networks_and_rough_geometry() {
    // Compare the no-guest solver with three explicitly resolved hidden nodes.
    // No caller-provided tip traces. One third of cases also retain their inventory.
    const M: usize = 4;
    const N: usize = 7;
    let mut rng = Stream(0xbb9e9a73);
    let mut max_residual: f64 = 0.;
    for seed in 0..384 {
        let storage = if seed % 3 == 0 { 1. } else { 0. };
        let rough = seed % 2 == 0;
        let mut mobile: Vec<_> = (0..N).map(|_| rng.draw(128) as f64 / 128.).collect();
        let mut deposit = [0.; M];
        let mut state = State {
            mobile: mobile[..M].iter().copied().map(pt).collect(),
            deposit: vec![pt(0.); M],
        };
        for tick in 0..8 {
            let mut a = vec![vec![0.; N]; N];
            let mut rhs = mobile.clone();
            let mut ports = Vec::new();
            let mut uptake = Vec::new();
            let mut load = Vec::new();
            let mut links = Vec::new();
            let mut wall = [0.; N];
            let mut collar_loss = Vec::new();
            for j in M..N {
                wall[j] = (1 + rng.draw(8)) as f64 / 16.;
                a[j][j] = storage + wall[j];
                rhs[j] *= storage;
            }
            for i in 0..M {
                let r = (1 + rng.draw(16)) as f64 / 64.;
                uptake.push(pt(r));
                a[i][i] = 1. + r;
                let nominal = if tick >= 5 || tick > i + 1 {
                    0.
                } else {
                    (1 + rng.draw(8)) as f64 / 64.
                };
                let s = (1 + rng.draw(8)) as f64 / 8.;
                ports.push(Collar::new(nominal, s).unwrap());
                // A transverse stretch changes d, leaving s fixed.
                let stretch = if rough {
                    [0.984375, 1.015625][rng.draw(2)]
                } else {
                    1.
                };
                let d = nominal * stretch;
                // With unit inventory ceiling the hidden-only RHS response
                // lies in [0,1]. Add its outward bound to the host load.
                load.push(Range {
                    lo: 0.,
                    hi: storage * nominal * s * 1.015625,
                });
                for _ in 0..4 {
                    let j = M + rng.draw((N - M) as u64);
                    let weight = d / 4.;
                    a[i][i] += weight;
                    a[j][j] += weight;
                    a[i][j] -= s * weight;
                    a[j][i] -= s * weight;
                    collar_loss.push((i, j, weight * (1. - s)));
                }
                if i > 0 && tick < 4 {
                    let g = rng.draw(4) as f64 / 32.;
                    links.push((i - 1, i, g));
                    link(&mut a, i - 1, i, g);
                }
            }
            for _ in 0..4 {
                let i = M + rng.draw((N - M) as u64);
                let j = M + rng.draw((N - M) as u64);
                if i != j {
                    link(&mut a, i, j, rng.draw(16) as f64 / 32.);
                }
            }
            let next = dense(a, rhs.clone());
            let homogeneous_loss: f64 = collar_loss
                .iter()
                .map(|&(i, j, g)| g * (next[i] + next[j]))
                .sum::<f64>()
                + (M..N).map(|j| wall[j] * next[j]).sum::<f64>();
            let mut budget = homogeneous_loss;
            for i in 0..M {
                budget += (1. + uptake[i].lo) * next[i];
                deposit[i] += uptake[i].lo * next[i];
            }
            budget += storage * next[M..].iter().sum::<f64>();
            max_residual = max_residual.max((budget - rhs.iter().sum::<f64>()).abs());
            let result = state
                .advance(
                    &Step {
                        ports: &ports,
                        links: &links,
                        uptake: &uptake,
                        load: &load,
                        thresholds: &[None; M],
                        distortion: if rough {
                            distortion3(0.984375, 1.015625).unwrap()
                        } else {
                            0.
                        },
                    },
                    16,
                )
                .unwrap();
            if storage == 0. {
                assert!(
                    result.homogeneous_loss.lo - 1e-13 <= homogeneous_loss
                        && homogeneous_loss <= result.homogeneous_loss.hi + 1e-13
                );
            }
            state = result.state;
            for i in 0..M {
                assert!(
                    state.mobile[i].contains(next[i]),
                    "seed {seed} tick {tick} site {i}"
                );
                assert!(state.deposit[i].contains(deposit[i]));
            }
            mobile = next;
        }
    }
    assert!(max_residual < 1e-13);
}

#[test]
fn hidden_history_survives_sealing_without_leaking_future_supply() {
    let start = || State {
        mobile: vec![pt(1.), pt(0.)],
        deposit: vec![pt(0.); 2],
    };
    let mut state = start();
    let mouths = [Collar::new(1. / 16., 1.).unwrap(); 2];
    let absent = [Collar::new(0., 1.).unwrap(); 2];
    let step = |seal, t| Step {
        ports: if seal { &absent } else { &mouths },
        links: &[],
        load: &[Range { lo: 0., hi: 0. }; 2],
        uptake: &[Range { lo: 0.25, hi: 0.25 }; 2],
        thresholds: t,
        distortion: 0.,
    };
    let mut sealed = false;
    let mut pair = vec![1., 0.];
    let mut disconnected = vec![1., 0.];
    let mut control = pair.clone();
    let mut uptake = [0.; 2];
    let mut at_seal = 0.;
    for tick in 1..=12 {
        let result = state
            .advance(&step(sealed, &[Some(0.33), None]), 20)
            .unwrap();
        let mut a = vec![vec![1.25, 0.], vec![0., 1.25]];
        if !sealed {
            link(&mut a, 0, 1, 1. / 32.);
        }
        if sealed {
            control[0] += 1.;
        }
        pair = dense(a.clone(), pair);
        control = dense(a, control);
        disconnected = dense(vec![vec![1.25, 0.], vec![0., 1.25]], disconnected);
        for i in 0..2 {
            uptake[i] += pair[i] / 4.;
            assert!(result.state.mobile[i].contains(pair[i]));
            assert!(result.state.mobile[i].contains(disconnected[i]));
            assert!(result.state.deposit[i].contains(uptake[i]));
        }
        assert_eq!(result.at_threshold[0], tick >= 2);
        if tick == 2 {
            at_seal = uptake[1];
        }
        sealed = result.at_threshold[0];
        state = result.state;
    }
    assert!(uptake[1] > at_seal && at_seal > 0.);
    assert!(pair[1] > disconnected[1]);
    assert_eq!(pair[1], control[1]);
    assert!(control[0] > pair[0]);
    // The two realizations already preclude width 0.03. Compare against
    // the exact time-consistent maximum using the two eigenmodes.
    let exact: f64 = (1i32..=12)
        .map(|t| {
            (0.8f64.powi(t) - (16.0f64 / 21.).powi(t.min(2)) * 0.8f64.powi((t - 2).max(0))) / 8.
        })
        .sum();
    near(exact, uptake[1]);
    assert!(exact > 0.03);
    let width = state.deposit[1].width();
    assert!(exact <= width && width <= exact * 1.036);
    // All grounded and all free are realizable alternatives at this threshold.
    let ambiguous = start().advance(&step(false, &[Some(0.196), None]), 20);
    assert!(matches!(ambiguous, Err(Error::Unresolved { site: 0, .. })));
    let grounded = dense(vec![vec![1.3125]], vec![1.])[0] / 4.;
    let free = dense(vec![vec![1.25]], vec![1.])[0] / 4.;
    assert!(grounded < 0.196 && free > 0.196);
}

#[test]
fn deformation_term_prevents_false_event_certification() {
    let s = State {
        mobile: vec![pt(1.)],
        deposit: vec![pt(0.)],
    };
    let ports = [Collar::new(1., 1.).unwrap()];
    let mut step = Step {
        ports: &ports,
        links: &[],
        load: &[pt(0.)],
        uptake: &[pt(1.)],
        thresholds: &[Some(0.32)],
        distortion: 0.,
    };
    assert!(s.advance(&step, 12).unwrap().at_threshold[0]);
    // A 20% wider grounded collar absorbs enough to delay the guard.
    let deformed = dense(vec![vec![3.2]], vec![1.])[0];
    assert!(deformed < 0.32);
    step.distortion = distortion3(1., 1.2).unwrap();
    assert!(matches!(
        s.advance(&step, 12),
        Err(Error::Unresolved { .. })
    ));
    step.thresholds = &[None];
    assert!(s.advance(&step, 12).unwrap().state.mobile[0].contains(deformed));
}
