use causal_matter::{
    aperture::{bits, envelope, Slit, CRITICAL},
    certificate::Range,
};
fn route(upper: bool, i: usize, k: usize) -> bool {
    if i == 1 {
        k == 2 || (upper && k == 1)
    } else {
        k == 1
    }
}
#[test]
fn opposite_cuts_from_one_opening_even_when_other_bits_are_unlimited() {
    // Comparison networks. Extra conductance on the first tick only.
    for (extra, cut) in [(1. / 64. + 0.65 / 32., 6), (3. / 64., 7)] {
        let z = Slit {
            span: Range { lo: 0.25, hi: 0.25 },
            height: Range {
                lo: 4. * extra,
                hi: 4. * extra,
            },
            alpha: 1.25,
            beta: 0.25,
        };
        let p = envelope(&[Slit::main(CRITICAL), z]);
        assert_eq!(p.cut, [cut, cut]);
        eprintln!(
            "cut {cut} extra {extra} B6 {:?} G7 {:?}",
            p.mass[6], p.conductance[6]
        );
    }
    for n in [1, 2, 64, 731, 1 << 40] {
        for upper in [false, true] {
            let mut depths = std::collections::BTreeMap::new();
            let p = bits(n, CRITICAL, 1e-4, 13, |i, k| {
                let d = depths.entry(i).or_insert(0usize);
                *d += 1;
                assert_eq!(*d, k);
                route(upper, i, k)
            })
            .unwrap();
            assert_eq!(p.sites, depths.len());
            assert_eq!(p.bits, depths.values().sum::<usize>());
            assert_eq!(p.trace.cut, [if upper { 7 } else { 6 }; 2]);
            if n < 800 {
                let mut v = vec![Slit::main(CRITICAL)];
                v.extend((1..=n).map(|i| {
                    Slit::branch(
                        i,
                        if i > 1 {
                            0.125
                        } else if upper {
                            0.1875
                        } else {
                            0.0625
                        },
                    )
                }));
                let truth = envelope(&v);
                for (x, y) in p.trace.mass.iter().zip(&truth.mass) {
                    assert!(x.lo <= y.hi && y.lo <= x.hi);
                }
            }
        }
    }
}
#[test]
fn a_single_adversarial_digit_can_force_more_precision() {
    let solve = |height| envelope(&[Slit::main(CRITICAL), Slit::branch(1, height)]).cut;
    let (mut a, mut b) = (0., 0.25);
    for j in 1..=29 {
        let low = solve(a);
        let high = solve(b);
        assert_eq!(low, [6, 6]);
        assert_eq!(high, [7, 7]);
        let m = (a + b) / 2.;
        let x = solve(m);
        assert_eq!(x[0], x[1]);
        if x[0] == 6 {
            a = m;
        } else {
            b = m;
        }
        if j % 2 == 0 {
            let g = bits(1, CRITICAL, 1., j / 2, |_, k| {
                ((4. * a * (1u64 << k) as f64) as u64) & 1 == 1
            })
            .unwrap_err();
            assert_eq!(g.trace.cut, [6, 7]);
            assert_eq!(g.bits, j);
        }
    }
}
#[test]
fn two_names_of_a_dyadic_height() {
    let a = bits(32, CRITICAL, 1e-6, 16, |_, k| k == 1).unwrap();
    let b = bits(32, CRITICAL, 1e-6, 16, |_, k| k > 1).unwrap();
    assert_eq!(a.trace.cut, b.trace.cut);
    for (x, y) in a.trace.mass.iter().zip(&b.trace.mass) {
        assert!(x.hi >= y.lo && y.hi >= x.lo);
    }
}

#[test]
fn the_critical_singleton_has_no_rational_height() {
    // Arithmetic on the projective line over F19. The two polynomials
    // cover both possible first-step states of the private passage.
    let m = |a: i64| a.rem_euclid(19);
    let ratio = |a: i64, b: i64| m(a * (1..19).find(|&i| m(b * i) == 1).unwrap());
    let mut mobile = ratio(9, 8);
    let mut precursor = ratio(1, 4);
    let mut total = 0;
    let mut totals = vec![];
    for _ in 1..=6 {
        precursor = m(precursor * ratio(8, 9));
        mobile = m((mobile + ratio(precursor, 4)) * ratio(4, 5));
        total = m(total + ratio(mobile, 4));
        totals.push(total);
    }
    let x = ratio(31059, 65536);
    let tau = m(64 * x - 31 * totals[5]);
    let c: Vec<_> = totals[..5]
        .iter()
        .map(|&t| m(ratio(5, 4) + x - ratio(31 * t, 64)))
        .collect();
    assert_eq!(c, [11, 7, 2, 4, 16]);
    assert_eq!(tau, 6);
    for open in [false, true] {
        let mut values = vec![];
        for z in 0..20 {
            let (u, w) = if z == 19 { (1, 0) } else { (z, 1) };
            let (mut a, mut b, mut h) = (ratio(7 * w, 32), ratio(7 * w, 32), u);
            for (k, &ct) in c.iter().enumerate() {
                let (v, weight) = if k == 0 && open {
                    (m(u * h - ratio(w * (46 * totals[0] * h + 12 * a), 64)), w)
                } else {
                    (m(ct * h - ratio(a, 64)), 1)
                };
                (a, b, h) = (m(a * v + b * weight * h), m(b * weight * h), m(h * v));
            }
            values.push(m(a - tau * h));
        }
        eprintln!("open={open} projective residues={values:?}");
        assert!(!values.contains(&0));
    }
}
