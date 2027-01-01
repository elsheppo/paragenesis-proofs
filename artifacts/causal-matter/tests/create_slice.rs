use causal_matter::create::{tape::TestCoins, Block, Geometry, Sections, Spec, World};

fn demo(axes: usize, l: usize, pulses: usize) -> Spec {
    Spec {
        sites: 1 << l,
        pulses,
        geometry: Geometry::Spatial { axes },
        after: 3,
    }
}
#[test]
fn diagonal_planes_and_signed_slabs_match_the_labeled_world() {
    for (d, l) in [(2, 7), (3, 9)] {
        let spec = demo(d, l, 2);
        let plan = Sections::new(spec, 6);
        for k in 1..4 {
            let w = World::create(spec, plan.stress(k));
            let [x, y, z] = w.dimensions().hi;
            let mut labels = vec![];
            for i in 0..x {
                for j in 0..y {
                    for k in 0..z {
                        labels.push(w.point([i, j, k]));
                    }
                }
            }
            for normal in [
                [1, 0, 0],
                [0, -1, 0],
                [1, -2, 3],
                [-2, 5, 0],
                [i64::MIN, 0, i64::MAX],
                [0, 0, 1],
                [0; 3],
            ] {
                let at = |p: [u64; 3]| -> i128 {
                    (0..3).map(|i| p[i] as i128 * normal[i] as i128).sum()
                };
                for c in [-1, 0, 1, 4, 7] {
                    for (lo, hi) in [(c, c), (c - 3, c + 1), (i128::MIN, c), (c, i128::MAX)] {
                        let r = w.slab(normal, lo, hi);
                        assert!(!r.cost.capped);
                        let mut init = [0; 3];
                        let mut events = vec![[0; 36]; spec.steps()];
                        for p in &labels {
                            if !(lo..=hi).contains(&at(p.xyz)) {
                                continue;
                            }
                            init[p.initial] += 1;
                            for (i, (b, e)) in p.path.iter().enumerate() {
                                if b.anchor() == p.xyz {
                                    events[i][e.code()] += 1;
                                }
                            }
                        }
                        assert_eq!(r.initial, init);
                        for (i, expected) in events.iter().enumerate() {
                            assert_eq!(expected, &r.owned[i].counts);
                            r.balance(i + 1);
                        }
                        if normal[..d].iter().any(|&x| x != 0) && lo == hi {
                            let mut seen = std::collections::HashSet::new();
                            let stats = w.plane(normal, c, |q, wet, path| {
                                let p = labels.iter().find(|p| p.xyz == q).unwrap();
                                assert_eq!(wet, p.initial);
                                assert_eq!(p.path, path);
                                assert!(seen.insert(q));
                                assert_eq!(at(q), c);
                            });
                            assert_eq!(stats.paths as u64, init.iter().sum::<u64>());
                        }
                    }
                }
            }
        }
    }
}
#[test]
fn polynomial_sections_match_materialized_coefficients() {
    for (d, l, b) in [(2, 14, 2), (3, 16, 1), (3, 19, 2)] {
        let s = demo(d, l, 1);
        let p = Sections::new(s, b);
        assert!(p.coded_levels() > 0);
        let mut g = TestCoins(8591);
        let seed: Vec<_> = (0..p.bytes() / 8)
            .flat_map(|_| g.word().to_le_bytes())
            .collect();
        let a = World::create(s, p.read(&seed[..]).unwrap());
        let v = World::create(s, p.stress(8591));
        assert_eq!(a.history(), v.history());
        let anchor = a.dimensions().anchor();
        let q = Block {
            lo: [0; 3],
            hi: anchor.map(|x| x + 1),
        };
        let alpha = a.cut(q);
        let beta = a.slab([7, -2, 1], 19, 21);
        assert_eq!(v.slab([7, -2, 1], 19, 21), beta);
        assert_eq!(v.cut(q), alpha);
        assert_eq!(v.select(4, 0), a.select(4, 0));
        assert!(!beta.cost.capped && !alpha.cost.capped);
    }
}
#[test]
fn schedule_independent_reduction_at_opposite_parallelisms() {
    let s = demo(3, 19, 1);
    let p = Sections::new(s, 2);
    let run = |n| {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap()
            .install(|| {
                let w = World::create(s, p.stress(811));
                let at = w.history()[1].plugs as i128 % 64;
                let a = w.slab([1, 3, -2], at, i128::MAX);
                let b = w.slab([1, 3, -2], i128::MIN, at - 1);
                for t in 0..=s.steps() {
                    let (x, y) = (a.balance(t), b.balance(t));
                    assert_eq!(x.across + y.across, 0);
                    assert_eq!(x.trapped + y.trapped, w.history()[t].trapped);
                    assert_eq!(x.mobile + y.mobile, w.history()[t].mobile);
                }
                (a, b)
            })
    };
    assert_eq!(run(1), run(6));
}

#[test]
#[should_panic(expected = "nonconstant spatial normal")]
fn outside_dimension_is_not_a_detailed_slice() {
    let s = demo(2, 10, 2);
    let w = World::create(s, Sections::new(s, 1).stress(17));
    w.plane([0, 0, 1], 0, |_, _, _| {});
}
