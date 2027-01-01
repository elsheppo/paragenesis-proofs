use causal_matter::create::{tape::Tape, Block, Cut, Event, Geometry, Layer, Spec, World};

fn all(block: Block) -> Vec<[u64; 3]> {
    let mut v = vec![];
    for x in block.lo[0]..block.hi[0] {
        for y in block.lo[1]..block.hi[1] {
            for z in block.lo[2]..block.hi[2] {
                v.push([x, y, z]);
            }
        }
    }
    v
}
fn check_union(w: &World, area: Block) -> Cut {
    let sub = w.cut(area);
    assert!(!sub.cost.capped);
    for t in 0..=w.spec().steps() + w.spec().after {
        sub.balance(t);
    }
    if area.size() == 1 {
        let v = w.point(area.lo);
        assert_eq!(sub.initial[v.initial], 1);
        let mut state = v.initial;
        for (i, &(owner, e)) in v.path.iter().enumerate() {
            assert!(owner.contains(area.lo));
            if i < w.spec().pulses {
                assert_eq!((e.left, e.right), (state, 0));
            } else {
                let (child, _) = v.path[i - 1];
                let left = (0..3).all(|a| owner.lo[a] == child.lo[a]);
                assert_eq!(if left { e.left } else { e.right }, state);
            }
            if owner.anchor() == area.lo {
                assert_eq!(sub.owned[i].events().collect::<Vec<_>>(), vec![(e, 1)]);
            } else {
                assert_eq!(sub.owned[i].events().count(), 0);
            }
            state = e.output();
        }
        return sub;
    }
    // Split against the physical tree as well as along it.
    let axis = (0..3).rev().find(|&i| area.hi[i] - area.lo[i] > 1).unwrap();
    let [a, b] = area.halves(axis);
    let a = check_union(w, a);
    let b = check_union(w, b);
    for i in 0..3 {
        assert_eq!(a.initial[i] + b.initial[i], sub.initial[i]);
    }
    for t in 0..w.spec().steps() {
        let mut sum = a.owned[t].clone();
        sum.add(&b.owned[t]);
        assert_eq!(sum, sub.owned[t]);
        let (x, y, z) = (a.balance(t + 1), b.balance(t + 1), sub.balance(t + 1));
        assert_eq!(x.across + y.across, z.across);
        assert_eq!(x.mobile + y.mobile, z.mobile);
    }
    sub
}
fn demo(spec: Spec, k: u64) -> World {
    World::create(spec, Tape::stress(spec.plan(4), k))
}
#[test]
fn recursively_partitioned_slices_reconstruct_every_time_and_inventory() {
    for (sites, geometry) in [
        (1, Geometry::Parallel),
        (15, Geometry::Parallel),
        (17, Geometry::Parallel),
        (32, Geometry::Spatial { axes: 2 }),
        (64, Geometry::Spatial { axes: 3 }),
    ] {
        let spec = Spec {
            sites,
            geometry,
            pulses: if geometry == Geometry::Parallel { 7 } else { 2 },
            after: 4,
        };
        for k in 0..8 {
            let w = demo(spec, k);
            let u = check_union(&w, w.dimensions());
            assert_eq!(u.initial, w.global().initial);
            assert_eq!(u.owned, w.global().layers);
            for t in 0..w.history().len() {
                let b = w.history()[t];
                let v = u.balance(t);
                assert_eq!(v.across, 0);
                assert_eq!(v.open, b.open);
                assert_eq!(v.mobile, b.mobile);
                assert_eq!(v.trapped, b.trapped);
                assert_eq!(v.solid, b.plugs);
                assert_eq!(v.discharged, b.b + b.b_solid);
                assert_eq!(v.granted + b.a + b.a_solid, 3 * sites - v.initial);
                assert_eq!(b.mass(), 3 * sites);
                let mut seen = std::collections::HashSet::new();
                for j in 0..b.open {
                    let p = w.select(t, j).unwrap();
                    let atom = if t > 0 {
                        let (block, e) = p.path[t.min(spec.steps()) - 1];
                        assert_ne!(e.output(), 0);
                        block.anchor()
                    } else {
                        p.xyz
                    };
                    assert!(seen.insert(atom));
                    assert_eq!(p, w.point(p.xyz));
                }
                assert!(w.select(t, b.open).is_none());
            }
        }
    }
}
#[test]
fn independent_tape_replay_and_parallel_order() {
    let spec = Spec {
        sites: 128,
        pulses: 1,
        geometry: Geometry::Spatial { axes: 3 },
        after: 2,
    };
    let plan = spec.plan(8);
    let key = 451;
    let a = demo(spec, 1);
    let b = World::create(spec, Tape::test_seed(plan, key));
    let c = World::create(spec, Tape::stress(plan, key));
    assert_eq!(b.history(), c.history());
    assert_eq!(b.global(), c.global());
    assert_ne!(a.global(), c.global());
    let mut bytes = vec![0u8; plan.bytes()];
    let mut g = causal_matter::create::tape::TestCoins(key);
    for bs in bytes.chunks_exact_mut(8) {
        bs.copy_from_slice(&g.word().to_le_bytes());
    }
    let d = World::create(spec, Tape::read(plan, &bytes[..]).unwrap());
    let where_ = all(c.dimensions());
    let forward: Vec<_> = where_.iter().map(|&x| b.point(x)).collect();
    std::thread::scope(|scope| {
        for i in 0..4 {
            let f = &forward;
            let w = &where_;
            let c = &c;
            let d = &d;
            scope.spawn(move || {
                for j in (i..w.len()).step_by(4).rev() {
                    assert_eq!(f[j], c.point(w[j]));
                    assert_eq!(f[j], d.point(w[j]));
                }
            });
        }
    });
}
#[test]
fn recompute_paired_distributions() {
    for i in 0..36 {
        let e = Event::decode(i);
        assert_eq!(e.code(), i);
        if !e.active() && (e.plug || e.grant > 0) {
            continue;
        }
        let mut f = Layer::new(true);
        f.counts[i] = 1;
        assert!(e.seal_numerator(true) < 16);
        assert_eq!(f.receipt().outlets[e.output()], 1);
    }
    // Non-exchangeability even for adjacent children with the same total.
    let e = Event {
        left: 0,
        right: 2,
        grant: 0,
        plug: false,
    };
    assert_ne!(
        e.seal_numerator(false),
        Event {
            left: 2,
            right: 0,
            ..e
        }
        .seal_numerator(false)
    );
}
#[test]
fn wide_queries_and_last_survivor() {
    let spec = Spec {
        sites: 1_000_000_000_000,
        pulses: 40,
        geometry: Geometry::Parallel,
        after: 6,
    };
    let w = demo(spec, 3937);
    let p = w.select(40, 0).unwrap();
    assert_eq!(p.xyz, [314351564256, 0, 0]);
    assert_eq!(w.history()[40].open, 1);
    assert_eq!(w.cut(Block::point(p.xyz)).balance(40).open, 1);
    let area = Block {
        lo: [1234567, 0, 0],
        hi: [987654321000, 1, 1],
    };
    let past = w.cut(area);
    assert_eq!(past.balance(0).open, area.size());
    assert!(past.cost.paths <= 2 * spec.levels() && !past.cost.capped);
    assert_eq!(w.select(40, 0).unwrap(), p);
}
#[test]
#[should_panic]
fn out_of_bounds_not_wrapped() {
    let s = Spec {
        sites: 4,
        pulses: 1,
        geometry: Geometry::Parallel,
        after: 3,
    };
    let _ = demo(s, 4).point([4, 0, 0]);
}

fn tree_order(area: Block, axes: usize, depth: usize, leaves: &mut Vec<[u64; 3]>) {
    if area.size() == 1 {
        leaves.push(area.lo)
    } else {
        for half in area.halves(depth % axes) {
            tree_order(half, axes, depth + 1, leaves);
        }
    }
}

#[test]
fn every_box_and_every_rank_against_tree_order() {
    let mut off_center = 0;
    for (sites, axes) in [(11, 1), (16, 2), (32, 3)] {
        for seed in 0..8 {
            let spec = Spec {
                sites,
                geometry: if axes == 1 {
                    Geometry::Parallel
                } else {
                    Geometry::Spatial { axes }
                },
                pulses: 1,
                after: 2,
            };
            let world = demo(spec, seed);
            let root = world.dimensions();
            let mut locs = vec![];
            tree_order(root, axes, 0, &mut locs);
            let points: Vec<_> = locs.iter().map(|&x| world.point(x)).collect();
            for t in 0..=spec.steps() + spec.after {
                let mut seen = std::collections::HashSet::new();
                let mut rank = 0;
                for p in &points {
                    let k = t.min(spec.steps());
                    if p.path.iter().take(k).any(|&(_, e)| e.output() == 0) {
                        continue;
                    }
                    let owner = if k == 0 {
                        p.xyz
                    } else {
                        p.path[k - 1].0.anchor()
                    };
                    if seen.insert(owner) {
                        off_center += usize::from(p.xyz != owner);
                        assert_eq!(world.select(t, rank).as_ref(), Some(p));
                        rank += 1;
                    }
                }
                assert_eq!(rank, world.history()[t].open);
                assert!(world.select(t, rank).is_none());
            }
            for &lo in &locs {
                for &last in &locs {
                    if (0..3).any(|j| last[j] < lo[j]) {
                        continue;
                    }
                    let area = Block {
                        lo,
                        hi: last.map(|x| x + 1),
                    };
                    let read = world.cut(area);
                    let mut init = [0; 3];
                    let mut expected = vec![[0; 36]; spec.steps()];
                    for p in &points {
                        if !area.contains(p.xyz) {
                            continue;
                        }
                        init[p.initial] += 1;
                        for (j, (b, e)) in p.path.iter().enumerate() {
                            if b.anchor() == p.xyz {
                                expected[j][e.code()] += 1;
                            }
                        }
                    }
                    assert_eq!(init, read.initial);
                    for (i, layer) in read.owned.iter().enumerate() {
                        assert_eq!(expected[i], layer.counts);
                        read.balance(i + 1);
                    }
                }
            }
        }
    }
    assert!(off_center > 0);
}

#[test]
fn packing_stays_in_bounds_with_adversarial_tails() {
    use causal_matter::create::tape::{Coins, Plan, PRIME};
    let input = [PRIME - 1, (1 << 60) + 1, 7, 33, 1, 3];
    let bytes: Vec<_> = input.into_iter().flat_map(u64::to_le_bytes).collect();
    let a = Tape::read(
        Plan {
            birth: 2,
            paths: 1,
            descent: 0,
        },
        &bytes[..],
    )
    .unwrap()
    .with_packing();
    let mut b = a.birth();
    assert_eq!(b.bits(59), Some(3));
    assert_eq!(b.bits(2), Some(2));
    assert_eq!(b.bits(60), Some(3));
    assert_eq!(b.bits(59), Some((1 << 59) - 2));
    assert_eq!(b.bits(60), Some(3));
    assert_eq!(b.bits(60), Some(1));
    assert_eq!(b.bits(60), Some(33));
    assert_eq!(b.bits(1), None);
    let spec = Spec {
        sites: 32,
        geometry: Geometry::Spatial { axes: 3 },
        pulses: 2,
        after: 3,
    };
    let plan = spec.packed_plan(4);
    let zeros = World::create(
        spec,
        Tape::read(plan, std::io::repeat(0)).unwrap().with_packing(),
    );
    assert!(zeros.capped);
    let whole = zeros.cut(zeros.dimensions());
    assert_eq!(whole.balance(20).across, 0);
    for t in zeros.history() {
        assert_eq!(t.mass(), 96);
    }
    assert!(zeros.point([0; 3]).cost.capped);
    let x = World::create(spec, Tape::stress(plan, 8888).with_packing());
    let y = World::create(spec, Tape::test_seed(plan, 8888).with_packing());
    let mut order = all(x.dimensions());
    order.reverse();
    for cell in order {
        assert_eq!(x.point(cell), y.point(cell));
    }
    check_union(&x, x.dimensions());
}
