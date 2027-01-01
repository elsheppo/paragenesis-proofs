use causal_matter::create::tape::TestCoins;
use causal_matter::loops::{reference::Full, Clock, Field, Patch, Site, Spec, World, MAX_H};

fn spec(dim: usize) -> Spec {
    Spec {
        recurring: false,
        dim,
        n: if dim == 2 { 28 } else { 12 },
        pulses: 5,
        hops: 24,
        shell: 4,
        wide: 24,
        reads: 8,
    }
}
fn tags(key: u64) -> impl FnMut() -> bool {
    let mut g = TestCoins(key);
    move || g.word() & 1 == 1
}
fn whole(s: Spec) -> Patch {
    Patch {
        lo: [0; 3],
        hi: [s.n, s.n, if s.dim == 3 { s.n } else { 1 }],
    }
}
fn check(s: Spec, seed: u64) {
    let f = Field::stress(s, seed);
    let full = Full::coupled(&f, tags(!seed));
    let w = World::form(f, tags(!seed));
    assert_eq!(w.ledger(), &full.ledger);
    let root = whole(s);
    let mut left = root;
    let mut right = root;
    left.hi[0] = s.n / 2;
    right.lo[0] = s.n / 2;
    let t = s.pulses;
    let a = w.balance(left, t);
    let b = w.balance(right, t);
    assert_eq!(a.through[0], -b.through[1]);
    assert_eq!(
        a.retained,
        left.points().map(|x| full.point(x, t).mass()).sum::<u64>()
    );
    assert_eq!(a.retained + b.retained, w.balance(root, t).retained);
    for t in (0..=s.pulses).rev() {
        let x = w.region(root, t);
        assert_eq!(x, full.history[t]);
        for (p, v) in root.points().zip(x) {
            assert!(v.balance(w.ledger().supplied(t)));
            if t > 0 && full.point(p, t - 1).closed {
                assert!(v.closed && v.trapped >= full.point(p, t - 1).trapped + 2);
            }
            for d in 0..2 * s.dim {
                if let Some(q) = s.neighbor(p, d) {
                    assert_eq!(v.received[d], full.point(q, t).sent[d ^ 1]);
                } else {
                    assert_eq!(v.sent[d] + v.received[d], 0);
                }
            }
        }
    }
    for p in [[0; 3], root.hi.map(|u| u - 1), s.center(), s.ports()[0]] {
        assert_eq!(w.point(p, t), full.point(p, t));
        assert_eq!(w.point(p, 2), full.point(p, 2));
    }
}
#[test]
fn ledger_halos_rewind_and_all_faces() {
    for d in 2..=3 {
        for k in 0..12 {
            check(
                Spec {
                    recurring: true,
                    ..spec(d)
                },
                k,
            );
            check(spec(d), k);
        }
    }
    check(
        Spec {
            wide: 256,
            shell: 12,
            ..spec(3)
        },
        45,
    );
    check(
        Spec {
            wide: 256,
            hops: 5,
            ..spec(3)
        },
        87,
    );
}
#[test]
fn clock_tail_exhaustive() {
    let s = Spec {
        hops: 12,
        pulses: 4,
        ..spec(3)
    };
    let clipped = (0..4096).filter(|&b| Clock::decode(s, b).clipped).count();
    assert_eq!(clipped, 1 + 12 + 66 + 220);
}
#[test]
fn no_tiling_leak_on_small_halos() {
    for dim in 2..=3 {
        let s = Spec {
            dim,
            n: if dim == 2 { 65 } else { 30 },
            pulses: 3,
            hops: 6,
            reads: 4,
            ..spec(dim)
        };
        for seed in 100..104 {
            let f = Field::stress(s, seed);
            assert!(s.plan(f.clock().total).paths < s.n.pow(dim as u32));
            let full = Full::coupled(&f, tags(seed));
            let w = World::form(f, tags(seed));
            assert_eq!(&full.ledger, w.ledger());
            let q = s.center();
            let mut p = q;
            p[0] -= 1;
            let mut y = q;
            y[1] -= 1;
            let mut z = y;
            z[0] -= 1;
            let order = [p, q, y, z];
            let reads = order.map(|x| w.point(x, s.pulses));
            let rev = World::form(Field::stress(s, seed), tags(seed));
            for i in (0..4).rev() {
                assert_eq!(reads[i], full.point(order[i], s.pulses));
                assert_eq!(reads[i], rev.point(order[i], s.pulses));
            }
            assert_eq!(reads[0].received[0], reads[1].sent[1]);
        }
    }
}
#[test]
fn an_actual_plaquette_carries_flow_across_the_cut() {
    let s = Spec {
        pulses: 1,
        hops: 1,
        n: 6,
        ..spec(3)
    };
    let make = |cut| {
        let mut sites = vec![
            Site {
                threshold: 4,
                wide: [true; 3],
                delay: [1; 6],
                hold: [0; 6],
                arrows: [7; MAX_H]
            };
            s.volume()
        ];
        let mut path = [[2, 2, 2], [3, 2, 2], [3, 3, 2], [2, 3, 2]];
        for ([x, y, z], d) in path.iter_mut().zip([0, 2, 1, 3]) {
            sites[*x + 6 * (*y + 6 * *z)].arrows[0] = d;
        }
        Full::solve(s, Clock::decode(s, 0), sites, || false, cut)
    };
    let v = make(false);
    let u = make(true);
    for (x, d) in [
        ([2, 2, 2], 0),
        ([3, 2, 2], 2),
        ([3, 3, 2], 1),
        ([2, 3, 2], 3),
    ] {
        let a = v.point(x, 1);
        assert_eq!(a.sent[d], 2);
        assert_eq!(a.held(), 1);
        assert_eq!(a.inward(d), -2);
    }
    assert_ne!(v.history[1], u.history[1]);
}

#[test]
fn plane_includes_ties_and_ranks_its_entire_dependency_slab() {
    use causal_matter::loops::sections::Plane;
    use std::collections::BTreeSet;
    for dim in [2, 3] {
        let s = Spec { n: 7, ..spec(dim) };
        for a in -2i32..=2 {
            for b in -2i32..=2 {
                for c in -2i32..=2 {
                    if (dim == 2 && c != 0) || [a, b, c] == [0; 3] {
                        continue;
                    }
                    let normal = [a, b, c];
                    for offset in -5..=5 {
                        let p = Plane { normal, offset };
                        let truth: Vec<_> = whole(s)
                            .points()
                            .filter(|x| {
                                let y = normal
                                    .iter()
                                    .zip(x)
                                    .map(|(n, u)| 2 * n * (*u as i32))
                                    .sum::<i32>()
                                    - offset as i32;
                                y.abs() <= a.abs() + b.abs() + c.abs()
                            })
                            .collect();
                        let out = p.points(s);
                        assert_eq!(truth.len(), out.len());
                        assert_eq!(
                            truth.into_iter().collect::<BTreeSet<_>>(),
                            out.into_iter().collect()
                        );
                    }
                }
            }
        }
    }
}
#[test]
fn oblique_and_axis_planes_replay_across_neighboring_tiles() {
    use causal_matter::loops::sections::Plane;
    let s = Spec {
        dim: 2,
        n: 128,
        hops: 4,
        pulses: 2,
        reads: 2,
        shell: 2,
        recurring: true,
        ..spec(2)
    };
    let f = Field::stress_planes(s, 21);
    assert!(s.plane_plan(f.clock().total).paths > 1);
    let r = Full::coupled(&f, || false);
    let world = World::form(f, || false);
    let p = Plane {
        normal: [-2, 1, 0],
        offset: -128,
    };
    let q = Plane {
        normal: [0, 1, 0],
        offset: 127,
    };
    let a = world.plane(p, 2);
    let b = world.plane(q, 1);
    assert_eq!(b.len(), 2 * s.n);
    for &(x, y) in &a {
        assert_eq!(y, r.point(x, 2));
    }
    for &(x, y) in &b {
        assert_eq!(y, r.point(x, 1));
    }
    let rev = World::form(Field::stress_planes(s, 21), || false);
    assert_eq!(b, rev.plane(q, 1));
    assert_eq!(a, rev.plane(p, 2));
}
#[test]
fn true_byte_paths_and_truncation() {
    use std::io::{Cursor, Read};
    let s = Spec {
        dim: 3,
        n: 10000,
        pulses: 3,
        hops: 28,
        reads: 5,
        wide: 6,
        shell: 6,
        recurring: true,
    };
    let mut bytes = Vec::new();
    let mut g = TestCoins(179);
    bytes.extend_from_slice(&0u128.to_le_bytes());
    bytes.extend((0..s.plan(3).words()).flat_map(|_| g.word().to_le_bytes()));
    assert!(Field::read(s, Cursor::new(&bytes[..bytes.len() - 1])).is_err());
    let mut cur = Cursor::new(&bytes);
    let f = Field::read(s, &mut cur).unwrap();
    assert_eq!(cur.bytes().count(), 0);
    assert!(s.estimate(false).tv < 1e-5);
    let a = World::form(f, tags(1));
    let b = World::form(Field::read(s, &bytes[..]).unwrap(), tags(1));
    assert_eq!(a.ledger(), b.ledger());
    assert_eq!(a.point(s.center(), 2), b.point(s.center(), 2));
}

#[test]
fn implicit_voltage_certificate_with_actual_seams() {
    use causal_matter::loops::implicit::{
        oracle::{pos, Dense},
        Field, Law, World,
    };
    for dim in [2, 3] {
        let law = Law {
            dim,
            n: if dim == 2 { 15 } else { 7 },
            epochs: 4,
            z: dim as i64,
            depth: 110,
            reads: 4,
        };
        for seed in 0..4 {
            let f = Field::stress(law, seed);
            let dense = Dense::coupled(&f);
            let w = World::form(f);
            assert_eq!(w.ledger(), dense.log);
            for i in [0, law.volume() - 1, law.volume() / 2, law.volume() / 2 - 1] {
                let v = w.history(pos(law, i));
                for (t, p) in v.iter().enumerate() {
                    assert_eq!(*p, dense.history[t][i]);
                }
            }
        }
    }
}
#[test]
fn finite_depth_is_one_global_conservative_world_even_when_bad() {
    use causal_matter::loops::implicit::{Field, Law, World};
    for z in [1, 6, 18] {
        let s = Law {
            dim: 3,
            n: 12,
            epochs: 4,
            z,
            depth: 1,
            reads: 4,
        };
        let w = World::form(Field::stress(s, 381));
        let mut total = [0u64; 4];
        for k in 0..s.n {
            for j in 0..s.n {
                let mut plus = None;
                for i in 0..s.n {
                    let h = w.history([i, j, k]);
                    let mut paid = 0;
                    for t in 0..4 {
                        paid += w.ledger()[t].grant;
                        let v = h[t + 1];
                        assert!(v.balance(paid));
                        total[t] += v.local.mass() + v.dissolved;
                    }
                    if let Some(sent) = plus {
                        assert_eq!(h[4].local.received[1], sent);
                    }
                    plus = Some(h[4].local.sent[0]);
                }
            }
        }
        for (e, v) in w.ledger().iter().zip(total) {
            assert_eq!(v + e.remaining, (64 + 4 * 14 + 2 * 10) * s.volume() as u64);
        }
    }
}
#[test]
fn adverse_seeds_do_not_depend_on_random_typicality() {
    use causal_matter::loops::implicit::{Field, Law, World};
    for dim in [2, 3] {
        let s = Law {
            dim,
            n: 4,
            epochs: 8,
            z: 1,
            depth: 3,
            reads: 3,
        };
        for b in [0u8, 1, 127, 255] {
            let v = vec![b; s.plan().bytes()];
            let w = World::form(Field::read(s, &v[..]).unwrap());
            let a = w.history([0; 3]);
            for (i, x) in a.iter().enumerate() {
                assert!(x.balance(w.ledger()[..i].iter().map(|e| e.grant).sum()));
            }
        }
    }
}

#[test]
fn compressed_implicit_halo_agrees_with_global_intervals() {
    use causal_matter::loops::implicit::{oracle::Dense, Field, Law, World};
    // Probe both sides of a polynomial residue tile seam, a corner and
    // the actual port. The full comparison is too big for the scale test.
    for s in [
        Law {
            dim: 2,
            n: 380,
            epochs: 3,
            z: 12,
            depth: 18,
            reads: 4,
        },
        Law {
            dim: 3,
            n: 70,
            epochs: 1,
            z: 18,
            depth: 13,
            reads: 4,
        },
    ] {
        let w = s.width();
        assert!(s.plan().paths < s.n.div_ceil(w).pow(s.dim as u32));
        let f = Field::stress(s, 78201);
        let r = Dense::coupled(&f);
        let world = World::form(f);
        assert_eq!(&r.log, world.ledger());
        let a = [w - 1, w - 1, if s.dim == 3 { w - 1 } else { 0 }];
        let mut b = a;
        b[0] += 1;
        for x in [a, b, [0; 3], s.port()] {
            let i = x[0] + s.n * (x[1] + s.n * x[2]);
            for (t, p) in world.history(x).iter().enumerate() {
                assert_eq!(*p, r.history[t][i]);
            }
        }
    }
}
#[test]
#[should_panic(expected = "window exceeds local index range")]
fn reject_oversize_window_before_tape_allocation() {
    use causal_matter::loops::implicit::Law;
    Law {
        dim: 3,
        n: 2048,
        epochs: 8,
        z: 1,
        depth: 128,
        reads: 2,
    }
    .plan();
}

#[test]
fn inlet_window_with_trillion_scale_exterior() {
    use causal_matter::loops::length::{Assay, Inlet, Kernel};
    let full = Inlet {
        dim: 3,
        side: 16384,
        length: 1,
    };
    let s = full.window(64);
    let k = Kernel::build(s);
    assert!(k.truncation(full) + k.noise_error() < 1e-5);
    assert_eq!(k.weight.iter().sum::<i128>(), 1i128 << 60);
    assert!(k.weight.iter().all(|v| *v >= 0));
    let b = 8;
    let n = 1 << 20;
    let mut rng = TestCoins(44);
    let raw: Vec<_> = (0..Assay::plan(b).words())
        .flat_map(|_| rng.word().to_le_bytes())
        .collect();
    let make = || {
        let mut r = TestCoins(662);
        let mut calls = 0;
        let a = Assay::form(full, &k, n, b, &raw[..], || {
            calls += 1;
            r.word() & 1 == 1
        })
        .unwrap();
        assert_eq!(calls, s.volume() as u64 + n);
        a
    };
    let a = make();
    let coords = [
        0,
        1,
        31,
        32,
        33,
        16383,
        full.volume() - 1,
        full.volume() / 2,
    ];
    let z = coords.map(|i| a.read(i));
    let other = make();
    assert_eq!(a.high(), other.high());
    for j in (0..b).rev() {
        assert_eq!(z[j], other.read(coords[j]));
        assert_eq!(z[j].solid + z[j].stock + z[j].trapped, 2);
    }
    for i in 0..s.volume() {
        let x = s.project(i, full.side).unwrap();
        assert_eq!(full.project(x, s.side), Some(i));
    }
}
#[test]
fn periodic_measurement_residual_and_extremes() {
    use causal_matter::loops::length::{Assay, Inlet, Kernel};
    for dim in [2, 3] {
        let full = Inlet {
            dim,
            side: 16,
            length: 4,
        };
        let k = Kernel::build(full);
        assert!(k.residual > 0 && k.noise_error() < 1e-6);
        for v in [false, true] {
            let raw = vec![0; Assay::plan(1).bytes()];
            let mut count = 0;
            let a = Assay::form(full, &k, 4, 1, &raw[..], || {
                count += 1;
                v
            })
            .unwrap();
            assert_eq!(count, full.volume());
            assert_eq!(a.high(), v);
            assert_eq!(a.read(0).solid, if v { 2 } else { 0 });
        }
    }
}

#[test]
fn hard_inlet_through_actual_exterior_labels() {
    use causal_matter::loops::length::{Assay, Inlet, Kernel};
    let full = Inlet {
        dim: 2,
        side: 256,
        length: 2,
    };
    let k = Kernel::build(full.window(32));
    let trials = 1 << 14;
    for key in 0..128 {
        let mut r = TestCoins(key);
        let raw: Vec<_> = (0..Assay::plan(5).words())
            .flat_map(|_| r.word().to_le_bytes())
            .collect();
        let mut other = raw.clone();
        other[..24].fill(0);
        let mut g = TestCoins(key + 384);
        let mut calls = 0;
        let a = Assay::hard(full, &k, trials, 5, &raw[..], || {
            calls += 1;
            g.word() & 1 == 0
        })
        .unwrap();
        let mut g = TestCoins(key + 384);
        let b = Assay::hard(full, &k, trials, 5, &other[..], || g.word() & 1 == 0).unwrap();
        assert_eq!(calls, trials + 1024);
        assert_eq!(a.high(), b.high());
        let i = if a.high() { 128 } else { 91 };
        let probes = [i, i + 1, 0, 255, full.volume() - 1];
        let first = probes.map(|x| a.read(x));
        for j in (0..5).rev() {
            let m = b.read(probes[j]);
            assert_eq!(m, first[j]);
            assert_eq!(m.solid + m.trapped + m.stock, 2);
        }
    }
}

#[test]
fn persistent_conductance_across_real_residue_seams() {
    use causal_matter::loops::implicit::{oracle::Dense, Field, Law, World};
    for s in [
        Law {
            dim: 2,
            n: 280,
            epochs: 3,
            z: 12,
            depth: 14,
            reads: 4,
        },
        Law {
            dim: 3,
            n: 68,
            epochs: 2,
            z: 18,
            depth: 9,
            reads: 4,
        },
    ] {
        let w = s.width();
        assert!(s.plan().paths < s.n.div_ceil(w).pow(s.dim as u32));
        let f = Field::stress(s, 0xab805);
        let r = Dense::quenched(&f);
        let world = World::form_quenched(f);
        assert_eq!(&r.log, world.ledger());
        let a = [w - 1, w - 1, if s.dim == 3 { w - 1 } else { 0 }];
        let mut b = a;
        b[0] += 1;
        let mut c = b;
        c[1] += 1;
        let mut d = a;
        d[1] += 1;
        let points = [a, b, c, d];
        let records = points.map(|p| world.history(p));
        for k in (0..4).rev() {
            let p = points[k];
            let i = p[0] + s.n * (p[1] + s.n * p[2]);
            assert_eq!(records[k], world.history(p));
            let face = [0, 2, 1, 3][k];
            for (t, row) in records[k].iter().enumerate() {
                assert_eq!(*row, r.history[t][i]);
                let next = records[(k + 1) % 4][t];
                assert_eq!(row.local.sent[face], next.local.received[face ^ 1]);
                assert_eq!(row.local.received[face], next.local.sent[face ^ 1]);
            }
        }
    }
}

#[test]
fn bad_quenched_approximation_still_conserves_every_pore() {
    use causal_matter::loops::implicit::{Field, Law, World};
    let s = Law {
        dim: 3,
        n: 10,
        epochs: 4,
        z: 1,
        depth: 1,
        reads: 4,
    };
    assert_eq!(s.quenched_bound().tv, 1.);
    let w = World::form_quenched(Field::stress(s, 471));
    let mut mass = [0; 4];
    let mut closed = 0;
    let mut trapped = 0;
    let mut visits = 0;
    for p in (Patch {
        lo: [0; 3],
        hi: [s.n; 3],
    })
    .points()
    {
        let v = w.history(p);
        let mut paid = 0;
        for t in 1..=4 {
            let grant = w.ledger()[t - 1].grant;
            paid += grant;
            assert!(v[t].balance(paid));
            mass[t - 1] += v[t].local.mass() + v[t].dissolved;
            if v[t - 1].local.closed {
                assert!(v[t].local.closed);
                assert!(v[t].local.trapped >= v[t - 1].local.trapped + grant);
                trapped += 1;
            }
            if v[t].local.closed {
                closed += 1;
            }
            visits += 1;
        }
    }
    assert!(closed > 0 && closed < visits && trapped > 0);
    for (e, m) in w.ledger().iter().zip(mass) {
        assert_eq!(e.remaining + m, (64 + 4 * 14 + 2 * 10) * s.volume() as u64);
    }
}
