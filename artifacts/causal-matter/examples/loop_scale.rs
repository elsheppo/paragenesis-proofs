//! Exercise the actual byte-backed private tape via a deterministic source.
//! The transcript theorem requires independent bytes. Stress keys test replay.
use causal_matter::create::tape::TestCoins;
use causal_matter::loops::{sections::Plane, Cell, Clock, Field, Point, Spec, World};
use sha2::{Digest, Sha256};
fn bytes(s: Spec, seed: u64, planes: bool) -> (Field, TestCoins) {
    let mut r = TestCoins(seed);
    let head = r.word() as u128 | (r.word() as u128) << 64;
    let clock = Clock::decode(s, head);
    let key = r.word();
    let plan = if planes {
        s.plane_plan(clock.total)
    } else {
        s.plan(clock.total)
    };
    let mut coins = TestCoins(key);
    let mut v = Vec::with_capacity(plan.bytes() + 16);
    v.extend(head.to_le_bytes());
    for _ in 0..plan.words() {
        v.extend(coins.word().to_le_bytes());
    }
    let field = if planes {
        Field::read_planes(s, &v[..])
    } else {
        Field::read(s, &v[..])
    }
    .unwrap();
    assert_eq!(field.bytes(), v.len());
    (field, r)
}
fn run(s: Spec, seed: u64, planes: bool) {
    let (field, r) = bytes(s, seed, planes);
    let tag = r.0;
    let form = |f| {
        let mut t = TestCoins(tag);
        World::form(f, || t.word() & 1 == 1)
    };
    let w = form(field);
    let rev = form(if planes {
        Field::stress_planes(s, seed)
    } else {
        Field::stress(s, seed)
    });
    assert_eq!(w.ledger(), rev.ledger());
    let l = w.ledger();
    let bonus = l.epochs.iter().filter(|e| e.grant == 3).count();
    let retained = l.initial + s.volume() as u64 - l.epochs.last().unwrap().stock;
    let mut digest = Sha256::new();
    digest.update(format!("{l:?}"));
    let mut count = 0;
    let mut query = |x: Point, t: usize, a: Cell| {
        assert_eq!(a, rev.point(x, t));
        assert!(a.balance(l.supplied(t)));
        count += 1;
        digest.update(format!("{x:?} {t} {a:?}"));
    };
    if planes {
        let p = Plane {
            normal: if s.dim == 3 { [1, -2, 1] } else { [3, -1, 0] },
            offset: if s.dim == 3 { 0 } else { 2 * s.n as i64 },
        };
        let cut = w.plane(p, s.pulses);
        for (x, a) in cut.into_iter().rev() {
            query(x, s.pulses, a);
        }
    } else {
        let mut a = s.center();
        a[0] -= 1;
        let b = s.center();
        let c = s.neighbor(b, 2).unwrap();
        let d = s.neighbor(a, 2).unwrap();
        let coords = [
            a,
            b,
            c,
            d,
            s.ports()[0],
            s.ports()[1],
            [0; 3],
            s.neighbor(d, 4).unwrap(),
        ];
        let cells = coords.map(|x| w.point(x, s.pulses));
        assert_eq!(cells[0].sent[0], cells[1].received[1]);
        for i in (0..coords.len()).rev() {
            query(coords[i], s.pulses, cells[i]);
            query(coords[i], 1, w.point(coords[i], 1));
        }
    }
    let est = s.estimate(planes);
    assert!(est.tv < 1e-4);
    println!(
        "{}\t{}\t{}\t{seed}\t{}\t{}\t{}\t{}\t{}\t{}\t{bonus}\t{count}\t{retained}\t{:.4e}\t{:x}",
        if planes { "plane" } else { "point" },
        s.dim,
        s.volume(),
        s.pulses,
        w.field().clock().total,
        w.field().bytes(),
        est.max_bytes,
        l.wash.marked.len(),
        l.epochs.iter().flat_map(|x| x.received).sum::<u64>(),
        est.tv,
        digest.finalize()
    );
}
fn main() {
    println!("mode\tdim\tm\tseed\tpulses\thops\tfield_bytes\tmax_field_bytes\tcontacts\toutlet_mass\tbonuses\treplayed\tretained\ttv_envelope\tsha256");
    let s = Spec {
        dim: 3,
        n: 10_000,
        pulses: 6,
        hops: 42,
        shell: 7,
        wide: 5,
        reads: 8,
        recurring: true,
    };
    for n in [100, 1000, 10000] {
        run(Spec { n, ..s }, 157, false);
    }
    for seed in [1, 2, 5, 8] {
        run(s, seed, false);
    }
    run(
        Spec {
            dim: 2,
            n: 1024,
            pulses: 3,
            hops: 31,
            reads: 1,
            ..s
        },
        21,
        true,
    );
    run(
        Spec {
            n: 96,
            pulses: 1,
            hops: 24,
            reads: 1,
            shell: 4,
            wide: 2,
            ..s
        },
        2,
        true,
    );
}
