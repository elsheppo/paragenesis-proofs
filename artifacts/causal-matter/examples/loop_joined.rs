//! See JOINED.md. The fast capillary graph and the slow diffusion graph
//! use the *same* permanent conductance. The observer sees one face.
use causal_matter::create::tape::TestCoins;
use causal_matter::loops::{
    implicit::{
        oracle::{pos, Dense},
        Field, Law, World,
    },
    wash::Wash,
    Point, Spec,
};
use rayon::prelude::*;

struct Rock {
    flow: World,
    wash: Wash,
}

impl Rock {
    /// One of law.reads pays for pressure. The remaining addresses are
    /// available to the observer. Only the mobility bits enter the wash.
    fn form(law: Law, raw: &[u8], wide: u16, radius: usize, contact: impl FnMut() -> bool) -> Self {
        assert!(law.z == 1 && law.reads >= 2 && law.epochs >= 2);
        assert!(radius <= law.depth * law.epochs || law.width() == law.n);
        let spec = Spec {
            dim: law.dim,
            n: law.n,
            wide,
            shell: radius,
            pulses: law.epochs,
            hops: law.epochs,
            reads: law.reads,
            recurring: true,
        };
        let f = Field::read(law, raw).unwrap();
        let wash = Wash::grow(
            spec,
            |x, k| {
                let top = f.input(x).noise[0][k] & ((1 << 47) - 1);
                top >= (256 - i64::from(wide)) << 39
            },
            contact,
        );
        let active = if wash.high() {
            law
        } else {
            Law {
                z: (6 * law.dim) as i64,
                ..law
            }
        };
        // Only the time step changes. Re-read the *identical* coefficient array.
        let field = if wash.high() {
            f
        } else {
            drop(f);
            Field::read(active, raw).unwrap()
        };
        let flow = World::form_quenched(field);
        Self { flow, wash }
    }
    fn precursor(&self, x: Point) -> [u64; 3] {
        // Separate catalyst inventory: unchanged, precipitated or trapped.
        match self.wash.marked.get(&x) {
            None => [1, 0, 0],
            Some(true) => [0, 1, 0],
            Some(false) => [0, 0, 1],
        }
    }
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

// Dense reference for the wired cluster. Use the complement of the top
// byte of the random fractional part rather than the solver's cutoff.
fn cluster(f: &Field, wide: u16) -> Vec<Point> {
    let law = f.law();
    let m = law.volume();
    let mut p: Vec<_> = (0..=m).collect();
    for i in 0..m {
        let x = pos(law, i);
        let v = f.input(x);
        let mut join = |j| {
            let r = root(&mut p, i);
            p[r] = root(&mut p, j);
        };
        for (k, &coord) in x[..law.dim].iter().enumerate() {
            if coord == 0 || coord + 1 == law.n {
                join(m);
            }
            let order = 255 - ((v.noise[0][k] >> 39) & 255);
            if coord + 1 < law.n && order < i64::from(wide) {
                join(i + law.n.pow(k as u32));
            }
        }
    }
    let [x, y, z] = law.port();
    let group = root(&mut p, x + law.n * (y + law.n * z));
    let mut v: Vec<_> = (0..m)
        .filter(|&i| root(&mut p, i) == group)
        .map(|i| pos(law, i))
        .collect();
    v.sort_unstable();
    v
}
fn specimen(s: Law, wide: u16, seed: u64) -> [u64; 8] {
    let mut g = TestCoins(seed);
    let raw: Vec<_> = (0..s.plan().words())
        .flat_map(|_| g.word().to_le_bytes())
        .collect();
    let f = Field::read(s, &raw[..]).unwrap();
    let set = cluster(&f, wide);
    let mut x = s.port();
    x[0] -= 1;
    let point = x[0] + s.n * (x[1] + s.n * x[2]);
    let mut changed = 0;
    let mut signals = [false; 2];
    let mut votes = signals;
    let mut closed = signals;
    let mut first = 0;
    let span = ((1u64 << 32) as f64 / (s.volume() as f64).sqrt()) as u64;
    let key = g.word();
    for (j, p) in [(1 << 31) - span, (1 << 31) + span].into_iter().enumerate() {
        let mut contacts = TestCoins(key);
        let rock = Rock::form(s, &raw, wide, s.n, || (contacts.word() & 0xffff_ffff) < p);
        let mut contacts = TestCoins(key);
        let mut good = 0;
        assert!(!rock.wash.overflow);
        assert_eq!(set.len(), rock.wash.marked.len());
        for a in &set {
            let mark = (contacts.word() & 0xffff_ffff) < p;
            assert_eq!(rock.wash.marked.get(a), Some(&mark));
            good += usize::from(mark);
        }
        let high = 2 * good > set.len();
        assert_eq!(high, rock.wash.high());
        let law = Law {
            z: if high { 1 } else { 6 * s.dim as i64 },
            ..s
        };
        let dense = Dense::quenched(&Field::read(law, &raw[..]).unwrap());
        assert_eq!(rock.flow.ledger(), dense.log);
        let observed = rock.flow.history(x);
        for (t, a) in observed.iter().enumerate() {
            assert_eq!(*a, dense.history[t][point]);
            assert!(a.balance(dense.log[..t].iter().map(|r| r.grant).sum()));
        }
        assert_eq!(rock.precursor(x).iter().sum::<u64>(), 1);
        let current = observed[1].local.inward(0);
        if j == 0 {
            first = current;
        } else {
            changed = u64::from(first != current);
        }
        votes[j] = high;
        signals[j] = current.unsigned_abs() >= if s.dim == 2 { 6 } else { 4 };
        closed[j] = observed[s.epochs].local.closed;
        assert!(!signals[j] || high);
    }
    assert!(!signals[0] || signals[1]);
    assert!(!votes[0] || votes[1]);
    [
        set.len() as u64,
        votes[0] as u64,
        votes[1] as u64,
        changed,
        signals[0] as u64,
        signals[1] as u64,
        u64::from(signals[0] != signals[1]),
        u64::from(closed[0] != closed[1]),
    ]
}

fn main() {
    if std::env::args().nth(1).is_some_and(|x| x == "--scale") {
        scale();
        return;
    }
    const REPS: usize = 1024;
    println!("dim\tn\tp256\tpairs\tcontacts_total\tlong_low\tlong_high\ttransfer_changed\tface_low\tface_high\tface_flips\tfinal_seal_flips");
    for dim in [2, 3] {
        let s = Law {
            dim,
            n: if dim == 2 { 12 } else { 6 },
            epochs: 2,
            z: 1,
            depth: 128,
            reads: 2,
        };
        let mut gap = 0;
        for wide in [16, 192] {
            let r = (0..REPS)
                .into_par_iter()
                .map(|i| specimen(s, wide, 0xedb103 + i as u64))
                .reduce(|| [0; 8], |a, b| std::array::from_fn(|i| a[i] + b[i]));
            println!(
                "{dim}\t{}\t{wide}\t{REPS}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                s.n, r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7]
            );
            if wide == 16 {
                gap = r[6];
            } else {
                assert!(r[6] > gap && r[7] > 0);
            }
        }
    }
}

fn scale() {
    let s = Law {
        dim: 2,
        n: 1_000_000,
        epochs: 2,
        z: 1,
        depth: 280,
        reads: 2,
    };
    let (wide, shell) = (16, 16);
    let mut g = TestCoins(0x63ced);
    let raw: Vec<_> = (0..s.plan().words())
        .flat_map(|_| g.word().to_le_bytes())
        .collect();
    let mut reagent = TestCoins(0x90e07);
    let rock = Rock::form(s, &raw, wide, shell, || reagent.word() & 1 != 0);
    let x = [s.n / 4 - 1, s.n / 4, 0];
    let row = rock.flow.history(x);
    assert_eq!(rock.flow.history(x), row);
    let mut paid = 0;
    for (t, a) in row.iter().enumerate() {
        if t > 0 {
            paid += rock.flow.ledger()[t - 1].grant;
        }
        assert!(a.balance(paid));
    }
    assert_eq!(rock.precursor(x).iter().sum::<u64>(), 1);
    let b = s.quenched_bound();
    // On each conductivity axis, at most two initial intervals.
    // Here E+A=49E changes to 2E+A=50E.
    let pressure = 4. * (1. / 16.) * (3.0f64 / 16.).powi(15);
    let edges = b.edges * 50. / 49.;
    let err = pressure + edges + b.films + b.seed;
    assert!(err < 1e-4);
    println!("m\tbytes\tcontacts\toverflow\tlong\tfirst_inward\tfinal_solid\tpressure\tedges\tfilms\tseed\ttv");
    println!(
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{pressure:.6e}\t{edges:.6e}\t{:.6e}\t{:.6e}\t{err:.6e}",
        s.volume(),
        s.plan().bytes(),
        rock.wash.marked.len(),
        rock.wash.overflow as u8,
        rock.wash.high() as u8,
        row[1].local.inward(0),
        row[2].local.solid,
        b.films,
        b.seed
    );
}

#[test]
fn wired_and_clipped_cases_conserve_all_inventories() {
    let s = Law {
        dim: 3,
        n: 5,
        epochs: 3,
        z: 1,
        depth: 6,
        reads: 2,
    };
    let mut g = TestCoins(93);
    let raw: Vec<_> = (0..s.plan().words())
        .flat_map(|_| g.word().to_le_bytes())
        .collect();
    for (radius, wide, expected) in [(1, 256, 0), (5, 0, 1), (5, 256, 125)] {
        let mut calls = 0;
        let rock = Rock::form(s, &raw, wide, radius, || {
            calls += 1;
            true
        });
        assert_eq!(calls, expected);
        assert_eq!(rock.wash.overflow, radius == 1);
        assert_eq!(rock.wash.high(), expected != 0);
        let mut totals = [0; 4];
        for i in 0..s.volume() {
            let x = pos(s, i);
            let mark = rock.precursor(x);
            assert_eq!(mark.iter().sum::<u64>(), 1);
            let history = rock.flow.history(x);
            for (j, p) in history.iter().enumerate() {
                totals[j] += p.dissolved + p.local.mass() + mark.iter().sum::<u64>();
            }
        }
        assert_eq!(totals[0], 65 * s.volume() as u64);
        for (t, ledger) in rock.flow.ledger().iter().enumerate() {
            assert_eq!(
                totals[t + 1] + ledger.remaining,
                (65 + 3 * 14 + 2 * 10) * s.volume() as u64
            );
        }
    }
}
