//! Nonlinear feedback, the contact threshold, and a mean-only falsifier.
use causal_matter::create::{
    catalyst::{Preparation, DEN},
    tape::Tape,
    Geometry, Spec,
};
use rayon::prelude::*;
fn prep(log: u32, dilution: u32, turns: u32) -> Preparation {
    Preparation {
        spec: Spec {
            sites: 1 << log,
            pulses: 1,
            geometry: Geometry::Spatial { axes: 3 },
            after: 4,
        },
        dilution,
        turns,
    }
}
struct Noise(u64);
impl Noise {
    fn word(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0xa0761d6478bd642f);
        let z = (self.0 as u128) * ((self.0 ^ 0xe7037ed1a0b428db) as u128);
        (z as u64) ^ ((z >> 64) as u64)
    }
}
fn scale() {
    println!("m\tdilution\tturns\tcontact_limit\tmade_contacts\tTV_numerical\tp_known_calls\tknown_wet\tknown_closed_at\tknown_post_A_solid\tknown_mark\tunknown_wet");
    for log in [12, 20, 30, 40] {
        for (d, t) in [
            (log / 2, 0),
            (log / 2, 4),
            (log / 2, 12),
            (log / 2, 24),
            (log / 2, 40),
            (3, 12),
            (0, 0),
        ] {
            let a = prep(log, d, t);
            let mut g = Noise(300 + log as u64 * 100 + d as u64 * 5 + t as u64);
            let mark = || Tape::stress(a.mark_plan(4), 143).with_packing();
            let tr = || Tape::stress(a.spec.packed_plan(4), 788).with_packing();
            let m = a.spec.sites;
            let n = a.contacts(4, 7);
            let mut calls = 0u64;
            let mut wet = String::from("skipped");
            if n <= 1 << 24 {
                let v = a.form(
                    7,
                    || {
                        calls += 1;
                        g.word() >> 63 != 0
                    },
                    mark(),
                    tr(),
                );
                assert_eq!(calls, n);
                assert!(v.world.history().iter().all(|h| h.mass() == 3 * m));
                wet = v.world.global().initial[2].to_string();
            }
            let v = a.rate(1, 2, mark(), tr());
            let h = v.world.history();
            let j = h.iter().position(|h| h.open == 0).unwrap_or(0);
            let x = v.world.global().initial[2];
            let b = v.mark(x % m);
            assert_eq!(v.world.point([0; 3]), v.world.point([0; 3]));
            assert_eq!(v.mark(x % m), b);
            println!(
                "{m}\t{d}\t{t}\t{n}\t{calls}\t{:.6e}\t0\t{x}\t{j}\t{}\t{b}\t{wet}",
                a.numerical_tv(4, 4),
                h.last().unwrap().a_solid
            );
        }
    }
}
const N: usize = 8192;
const TESTS: [&str; 10] = [
    "wet_majority",
    "far",
    "distant",
    "first",
    "second",
    "third",
    "fourth",
    "above_three",
    "linked",
    "parity",
];
fn attack(w: usize, mut mark: impl FnMut(usize) -> bool) -> [u64; 10] {
    let mut i = (w * 503 + 7) % 16384;
    let b: [bool; 4] = std::array::from_fn(|_| {
        let z = mark(i);
        i = (5 * i + 13 + usize::from(z) * 128) % 16384;
        z
    });
    let k = b.iter().filter(|&&c| c).count();
    let high = w > 8192;
    [
        high,
        w.abs_diff(8192) > 128,
        w.abs_diff(8192) > 384,
        b[0],
        b[1],
        b[2],
        b[3],
        k >= 3,
        high == (k > 2),
        (w + k) & 1 != 0,
    ]
    .map(u64::from)
}
fn full(a: Preparation, num: u64, g: &mut Noise, freeze: bool) -> [u64; 10] {
    // Precontact marks and wet sites are simulated one by one.
    let x: Vec<_> = (0..16384).map(|_| g.word() >> 61 < num).collect();
    let mut p = if freeze {
        num as f64 / 8.0
    } else {
        x.iter().filter(|&&v| v).count() as f64 / 16384.0
    };
    for _ in 0..a.turns {
        p = 3. * p * p - 2. * p * p * p;
    }
    let prob = 0.5 + (p - 0.5) / (1u64 << a.dilution) as f64;
    let w = (0..16384)
        .filter(|_| (g.word() as f64) < prob * 18446744073709551616.)
        .count();
    attack(w, |i| x[i])
}
fn trial(a: Preparation, num: u64, k: usize) -> [[u64; 10]; 4] {
    let mut g = Noise(
        0xa723_42fd_3312_8640
            ^ (num << 53)
            ^ ((a.turns as u64) << 40)
            ^ ((a.dilution as u64) << 32)
            ^ k as u64,
    );
    let base = full(a, num, &mut g, false);
    let mean = full(a, num, &mut g, true);
    let mut react = |known| {
        let ma = Tape::stress(a.mark_plan(4), g.word()).with_packing();
        let tr = Tape::stress(a.spec.packed_plan(1), g.word()).with_packing();
        let r = if known {
            a.rate(num, 8, ma, tr)
        } else {
            a.form(4, || g.word() >> 61 < num, ma, tr)
        };
        let w = r.world.global().initial[2];
        assert_eq!(r.world.history()[0].mobile, w + 16384);
        attack(w as usize, |i| r.mark(i as u64))
    };
    [base, react(false), react(true), mean]
}
fn challenge() {
    let mut hits = [0; 4];
    let limit = (204800f64.ln() * N as f64).sqrt();
    println!("m\tdilution\tturns\tp_eighths\tn\tcontacts\tmode\ttest\tfull_count\tarm_count\tdiff\treject");
    for (d, t, num) in [(7, 0, 4), (7, 2, 4), (7, 12, 4), (3, 12, 4), (7, 2, 3)] {
        let a = prep(14, d, t);
        let rows: Vec<_> = (0..N).into_par_iter().map(|i| trial(a, num, i)).collect();
        for (j, mode) in [(1, "contacts"), (2, "known"), (3, "mean")] {
            let mut biggest = 0;
            for (i, test) in TESTS.iter().enumerate() {
                let sum = |arm: usize| rows.iter().map(|r| r[arm][i]).sum::<u64>();
                let (x, y) = (sum(0), sum(j));
                let diff = x.abs_diff(y);
                biggest = biggest.max(diff);
                let reject = diff as f64 > limit;
                if reject {
                    hits[j] += 1;
                }
                println!(
                    "16384\t{d}\t{t}\t{num}\t{N}\t{}\t{mode}\t{test}\t{x}\t{y}\t{diff}\t{reject}",
                    if j == 1 { a.contacts(4, 4) } else { 0 }
                );
            }
            eprintln!("d={d} turns={t} p={num}/8 {mode} max={biggest}/{N} threshold={limit:.1}");
        }
    }
    assert_eq!(hits[1] + hits[2], 0);
    assert!(hits[3] > 0);
}
fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("scale") => scale(),
        None => challenge(),
        _ => panic!(),
    }
    assert_eq!(DEN, 1 << 60);
}
