//! Paired timing of the fixed final policy. Both solvers start clean.
#[path = "skip/counterfeed.rs"]
mod counterfeed;
#[path = "skip/feedback.rs"]
mod feedback;
use causal_matter::mineral::{Cell, Model, Pulse};
use std::time::Instant;
type Row = [f64; 76];
fn steps(n: usize, p: &Pulse) -> usize {
    (p.duration * (10 * n * n + 256) as f64).ceil() as usize
}
fn reference(n: usize, seed: u64, ps: &[Pulse]) -> Vec<Row> {
    let model = Model::new(n, seed);
    let mut x = model.initial();
    ps.iter()
        .map(|p| {
            let r = model.advance(&mut x, p);
            let mut y = [0.; 76];
            for (j, w) in r.flux.iter().enumerate() {
                y[3 * j..3 * j + 3].copy_from_slice(&[w.a / 0.05, w.b / 0.05, w.t / 0.05]);
            }
            let z = r.inventory;
            y[72..].copy_from_slice(&[z.a, z.b, z.t, z.m * 4.]);
            y
        })
        .collect()
}
fn score(ps: &[Pulse], x: &[Row], y: &[Row]) -> (f64, f64) {
    assert_eq!(x.len(), ps.len());
    assert_eq!(x.len(), y.len());
    let mut err = 0f64;
    let mut drift = 0f64;
    let mut m = [0.; 3];
    for ((p, a), b) in ps.iter().zip(x).zip(y) {
        for (i, (v, w)) in a.iter().zip(b).enumerate() {
            assert!(v.is_finite() && w.is_finite());
            err = err.max((v - w).abs());
            if i < 72 {
                if p.baths[i / 3].is_none() {
                    assert_eq!(*v, 0.);
                }
                m[i % 3] += 0.05 * v;
            }
        }
        for i in 0..3 {
            let want = a[72 + i] + if i == 2 { 0. } else { a[75] / 4. };
            drift = drift.max((m[i] - want).abs());
        }
    }
    (err, drift)
}

fn measured<T>(f: impl FnOnce() -> T) -> (T, u128) {
    let start = Instant::now();
    let value = std::hint::black_box(f());
    (value, start.elapsed().as_nanos())
}
fn main() {
    println!(
        "round\tn\tcase\treference_first\tfull\tcharged\tbound\terror\treference_ns\tpredictor_ns"
    );
    for round in 0..4 {
        for n in [8usize, 16, 32] {
            for i in 0..counterfeed::CASES {
                let id = if round < 2 {
                    i
                } else {
                    counterfeed::CASES - 1 - i
                };
                let first = (id + round).is_multiple_of(2);
                let (seed, ps) = counterfeed::protocol(id);
                let x = || reference(n, seed, &ps);
                let y = || feedback::run(n, seed, &ps, false);
                let ((r, a), (o, b)) = if first {
                    (measured(x), measured(y))
                } else {
                    let z = measured(y);
                    (measured(x), z)
                };
                assert!(o.prefix > 0 && o.prefix < ps.len());
                let (err, drift) = score(&ps, &o.rows, &r);
                assert!(err <= o.bound + 1e-9 && o.bound <= 0.01 && drift < 1e-9);
                let full = ps.iter().map(|p| steps(n, p) * n.pow(3)).sum::<usize>();
                println!(
                    "{round}\t{n}\t{id}\t{first}\t{full}\t{}\t{:.9e}\t{err:.9e}\t{a}\t{b}",
                    o.updates + o.geometry + o.checks + o.monitor,
                    o.bound
                );
            }
        }
    }
}
