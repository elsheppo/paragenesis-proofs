//! Compare pre-formation decisions to the independently frozen dense reference.
#[path = "skip_ref/drives.rs"]
mod drives;
#[path = "skip/engine.rs"]
mod engine;
#[path = "skip/stress.rs"]
mod stress;
use causal_matter::mineral::{Model, Pulse};
use engine::{predict, steps, Row};
use std::time::Instant;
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
pub fn header() {
    println!("case\tseed\tn\tpulses\tmethod\tfull\tupdates\tgeometry\tchecks\tfaces\tcharged\tbound\terror\tbudget\tus_full\tus");
}
pub fn trial(n: usize, case: usize, seed: u64, ps: &[Pulse], method: &str) {
    let start = Instant::now();
    let o = predict(n, seed, ps, method);
    let us = start.elapsed().as_micros();
    let start = Instant::now();
    let r = reference(n, seed, ps);
    let us_ref = start.elapsed().as_micros();
    let (err, budget) = score(ps, &o.rows, &r);
    assert!(
        o.bound <= 0.01 && err <= o.bound + 1e-9 && budget < 1e-9,
        "n={n} case={case} error={err} bound={} drift={budget}",
        o.bound
    );
    let full = ps.iter().map(|p| steps(n, p) * n.pow(3)).sum::<usize>();
    println!("{case}\t{seed}\t{n}\t{}\t{}\t{full}\t{}\t{}\t{}\t{}\t{}\t{:.8e}\t{err:.8e}\t{budget:.3e}\t{us_ref}\t{us}",ps.len(),o.method,o.updates,o.geometry,o.tests,o.bath_faces,o.charged(),o.bound)
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let method = &args[1];
    if method == "--supply" {
        stress::scaling();
        return;
    }
    if method == "--moving" {
        stress::moving();
        return;
    }
    if method == "--drive" || method == "--predict" {
        let n = args[2].parse().unwrap();
        let case = args[3].parse().unwrap();
        let seed = 17;
        let ps = drives::protocol(case);
        if method == "--drive" {
            println!("{n} {seed} {}", ps.len());
            for p in ps {
                println!("{}", p.duration);
                for w in p.baths {
                    if let Some(w) = w {
                        println!("{} {} {}", w.a, w.b, w.t);
                    } else {
                        println!("-1 -1 -1");
                    }
                }
            }
        } else {
            let o = predict(n, seed, &ps, "auto");
            println!(
                "{} {} {} {} {} {} {:.10e}",
                o.method,
                o.updates,
                o.geometry,
                o.tests,
                o.bath_faces,
                o.charged(),
                o.bound
            );
            for y in o.rows {
                println!("{}", y.map(|z| z.to_string()).join("\t"));
            }
        }
        return;
    }
    header();
    for a in &args[2..] {
        let n = a.parse::<usize>().unwrap();
        for case in 0..drives::CASES {
            trial(n, case, 17, &drives::protocol(case), method);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn reference_equivalence() {
        for i in 0..drives::CASES {
            let ps = drives::protocol(i);
            for m in ["exact", "front", "auto"] {
                trial(8, i, 17, &ps, m);
            }
        }
    }
    #[test]
    fn malformed() {
        for v in [-1., 1.00000001, f64::NAN, f64::INFINITY] {
            let mut p = drives::protocol(0);
            p[0].baths[0].as_mut().unwrap().a = v;
            assert!(std::panic::catch_unwind(|| predict(8, 1, &p, "auto")).is_err());
        }
    }
}
