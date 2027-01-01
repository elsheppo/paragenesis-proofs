//! Prospectively skip a nonlinear suffix with every attempt included.
#[path = "skip_ref/drives.rs"]
mod drives;
#[path = "skip/forecast.rs"]
mod forecast;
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

pub fn header() {
    println!("case\tseed\tn\tpulses\tprobes\tfull\tupdates\tgeometry\tchecks\tfaces\tcharged\tbound\terror\tbudget\tstep_skip\tfinal_steps\tpeak_solid\tus_full\tus");
}
pub fn trial(n: usize, id: usize, seed: u64, ps: &[Pulse]) {
    let start = Instant::now();
    let o = forecast::run(n, seed, ps);
    let us = start.elapsed().as_micros();
    let start = Instant::now();
    let r = reference(n, seed, ps);
    let us_full = start.elapsed().as_micros();
    let (err, drift) = score(ps, &o.rows, &r);
    assert!(
        o.bound <= 0.01 && err <= o.bound + 1e-9 && drift < 1e-9,
        "{n} {id} {} {err} {drift}",
        o.bound
    );
    let full = ps.iter().map(|p| steps(n, p) * n.pow(3)).sum::<usize>();
    let peak = r.iter().map(|a| a[75]).fold(0., f64::max);
    println!("{id}\t{seed}\t{n}\t{}\t{}\t{full}\t{}\t{}\t{}\t{}\t{}\t{:.8e}\t{err:.8e}\t{drift:.3e}\t{}\t{}\t{peak:.8e}\t{us_full}\t{us}",ps.len(),o.probes,o.updates,o.geometry,o.checks,o.faces,o.updates+o.geometry+o.checks,o.bound,o.skipped,steps(n,ps.last().unwrap()));
}
fn main() {
    header();
    for arg in std::env::args().skip(1) {
        let n = arg.parse().unwrap();
        for id in 0..drives::CASES {
            trial(n, id, 17, &drives::protocol(id));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use causal_matter::mineral::Water;
    #[test]
    fn withheld_time_is_charged_only_when_certified() {
        for id in 3..=7 {
            let ps = drives::protocol(id);
            let n = 16;
            let a = forecast::run(n, 17, &ps);
            let full = ps.iter().map(|p| steps(n, p) * n.pow(3)).sum::<usize>();
            assert_eq!(
                a.updates as usize,
                full + (2 * a.probes) * n.pow(3) - a.skipped * n.pow(3)
            );
            assert!(a.skipped > 0 && a.bound > 0.);
            if id == 7 {
                assert!(a.probes >= 2);
            }
            let (err, drift) = score(&ps, &a.rows, &reference(n, 17, &ps));
            assert!(err <= a.bound + 1e-10 && drift < 1e-11);
        }
    }
    #[test]
    fn switched_nonuniform_guards() {
        let mut key = 1337u64;
        let mut draw = || {
            key = key.wrapping_mul(6364136223846793005).wrapping_add(1);
            key >> 32
        };
        let mut probes = 0;
        let mut skipped = 0;
        let mut failed = 0;
        for _ in 0..48 {
            let n = 8 + 2 * (draw() % 4) as usize;
            let seed = draw();
            let mut ps = vec![];
            for _ in 0..1 + draw() % 4 {
                let mut feed = || [0., 0.002, 0.12, 0.151, 0.9, 1.][(draw() % 6) as usize];
                let p = Pulse {
                    duration: 0.13,
                    baths: std::array::from_fn(|_| {
                        if feed() < 0.01 {
                            None
                        } else {
                            Some(Water {
                                a: feed(),
                                b: feed(),
                                t: feed(),
                            })
                        }
                    }),
                };
                ps.push(p);
            }
            let a = forecast::run(n, seed, &ps);
            let (err, drift) = score(&ps, &a.rows, &reference(n, seed, &ps));
            assert!(a.bound <= 0.01 && err <= a.bound + 1e-9 && drift < 1e-11);
            probes += a.probes;
            skipped += a.skipped;
            failed += a.probes - usize::from(a.skipped > 0);
        }
        assert!(probes > 0 && skipped > 0);
        println!("guard probes {probes}, declines {failed}, skipped {skipped}");
    }
    #[test]
    fn reject_invalid_duration_before_splitting() {
        for duration in [f64::NAN, 0., 1.0005] {
            let pulse = Pulse {
                duration,
                ..Pulse::default()
            };
            assert!(std::panic::catch_unwind(|| forecast::run(12, 0, &[pulse])).is_err());
        }
    }
}
