//! Evaluate a series of reactive exposures with bounded error in the mobility.
#[path = "skip_ref/drives.rs"]
mod drives;
#[path = "skip/jump.rs"]
mod jump;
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

use causal_matter::mineral::Water;
fn schedule(id: usize) -> Vec<Pulse> {
    let feed = |a: f64, b: f64, t: f64, duration: f64| Pulse {
        duration,
        baths: std::array::from_fn(|i| {
            Some(Water {
                a,
                b,
                t: if i < 4 { t } else { 0. },
            })
        }),
    };
    match id {
        0 => drives::protocol(4),
        1..=5 => {
            let x = [0., 0.18, 0.185, 0.19, 0.20, 0.22][id];
            vec![feed(x, x, 1., 0.06)]
        }
        6..=8 => {
            let mut ps = vec![feed(0.15, 0.15, 0., 0.06); 10];
            let z = [0.17, 0.18, 0.2][id - 6];
            ps.push(feed(z, z, 0.4, 0.002));
            ps
        }
        9 => {
            let mut ps = vec![feed(0.15, 0.15, 0., 0.06); 10];
            for k in 0..4 {
                ps.push(Pulse {
                    duration: 0.0006,
                    baths: std::array::from_fn(|p| {
                        Some(if (p + k) % 2 == 0 {
                            Water {
                                a: 0.18,
                                b: 0.164,
                                t: 0.1,
                            }
                        } else {
                            Water {
                                a: 0.164,
                                b: 0.18,
                                t: 0.,
                            }
                        })
                    }),
                });
            }
            ps
        }
        _ => panic!(),
    }
}
pub fn report(n: usize, id: usize, seed: u64, ps: &[Pulse], gpu: bool) {
    let start = Instant::now();
    let o = jump::run(n, seed, ps);
    let us = start.elapsed().as_micros();
    let start = Instant::now();
    let exact: Vec<Row> = if gpu {
        let (src, c) = if id == 0 {
            ("evidence/skip_gpu.tsv", 4)
        } else {
            ("evidence/skip_sweep.tsv", id)
        };
        std::fs::read_to_string(src)
            .unwrap()
            .lines()
            .skip(1)
            .filter_map(|r| {
                let f: Vec<_> = r.split_whitespace().collect();
                (f[0] == n.to_string() && f[1] == c.to_string())
                    .then(|| std::array::from_fn(|i| f[i + 3].parse().unwrap()))
            })
            .collect()
    } else {
        reference(n, seed, ps)
    };
    let us0 = if gpu { 0 } else { start.elapsed().as_micros() };
    let (err, balance) = score(ps, &o.rows, &exact);
    let full = ps.iter().map(|p| steps(n, p) * n.pow(3)).sum::<usize>();
    let peak = exact.last().unwrap()[75];
    assert!(
        err <= o.bound + 1e-9 && o.bound <= 0.01 && balance < 1e-9,
        "{n} {id} {} {err} {balance}",
        o.bound
    );
    println!("{id}\t{n}\t{}\t{}\t{}\t{}\t{full}\t{}\t{}\t{}\t{}\t{}\t{:.9e}\t{err:.9e}\t{balance:.4e}\t{:.9e}\t{peak:.9e}\t{:.9e}\t{:.9e}\t{:.9e}\t{us0}\t{us}",ps.len(),o.accepted,o.prefix,o.degree,o.updates,o.geometry,o.checks,o.faces,o.updates+o.geometry+o.checks,o.bound,4.*o.anchor_m,o.changes,o.transport,o.polynomial);
}
pub fn header() {
    println!("case\tn\tpulses\taccepted\tprefix\tdegree\tfull\tupdates\tgeometry\tchecks\tfaces\tcharged\tbound\terror\tbudget\tanchor_m4\tend_m4\tchemical\ttransport\tpolynomial\tus_full\tus");
}
fn control(n: usize, id: usize, gpu: bool) {
    report(n, id, 17, &schedule(id), gpu)
}
fn main() {
    assert_eq!(drives::CASES, 8);
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args[0] == "--drive" {
        let n: usize = args[1].parse().unwrap();
        let ps = schedule(args[2].parse().unwrap());
        println!("{n} 17 {}", ps.len());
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
        return;
    }
    header();
    let gpu = args[0] == "--gpu";
    for arg in &args[usize::from(gpu)..] {
        let mut pair = arg.split(':');
        let n = pair.next().unwrap().parse().unwrap();
        if gpu {
            control(n, pair.next().unwrap_or("0").parse().unwrap(), true)
        } else if let Some(s) = pair.next() {
            control(n, s.parse().unwrap(), false)
        } else {
            for id in 0..=9 {
                control(n, id, false);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn crossing_the_reaction_threshold() {
        let ps = schedule(9);
        let result = jump::run(16, 17, &ps);
        let expected = reference(16, 17, &ps);
        assert!(expected.last().unwrap()[75] > 1e-5);
        assert_eq!(result.prefix, 0);
        assert!(result.accepted && result.changes > 0. && result.rows.iter().all(|v| v[75] == 0.));
        let (error, balance) = score(&ps, &result.rows, &expected);
        assert!(error <= result.bound && result.bound < 0.01 && balance < 1e-10);
    }
    #[test]
    fn charge_all_rejections() {
        let ps = drives::protocol(5);
        let result = jump::run(12, 37, &ps);
        let dense = ps
            .iter()
            .map(|p| steps(12, p) * 12usize.pow(3))
            .sum::<usize>();
        assert!(!result.accepted && result.updates >= dense as u64);
        let (error, drift) = score(&ps, &result.rows, &reference(12, 37, &ps));
        assert!(error < 1e-11 && drift < 1e-11);
        let ps = schedule(5);
        let result = jump::run(16, 17, &ps);
        assert_eq!(result.updates as usize, steps(16, &ps[0]) * 4096);
        assert!(!result.accepted && result.checks > 4 * 4096);
    }
    #[test]
    fn switching_the_attached_reservoirs() {
        let mut key = 23u64;
        let mut choose = || {
            key = key.wrapping_mul(1442695040888963407).wrapping_add(1);
            key >> 32
        };
        let mut accepted = 0;
        for i in 0..40 {
            let n = 8 + 2 * (i % 3);
            let seed = choose();
            let mut ps = vec![];
            for k in 0..4 {
                let duration = if k < 3 {
                    0.05
                } else {
                    0.00012 * (i + 1) as f64
                };
                let baths = std::array::from_fn(|_| {
                    if choose() % 3 == 0 {
                        return None;
                    }
                    let a = if k < 3 {
                        0.145
                    } else {
                        [0.144, 0.151, 0.16, 0.22][choose() as usize % 4]
                    };
                    Some(Water {
                        a,
                        b: 0.149,
                        t: if k == 1 {
                            0.
                        } else {
                            (choose() % 5) as f64 / 4.
                        },
                    })
                });
                ps.push(Pulse { duration, baths });
            }
            let result = jump::run(n, seed, &ps);
            let (err, drift) = score(&ps, &result.rows, &reference(n, seed, &ps));
            assert!(drift < 1e-10 && err <= result.bound + 1e-10 && result.bound < 0.01);
            accepted += usize::from(result.accepted);
        }
        assert!(accepted > 0 && accepted < 40);
    }
}
