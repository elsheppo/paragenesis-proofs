//! Public robustness checks on both sides of the decision boundaries.
use super::{header, predict, reference, score, steps, trial, Pulse};
use causal_matter::mineral::{Model, Water};
pub fn experiment(which: usize) -> Vec<Pulse> {
    let mut ps = Vec::new();
    for k in 0..4 {
        let mut p = Pulse {
            duration: if which == 0 { 0.00049 } else { 0.0025 },
            ..Pulse::default()
        };
        if which == 0 {
            p.baths[0] = Some(Water {
                a: 1.,
                b: 1.,
                t: 1.,
            });
        } else {
            let ports = [0, 8, 16];
            p.baths[ports[k % 3]] = Some(Water {
                a: 1.,
                b: 0.1,
                t: 1.,
            });
            p.baths[ports[(k + 1) % 3]] = Some(Water {
                a: 0.1,
                b: 1.,
                t: 0.,
            });
        }
        ps.push(p);
    }
    if which == 0 {
        ps.push(Pulse {
            duration: 0.24,
            ..Pulse::default()
        });
    }
    ps
}
pub fn scaling() {
    let ps = experiment(0);
    println!("n\tfull\tsolver\tcells\tchecks\tbound\terror\tpeak_solid\tmax_flux\tbudget");
    for n in [8usize, 16, 32, 1000, 10000] {
        let full = ps.iter().map(|p| steps(n, p) as u128).sum::<u128>() * n.pow(3) as u128;
        let o = predict(n, 17, &ps, "auto");
        assert_eq!(o.method, "supply");
        assert_eq!((o.geometry, o.updates), (0, 0));
        print!(
            "{n}\t{full}\t{}\t{}\t{}\t{:.9}",
            o.method, o.geometry, o.tests, o.bound
        );
        if n <= 32 {
            let truth = reference(n, 17, &ps);
            let (error, drift) = score(&ps, &o.rows, &truth);
            assert!(error <= o.bound + 1e-10 && drift < 1e-12);
            let flux = truth.iter().map(|q| q[0]).fold(0., f64::max);
            let model = Model::new(n, 17);
            let mut x = model.initial();
            for p in &ps[..4] {
                model.advance(&mut x, p);
            }
            let peak = x.iter().map(|c| 4. * c.m).fold(0., f64::max);
            println!("\t{error:.9}\t{peak:.9}\t{flux:.9}\t{drift:.4e}");
        } else {
            println!("\tNA\tNA\tNA\tNA");
        }
    }
}
pub fn moving() {
    header();
    for n in [8, 16, 32, 64] {
        for m in ["exact", "auto"] {
            trial(n, 1, 17, &experiment(1), m);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn no_grid_and_nearby_failure() {
        let mut ps = experiment(0);
        let a = predict(10000, u64::MAX, &ps, "auto");
        assert_eq!(a.method, "supply");
        assert_eq!(a.geometry, 0);
        assert_eq!(a.rows, predict(10000, 0, &ps, "auto").rows);
        ps[0].duration = 0.001;
        assert_ne!(predict(32, u64::MAX, &ps, "auto").method, "supply");
    }
    #[test]
    fn closed_split_respects_step_count_near_rounded_integer() {
        let n = 28;
        let mut ps = vec![
            Pulse {
                duration: 1. / 8096.,
                baths: [Some(Water {
                    a: 1.,
                    b: 0.02,
                    t: 0.
                }); 24],
            };
            900
        ];
        ps.push(Pulse {
            duration: 1e-10,
            baths: [Some(Water {
                a: 1.,
                b: 1.,
                t: 0.,
            }); 24],
        });
        ps.push(Pulse {
            duration: 357. / 8096.,
            ..Pulse::default()
        });
        let o = predict(n, 17, &ps, "auto");
        assert_eq!(o.updates, (n.pow(3) * (901 + 357)) as u64);
        let (err, balance) = score(&ps, &o.rows, &reference(n, 17, &ps));
        assert!(err < 1e-10 && balance < 1e-10);
    }
    #[test]
    fn schedule_stress() {
        let mut key = 0x5deece66du64;
        let mut next = || {
            key = key.wrapping_mul(6364136223846793005).wrapping_add(1);
            key >> 33
        };
        for trial_id in 0..80 {
            let n = 4 + 2 * (next() % 6) as usize;
            let seed = next();
            let mut ps = Vec::new();
            for _ in 0..1 + next() % 4 {
                let mut p = Pulse {
                    duration: [0.0001, 0.00049, 0.001, 0.002, 0.012][next() as usize % 5],
                    ..Pulse::default()
                };
                for _ in 0..1 + next() % 6 {
                    let port = next() as usize % 24;
                    let mut pick = || [0., 0.149, 0.15, 0.151, 0.6, 1.][next() as usize % 6];
                    p.baths[port] = Some(Water {
                        a: pick(),
                        b: pick(),
                        t: pick(),
                    });
                }
                ps.push(p);
            }
            let r = reference(n, seed, &ps);
            for method in ["front", "auto", "exact"] {
                let a = predict(n, seed, &ps, method);
                let (err, balance) = score(&ps, &a.rows, &r);
                assert!(
                    balance < 1e-10 && err <= a.bound + 1e-10 && a.bound <= 0.01,
                    "{trial_id} {method} {err}"
                );
            }
        }
    }
}
