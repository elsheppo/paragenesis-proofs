//! Independent spatial convergence, singular controls, and charged reads.
//! cargo +1.95.0 run --release --offline --locked --example residence -- mesh
mod residence_reference;
use causal_matter::{
    certificate::Range as R,
    network::{exchange::residence::*, NO_EVENT, TICKS},
};
use residence_reference as direct;
use std::time::Instant;
fn continuous(n: usize, x: &[f64], g: [f64; 2], mode: Motion) -> Record {
    let vals: Vec<_> = x.iter().map(|&v| R { lo: v, hi: v }).collect();
    let a = enclose(n, &vals, g, mode).unwrap();
    let b = a.balances.unwrap();
    for r in b {
        let t = r.total();
        assert!(t.lo <= b[0].total().hi && t.hi >= b[0].total().lo && t.width() < t.hi * 1e-8);
    }
    a
}
fn side(n: usize, y: &Record) -> Vec<usize> {
    let mut v = vec![NO_EVENT; 2 * n.pow(3)];
    let mut j = 0;
    for r in 0..=3 * (n - 1) {
        for a in 0..2 {
            for z in 0..n {
                for w in 0..n {
                    if z + w <= r && r - z - w < n {
                        let i = r - z - w + n * (w + n * (z + n * a));
                        for t in 1..=TICKS {
                            let h = y.heights[j][t];
                            if h.hi == 0. {
                                v[i] = t;
                                break;
                            }
                            assert!(h.lo > 0.);
                        }
                        j += 1;
                    }
                }
            }
        }
    }
    assert_eq!(j, v.len());
    v
}
fn curves(a: &Record, b: &direct::Truth) -> f64 {
    let mut err: f64 = 0.;
    for t in 1..=TICKS {
        for (u, v) in [
            (a.prediction.mass[t], b.mass[t]),
            (a.prediction.gate_mass[0][t], b.gate_mass[0][t]),
            (a.prediction.gate_mass[1][t], b.gate_mass[1][t]),
        ] {
            err = err.max((u.mid() - v).abs());
        }
    }
    err
}
#[derive(Default)]
struct Stats {
    trials: usize,
    gate: usize,
    side: usize,
    err: f64,
    sweep: f64,
    drift: f64,
    residual: f64,
    updates: usize,
    direct_work: usize,
}
impl Stats {
    fn check(&mut self, n: usize, m: usize, a: &Record, b: &direct::Truth) {
        self.trials += 1;
        self.gate += usize::from(a.prediction.gates != b.gates);
        self.side += usize::from(side(n, a) != b.closed);
        self.err = self.err.max(curves(a, b));
        self.sweep = self
            .sweep
            .max((a.balances.unwrap()[TICKS].swept_liquid.mid() - b.swept_liquid).abs());
        self.drift = self.drift.max(b.max_relative_drift);
        self.residual = self.residual.max(b.max_residual);
        self.updates += a.updates;
        self.direct_work += 2 * n.pow(3) * (m + 1);
    }
    fn report(self, mode: &str, m: usize) {
        println!(
            "{mode}\t{m}\t{}\t{}\t{}\t{:.9e}\t{:.9e}\t{:.3e}\t{:.3e}\t{}\t{}",
            self.trials,
            self.gate,
            self.side,
            self.err,
            self.sweep,
            self.drift,
            self.residual,
            self.updates,
            self.direct_work
        );
        assert!(self.drift < 1e-11 && self.residual < 1e-9);
        if m >= 256 {
            assert_eq!(self.gate + self.side, 0);
            assert!(self.err < 1e-5);
        }
    }
}
fn mesh() {
    println!("group\tsegments\ttrials\tgate_disagreements\tside_disagreements\tmax_dose_error\tmax_swept_error\tmax_drift\tmax_residual\tanalytic_row_updates\tmesh_profile_vertices");
    for m in [8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096] {
        let x: Vec<_> = (0..16).map(|i| ((i * 13) % 16) as f64 / 16.).collect();
        let g = [0.375, 0.8125];
        let a = continuous(
            2,
            &x,
            g,
            Motion::Feedback {
                sigma: 4.,
                theta: 0.5,
                speed: 1.,
            },
        );
        let b = direct::solve(2, &x, g, 0.5, 1., 4., m);
        let mut bypass = Stats::default();
        bypass.check(2, m, &a, &b);
        assert_eq!(bypass.side, usize::from(m == 8));
        bypass.report("bypass", m);
        if m <= 512 {
            let mut survey = Stats::default();
            let mut fold = Stats::default();
            for n in [1usize, 2] {
                let x: Vec<_> = (0..2 * n.pow(3))
                    .map(|i| ((i * 13 + 7) % 32) as f64 / 32.)
                    .collect();
                for g in [[0.5, 0.875], [0.8125, 1.125], [16.; 2]] {
                    for theta in [0.5625, 0.8125] {
                        for speed in [0., 0.25, 1.] {
                            for sigma in [0.125, 1., 4.] {
                                let a = continuous(
                                    n,
                                    &x,
                                    g,
                                    Motion::Feedback {
                                        sigma,
                                        theta,
                                        speed,
                                    },
                                );
                                let b = direct::solve(n, &x, g, theta, speed, sigma, m);
                                survey.check(n, m, &a, &b);
                            }
                        }
                    }
                }
                let initial = [3.9866207217313985, 0.9683467913809755, 1.9722222222222223];
                for g in [[0.75; 2], [1.125; 2], [0.75, 1.125]] {
                    for residual in [0., 1. / 64., 0.25] {
                        for reset in [Reset::Keep, Reset::Satellite] {
                            let a = continuous(n, &x, g, Motion::Fold { residual, reset });
                            let solver = if reset == Reset::Keep {
                                direct::prescribed
                            } else {
                                direct::prescribed_reset
                            };
                            let b = solver(n, &x, g, fold::SIGMA, m, initial, residual);
                            fold.check(n, m, &a, &b);
                        }
                    }
                }
            }
            survey.report("feedback", m);
            fold.report("fold", m);
        }
    }
}
fn prices() {
    println!("n\tprotocol\tL\tresidual_or_sigma\treads\tnecessary\tpasses\tradius\tg1\tg2\twidth\tupdates\tus");
    for n in [1, 4, 32, 1 << 20] {
        for l in [12, 20, 28, 36] {
            let w = 2f64.powi(-l);
            for (case, h, reset) in [
                ("early", 0.25, Reset::Keep),
                ("whole", 0.25, Reset::Keep),
                ("partial", 0.25, Reset::Satellite),
                ("shrinking", w.sqrt().sqrt(), Reset::Satellite),
                ("critical", w.sqrt(), Reset::Satellite),
                ("erased", 0.25, Reset::Both),
                ("closed", 0., Reset::Keep),
                ("feedback", 0., Reset::Keep),
                ("feedback", 1., Reset::Keep),
                ("feedback", 4., Reset::Keep),
            ] {
                let feedback = case == "feedback";
                let late = case != "early";
                let g = if feedback {
                    [0.5, 0.875]
                } else if late {
                    [1.125; 2]
                } else {
                    [0.75; 2]
                };
                let mode = if feedback {
                    Motion::Feedback {
                        sigma: h,
                        theta: 0.8125,
                        speed: 0.25,
                    }
                } else {
                    Motion::Fold { residual: h, reset }
                };
                let start = Instant::now();
                let a = predict(n, g, mode, w, |tip, d| {
                    feedback && (tip.iter().sum::<usize>() + d).is_multiple_of(2)
                });
                let time = start.elapsed().as_micros();
                let y = a.checked.expect("width");
                let lower = if feedback {
                    0
                } else {
                    fold::required(n, late, h, reset, w, a.radius)
                };
                assert!(lower <= a.bits && y.width() <= w);
                println!(
                    "{n}\t{case}\t{l}\t{h}\t{}\t{lower}\t{}\t{}\t{}\t{}\t{:.6e}\t{}\t{time}",
                    a.bits,
                    a.passes,
                    a.radius,
                    y.gates[0],
                    y.gates[1],
                    y.width(),
                    a.row_updates
                );
            }
        }
    }
}
fn singular() {
    println!("sigma\tG1_first\tg1\tg2\tB1\tB2\tB12\tswept_liquid");
    for d in [0, 1, 2, 3, 6, 9, 12, 16, 20, 24, 28, 32, 36] {
        let threshold = 389. / 792.;
        let sigma = if d == 0 { 0. } else { 2f64.powi(-d) };
        // Use the tie-compatible mask at zero. The proof decides equality.
        let a = continuous(
            1,
            &[1.; 2],
            [if d == 0 { threshold - 1e-10 } else { threshold }, 0.5],
            Motion::Feedback {
                sigma,
                theta: 0.,
                speed: 1.,
            },
        );
        let p = a.prediction;
        if d > 0 {
            assert!(p.gate_mass[0][1].hi < threshold.next_down());
        }
        println!(
            "{sigma:.12e}\t{:.15}\t{}\t{}\t{:.14}\t{:.14}\t{:.14}\t{:.9e}",
            p.gate_mass[0][1].mid(),
            p.gates[0],
            p.gates[1],
            p.mass[1].mid(),
            p.mass[2].mid(),
            p.mass[12].mid(),
            a.balances.unwrap()[12].swept_liquid.mid()
        )
    }
}
fn fold_signal() {
    println!(
        "reset\tresidual\tdigits\tB1_per_x2\tB2_per_x\tB2_per_x2\tB12_per_x\tpostseal_rate_per_x"
    );
    for reset in [Reset::Keep, Reset::Satellite, Reset::Both] {
        for residual in [0.25, 1. / 64., 0.] {
            for d in [2, 4, 6, 8, 10, 12] {
                let v = 2f64.powi(-d);
                let [a, b] = [0., v].map(|x| {
                    continuous(1, &[x; 2], [1.125; 2], Motion::Fold { residual, reset }).prediction
                });
                let delta = |j: usize| b.mass[j].mid() - a.mass[j].mid();
                println!(
                    "{reset:?}\t{residual}\t{d}\t{:.9e}\t{:.9e}\t{:.9e}\t{:.9e}\t{:.9e}",
                    delta(1) / v.powi(2),
                    delta(2) / v,
                    delta(2) / v.powi(2),
                    delta(12) / v,
                    (delta(3) - delta(2)) / v
                );
            }
        }
    }
}
fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("mesh") => mesh(),
        Some("prices") => prices(),
        Some("switch") => singular(),
        Some("signal") => fold_signal(),
        _ => panic!("mesh | prices | switch | signal"),
    }
}
