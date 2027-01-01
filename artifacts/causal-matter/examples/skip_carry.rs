//! Recheck the earlier preload schedules with an observed flux bound.
#[path = "skip/feedback.rs"]
mod feedback;
#[path = "skip/preload.rs"]
mod preload;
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
    println!("case\tseed\tn\tpulses\tstress\tpreloaded\tfast\trestart\tprefix_steps\tdegree\tattempted\tfull\tupdates\tgeometry\tchecks\tmonitor\tfaces\tcharged\tbound\terror\tbudget\tpeak_solid\tload_effect\ttracer_effect\tus_full\tus");
}
pub fn trial(n: usize, id: usize, seed: u64, ps: &[Pulse], stress: bool) {
    let start = Instant::now();
    let o = feedback::run(n, seed, ps, stress);
    let us = start.elapsed().as_micros();
    let start = Instant::now();
    let y = reference(n, seed, ps);
    let us_full = start.elapsed().as_micros();
    let full = ps.iter().map(|p| steps(n, p) * n.pow(3)).sum::<usize>();
    let (error, budget) = score(ps, &o.rows, &y);
    assert!(error <= o.bound + 1e-9 && o.bound <= 0.00999 && budget <= 1e-9);
    // Independently remove only the preloaded reagent. Keep tracer, geometry,
    // later drives and baths fixed. This comparison is solely a scoring cost.
    let mut no = ps.to_vec();
    for p in &mut no[..o.prefix] {
        for w in p.baths.iter_mut().flatten() {
            w.a = 0.;
            w.b = 0.;
        }
    }
    let z = reference(n, seed, &no);
    let mut solid = 0f64;
    let mut effect = 0f64;
    let mut tracer = 0f64;
    for (v, w) in y.iter().zip(z).skip(o.prefix) {
        solid = solid.max(v[75]);
        effect = effect.max((v[75] - w[75]).abs());
        for i in (2..72).step_by(3) {
            tracer = tracer.max((v[i] - w[i]).abs());
        }
    }
    println!("{id}\t{seed}\t{n}\t{}\t{stress}\t{}\t{}\t{}\t{}\t{}\t{:.6e}\t{full}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.9e}\t{error:.9e}\t{budget:.4e}\t{solid:.9e}\t{effect:.9e}\t{tracer:.9e}\t{us_full}\t{us}",ps.len(),o.prefix,o.accelerated,o.restart,o.regular,o.degree,o.attempted,o.updates,o.geometry,o.checks,o.monitor,o.faces,o.updates+o.geometry+o.checks+o.monitor,o.bound);
}

fn main() {
    header();
    for arg in std::env::args().skip(1) {
        let stress = arg.ends_with('+');
        let n = arg.trim_end_matches('+').parse().unwrap();
        for id in 0..preload::CASES {
            let (seed, ps) = preload::protocol(id);
            trial(n, id, seed, &ps, stress);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use causal_matter::mineral::Water;

    #[test]
    fn feedback_keeps_a_significant_record_of_the_first_bath() {
        let (seed, ps) = preload::protocol(2);
        let a = feedback::run(16, seed, &ps, false);
        assert_eq!(a.accelerated, 2);
        assert!(a.monitor > 0 && a.bound > 1e-7 && a.bound < 0.01 && !a.restart);
        let y = reference(16, seed, &ps);
        assert!(y[2][75] > 0.2);
        let (error, balance) = score(&ps, &a.rows, &y);
        assert!(error < a.bound && balance < 1e-11);
        assert_eq!(a.monitor, 16u64.pow(3) * steps(16, &ps[2]) as u64);
    }
    #[test]
    fn losing_the_bound_pays_the_whole_replay() {
        let (seed, ps) = preload::protocol(4);
        let a = feedback::run(16, seed, &ps, true);
        let cost = 16u64.pow(3) * ps.iter().map(|p| steps(16, p) as u64).sum::<u64>();
        assert!(
            a.restart && a.updates > cost && a.monitor > 0 && a.bound == 0. && a.accelerated == 0
        );
        let y = reference(16, seed, &ps);
        assert!(score(&ps, &a.rows, &y).0 < 1e-12);
    }
    #[test]
    fn single_reagent_and_multiple_bath_resets() {
        let make = |a, b, t, duration| Pulse {
            duration,
            baths: [Some(Water { a, b, t }); 24],
        };
        let ps = [
            make(1., 0., 0.4, 0.24),
            make(0.4, 0., 0., 0.001),
            make(0.6, 0., 0.1, 0.08),
        ];
        let a = feedback::run(16, 17, &ps, false);
        assert!(a.accelerated > 0 && a.monitor == 0 && !a.restart);
        let (err, mass) = score(&ps, &a.rows, &reference(16, 17, &ps));
        assert!(err < a.bound && mass < 1e-10);
        let both = [make(0.9, 0.9, 0., 0.03)];
        let b = feedback::run(16, 17, &both, false);
        assert!(b.accelerated == 0 && b.bound == 0.);
    }
    #[test]
    fn short_reacting_tail_stress() {
        let mut s = 39u64;
        let mut draw = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        for seed in 0..16 {
            let ps: Vec<_> = (0..3)
                .map(|i| Pulse {
                    duration: if i == 0 { 0.4 } else { 0.006 + 0.02 * draw() },
                    baths: std::array::from_fn(|_| {
                        (draw() < 0.7).then(|| Water {
                            a: if i == 0 { 0. } else { draw() },
                            b: draw(),
                            t: draw(),
                        })
                    }),
                })
                .collect();
            let a = feedback::run(8, seed, &ps, true);
            let (err, mass) = score(&ps, &a.rows, &reference(8, seed, &ps));
            assert!(err <= a.bound + 1e-10 && mass < 1e-10);
            assert!(a.accelerated == 1 || a.restart);
        }
    }
}
