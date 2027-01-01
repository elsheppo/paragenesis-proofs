//! Score first preparation under later deposition with the original reference.
#[path = "skip/preparation.rs"]
mod preparation;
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
    println!("case\tseed\tn\tpulses\tguard\tpreloaded\tfast\trestart\tprefix_steps\tdegree\tlog10_gain\tfull\tupdates\tgeometry\tchecks\tfaces\tcharged\tbound\terror\tbudget\tpeak_solid\tload_effect\ttracer_effect\tus_full\tus");
}
pub fn trial(n: usize, id: usize, seed: u64, ps: &[Pulse], guard: bool) {
    let start = Instant::now();
    let o = preparation::run(n, seed, ps, guard);
    let us = start.elapsed().as_micros();
    let start = Instant::now();
    let y = reference(n, seed, ps);
    let us_full = start.elapsed().as_micros();
    let full = ps.iter().map(|p| steps(n, p) * n.pow(3)).sum::<usize>();
    let (error, budget) = score(ps, &o.rows, &y);
    assert!(error <= o.bound + 1e-9 && o.bound <= 0.00401 && budget <= 1e-9);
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
    println!("{id}\t{seed}\t{n}\t{}\t{guard}\t{}\t{}\t{}\t{}\t{}\t{:.6e}\t{full}\t{}\t{}\t{}\t{}\t{}\t{:.9e}\t{error:.9e}\t{budget:.4e}\t{solid:.9e}\t{effect:.9e}\t{tracer:.9e}\t{us_full}\t{us}",ps.len(),o.prefix,o.accelerated,o.restart,o.regular,o.degree,o.log10_gain,o.updates,o.geometry,o.checks,o.faces,o.updates+o.geometry+o.checks,o.bound);
}
fn control(id: usize) -> (u64, Vec<Pulse>) {
    use causal_matter::mineral::Water;
    let p = |t: f64, a: f64, b: f64| Pulse {
        duration: t,
        baths: std::array::from_fn(|i| {
            Some(Water {
                a,
                b,
                t: if i % 4 == 0 { 0.9 } else { 0. },
            })
        }),
    };
    let preload = p(0.24, 1., 0.);
    let feed = |t| p(t, 0., 1.);
    let ps = match id {
        0 => vec![preload, feed(0.012)],
        1 => vec![preload, feed(0.06)],
        2 => vec![preload, feed(0.04), p(0.04, 0., 0.)],
        3 => vec![preload, p(0.21, 1., 0.), feed(0.09), Pulse::default()],
        4 => vec![p(0.09, 0.71, 0.5), feed(0.06)],
        5 => vec![p(0.15, 0., 1.), p(0.1, 0., 1.), p(0.009, 1., 0.)],
        _ => panic!(),
    };
    (17, ps)
}
fn main() {
    header();
    for a in std::env::args().skip(1) {
        let n = a.parse().unwrap();
        for id in 0..6 {
            let (seed, ps) = control(id);
            trial(n, id, seed, &ps, false);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn early_growth_and_strict_gate() {
        let (seed, ps) = control(0);
        let n = 16;
        let o = preparation::run(n, seed, &ps, true);
        let y = reference(n, seed, &ps);
        assert_eq!(o.accelerated, 1);
        assert!(o.log10_gain < 7.7 && y[1][75] > 0.01);
        let (err, drift) = score(&ps, &o.rows, &y);
        assert!(err < o.bound && drift < 1e-11);
    }
    #[test]
    fn growth_in_first_pulse_rules_out_a_prefix() {
        let (seed, ps) = control(4);
        let o = preparation::run(8, seed, &ps, false);
        assert_eq!((o.prefix, o.accelerated), (0, 0));
        assert!(!o.restart);
    }
    #[test]
    fn paid_sweeps_match_the_prediction() {
        let (seed, ps) = control(5);
        let o = preparation::run(16, seed, &ps, false);
        assert_eq!(o.accelerated, 2);
        let expected = 1 + o.degree + steps(16, &ps[2]);
        assert_eq!(o.updates, 16u64.pow(3) * expected as u64);
        assert_eq!(o.regular, steps(16, &ps[0]) + steps(16, &ps[1]));
    }
}
