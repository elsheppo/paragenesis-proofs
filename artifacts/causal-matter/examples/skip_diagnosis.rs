//! Failure analysis. All decisions are locked. No additional candidates are fitted.
#[path = "skip/forecast.rs"]
mod forecast;
#[expect(clippy::field_reassign_with_default, reason = "sealed source bytes")]
#[path = "skip/onset.rs"]
mod onset;
use causal_matter::mineral::{Cell, Model, Pulse};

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

// Starting with m=0, a pulse series using only one reactant has ab=m=0
// forever. Two such runs therefore reproduce ALL passive fluxes exactly.
fn passive(n: usize, seed: u64, ps: &[Pulse]) -> Vec<Row> {
    let mut out = vec![[0.; 76]; ps.len()];
    for keep in 0..2 {
        let mut qs = ps.to_vec();
        for p in &mut qs {
            for w in p.baths.iter_mut().flatten() {
                if keep == 0 {
                    w.b = 0.;
                } else {
                    w.a = 0.;
                    w.t = 0.;
                }
            }
        }
        for (x, y) in out.iter_mut().zip(reference(n, seed, &qs)) {
            for i in 0..76 {
                x[i] += y[i];
            }
        }
    }
    out
}
fn main() {
    println!("case\tn\tpulses\tpeak_m4\tpassive_error\tpassive_bath\tpassive_tracer_bath\tcoarse_error\tfull\tcoarse\tprobes\tfinal_skipped\tfinal_steps\tforecast_updates\tforecast_charged\tbound\terror\tbudget");
    for a in std::env::args().skip(1) {
        let n: usize = a.parse().unwrap();
        assert!(n >= 8 && n.is_multiple_of(4));
        for id in 0..onset::CASES {
            let (seed, ps) = onset::protocol(id);
            let pred = forecast::run(n, seed, &ps);
            let reference_rows = reference(n, seed, &ps);
            let inert = passive(n, seed, &ps);
            let lower = reference(n / 2, seed, &ps);
            let (forecast_error, drift) = score(&ps, &pred.rows, &reference_rows);
            let (passive_error, passive_balance) = score(&ps, &inert, &reference_rows);
            let (coarse_error, coarse_balance) = score(&ps, &lower, &reference_rows);
            assert!(forecast_error <= pred.bound + 1e-9 && pred.bound < 0.01);
            let budget = drift.max(passive_balance).max(coarse_balance);
            assert!(budget < 1e-9);
            let peak = reference_rows.iter().map(|r| r[75]).fold(0., f64::max);
            assert!(passive_error >= peak && inert.iter().all(|row| row[75] == 0.));
            let mut bath = 0f64;
            let mut dye = 0f64;
            for (r, h) in reference_rows.iter().zip(inert) {
                for j in 0..72 {
                    let d = (r[j] - h[j]).abs();
                    bath = bath.max(d);
                    if j % 3 == 2 {
                        dye = dye.max(d);
                    }
                }
            }
            let work = |s: usize| ps.iter().map(|p| s.pow(3) * steps(s, p)).sum::<usize>();
            println!("{id}\t{n}\t{}\t{peak:.8e}\t{passive_error:.8e}\t{bath:.8e}\t{dye:.8e}\t{coarse_error:.8e}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.8e}\t{forecast_error:.8e}\t{budget:.8e}",ps.len(),work(n),work(n/2),pred.probes,pred.skipped,steps(n,ps.last().unwrap()),pred.updates,pred.updates+pred.checks+pred.geometry,pred.bound);
        }
    }
}
