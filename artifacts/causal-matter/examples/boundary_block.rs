//! A lower bound on any admissible proposal and an attack with an exact endpoint.
//! All coordinates and norms here use the original per-cell and per-bath volumes.
#[path = "active/signed.rs"]
mod signed;
#[allow(dead_code)]
#[path = "active/stage.rs"]
mod stage;
#[path = "active/tight.rs"]
mod tight;

use causal_matter::mineral::{Model, Pulse, Water};
use signed::*;
use stage::*;
fn trial(n: usize, time: f64, seed: u64, feed: f64, joint: bool) {
    let p = Pulse {
        duration: time,
        baths: std::array::from_fn(|j| {
            if j >= 4 {
                return None;
            }
            Some(Water {
                a: feed,
                b: 0.89 + 0.03 * j as f64,
                t: 0.36,
            })
        }),
    };
    let model = Model::new(n, seed);
    let mut cells = model.initial();
    let mut grid = Domain::new(n, seed);
    let mut x = filled(n);
    install(&mut x, &p);
    let k = steps(n, &p);
    let dt = time / k as f64;
    let mut f0 = filled(n);
    grid.eval(&x, &p, dt, &mut f0);
    let r = model.advance(&mut cells, &p);
    let mut y = filled(n);
    for (a, c) in y.iter_mut().zip(cells) {
        *a = [c.a, c.b, c.t, c.m];
    }
    install(
        &mut y,
        &Pulse {
            duration: time,
            baths: r.spent,
        },
    );
    let mut f1 = filled(n);
    grid.eval(&y, &p, dt, &mut f1);
    let changed = observe(&y, &p);
    let mut tube = TubeWork::new(n);
    let mut test = |target: &[V]| {
        let mut v = Tube::default();
        tube.reset();
        tube.measure(&mut grid, &p, dt, &x, &f0, target, k, &mut v, 2., 0.0022);
        v
    };
    let (real, stay) = if joint {
        let mut w = tight::TubeWork::new(n);
        let mut measure = |target: &[V]| {
            w.reset();
            let mut estimate = tight::Tube::default();
            w.measure(
                &mut grid,
                &p,
                dt,
                &x,
                &f0,
                target,
                k,
                &mut estimate,
                2.,
                0.0022,
            );
            estimate.e
        };
        (measure(&y), measure(&x))
    } else {
        (test(&y).e, test(&x).e)
    };
    let mut endpoint = 0.;
    let mut start = 0.;
    let mut finish = 0.;
    let mut any = 0.;
    // The signed test can cancel the reaction in A+mineral. Reserve
    // room for the mineral endpoint and the two reaction increments.
    let cutoff = if joint { 1.274 + 34. * time } else { 1.024 };
    let ratio = if joint { (2f64 / 3.).sqrt() } else { 1. };
    let kk = k as f64;
    let avg = 8. / 15. * (1. - kk.powi(-4));
    let mult = (5. * time * avg).sqrt();
    for z in 1..n - 1 {
        for v in 1..n - 1 {
            let i = n * (v + z * n);
            let j = i + 1;
            let harmonic = |c: &[V]| {
                let a = model.diffusivity(i, c[i][3]);
                let b = model.diffusivity(j, c[j][3]);
                2. * a * b / (a + b)
            };
            let h0 = harmonic(&x);
            let h1 = harmonic(&y);
            let df = f0[i][0] - f0[j][0];
            let end = f1[i][0] - f1[j][0];
            let bend = 0.5 * kk * (df - end);
            let load = h0 * bend - (h1 - h0) * (y[i][0] - y[j][0]);
            start += df * df;
            finish += end * end;
            endpoint += load * load / h0;
            any += h0 * (kk * df.abs() - cutoff).max(0.).powi(2);
        }
    }
    let n1 = n as f64;
    let bound = mult * (endpoint / (32. * n1)).sqrt();
    let all = if k > 1 {
        let u = 1. - 1. / kk;
        (any / (32. * n1)).sqrt() / u * mult.min(4. * u * ratio / n1)
    } else {
        0.
    };
    for q in [real, stay] {
        assert!(!q.is_nan() && q + 2e-12 >= all);
    }
    assert!(real + 2e-12 >= bound);
    println!(
        "{n}\t{feed}\t{time}\t{k}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}\t{:.8e}",
        changed[75],
        (start / n1).sqrt(),
        (finish / n1).sqrt(),
        all,
        bound,
        real,
        stay
    )
}
fn main() {
    println!("n\tfeed\ttime\tsteps\toccupancy\tstart_grad\tend_grad\tany_endpoint_floor\texact_endpoint_floor\tmonitor\tstationary");
    for n in [8, 12, 16, 24, 32, 40] {
        for time in [0.01, 0.05] {
            trial(
                n,
                time,
                518901,
                0.95,
                std::env::args().any(|s| s == "--joint"),
            )
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn no_floor_exceeds_the_monitored_bound() {
        for n in [4, 6, 8, 12] {
            for seed in [0, 16, 9991] {
                for t in [0.00001, 0.006, 0.07] {
                    trial(n, t, seed, 0.88, false);
                    trial(n, t, seed, 0.88, true);
                }
            }
        }
    }
}
