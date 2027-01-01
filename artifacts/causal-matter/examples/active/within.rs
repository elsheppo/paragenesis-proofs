//! Instrumented experiment. scripts/within.py builds with the locked policy.
use causal_matter::mineral::{Model, Pulse};
use movement::{moments, Movement};
use policy::{part, Mode};
use stage::steps;
use std::time::Instant;

type Interval = (usize, usize, usize);
struct Selected {
    meter: Movement,
    // Only the optional dense validator needs the run locations.
    regions: Vec<Interval>,
}
impl Selected {
    fn take(&mut self, idx: usize, t: usize, count: usize) {
        if let Some((j, _, end)) = self.regions.last_mut() {
            if *j == idx && *end == t {
                *end += count;
                return;
            }
        }
        self.regions.push((idx, t, t + count));
    }
}

// Entirely separate, after returning the estimate. Initial and final bath
// bits are carried across cuts. Shortening duration to make the library take
// exactly k steps can change the last bits of dt. See ACTIVITY.md.
fn check(n: usize, seed: u64, ps: &[Pulse], intervals: &[Interval]) -> Vec<f64> {
    let model = Model::new(n, seed);
    let mut cells = model.initial();
    let mut z = vec![0.; cells.len()];
    for (idx, p) in ps.iter().enumerate() {
        let mut q = *p;
        let k = steps(n, p);
        let dt = p.duration / k as f64;
        let mut t = 0;
        for &(j, start, end) in intervals {
            if j != idx {
                continue;
            }
            assert!(t <= start && start < end && end <= k);
            if start > t {
                part(&model, &mut cells, &mut q, start - t, dt, n);
            }
            let old = cells.clone();
            part(&model, &mut cells, &mut q, end - start, dt, n);
            for ((v, y), x) in z.iter_mut().zip(&cells).zip(&old) {
                *v += 4. * (y.m - x.m);
            }
            t = end;
        }
        if t < k {
            part(&model, &mut cells, &mut q, k - t, dt, n);
        }
    }
    z
}
fn main() {
    let mut args = std::env::args().skip(1).peekable();
    let predict = args.peek().is_some_and(|s| s == "--predict");
    let support = std::env::var_os("WITHIN_SUPPORT").is_some();
    let fields="n\tcase\tfull\tbase\textra\tselected\truns\tfailed\tuncertainty\tnet_min\tabsolute_min\tspread_min";
    let fields = if support {
        format!("{fields}\tabove_01_min\tabove_05_min")
    } else {
        fields.to_owned()
    };
    if predict {
        args.next();
        println!("{fields}\tus");
    } else {
        println!("{fields}\trms\ttrue_net\ttrue_absolute\ttrue_spread\tus");
    }
    for key in args {
        let (n, i) = key.split_once(':').unwrap();
        let n: usize = n.parse().unwrap();
        let i: usize = i.parse().unwrap();
        let (seed, p) = drives::protocol(i);
        let start = Instant::now();
        let mut receipt = Selected {
            meter: Movement::new(n),
            regions: vec![],
        };
        let mode = if std::env::var_os("WITHIN_FORCE_RECOVERY").is_some() {
            Mode::Reject
        } else {
            Mode::Protected
        };
        let result = policy::run(n, seed, &p, mode, &mut receipt);
        let pred = receipt.meter.finish(result.failed);
        let mut lower = [0.; 2];
        if support {
            for (bound, tau) in lower.iter_mut().zip([0.01, 0.05]) {
                *bound = movement::coverage(&receipt.meter.field, pred.uncertainty, tau);
                receipt.meter.extra += 10 * (n.pow(3) + 24 + 256);
            }
        }
        let us = start.elapsed().as_micros();
        let a = &receipt.meter;
        if result.failed {
            receipt.regions.clear()
        }
        assert_eq!(
            a.selected,
            receipt.regions.iter().map(|(_, s, t)| t - s).sum::<usize>()
        );
        let fields = format!(
            "{n}\t{i}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.10e}\t{:.10e}\t{:.10e}\t{:.10e}",
            result.full * n.pow(3),
            result.charge(n),
            a.extra,
            a.selected,
            a.runs,
            result.failed,
            pred.uncertainty,
            pred.net,
            pred.absolute,
            pred.spread
        );
        let fields = if support {
            format!("{fields}\t{:.10e}\t{:.10e}", lower[0], lower[1])
        } else {
            fields
        };
        assert!(a.selected <= result.skipped);
        if predict {
            println!("{fields}\t{us}");
            continue;
        }
        let actual = check(n, seed, &p, &receipt.regions);
        let rms = (actual
            .iter()
            .zip(&a.field)
            .map(|(x, y)| (x - y).powi(2))
            .sum::<f64>()
            / actual.len() as f64)
            .sqrt();
        if support {
            for (bound, tau) in lower.iter().zip([0.01, 0.05]) {
                let found = actual.iter().filter(|&&x| x > tau).count();
                assert!(*bound <= found as f64 / actual.len() as f64 + 1e-10);
            }
        }
        let measured = moments(&actual, 0.);
        assert!(rms <= pred.uncertainty + 1e-10);
        assert!(
            pred.net <= measured.net + 1e-10
                && pred.absolute <= measured.absolute + 1e-10
                && pred.spread <= measured.spread + 1e-10
        );
        println!(
            "{fields}\t{rms:.10e}\t{:.10e}\t{:.10e}\t{:.10e}\t{us}",
            measured.net, measured.absolute, measured.spread
        );
    }
}
