//! Dense first-pass measurements for the public drives in SKIP_REFERENCE.md.
#[path = "skip_ref/drives.rs"]
mod drives;
use causal_matter::mineral::{Cell, Model, Pulse, Report, Water, BATH_VOLUME, CAPACITY, PATCHES};
use drives::{protocol, CASES};

const SEED: u64 = 17;

fn steps(n: usize, pulse: &Pulse) -> usize {
    (pulse.duration * (10 * n * n + 256) as f64).ceil() as usize
}

// Align clocks without breaking an exposure into fresh baths.
fn common_steps(pulse: &Pulse) -> usize {
    let (mut a, mut b) = (steps(8, pulse), steps(16, pulse));
    let product = a * b;
    while b != 0 {
        (a, b) = (b, a % b);
    }
    product / a
}

fn solutes(w: Water) -> [f64; 3] {
    [w.a, w.b, w.t]
}

fn fields(c: Cell) -> [f64; 4] {
    [c.a, c.b, c.t, c.m]
}

struct Sample {
    n: usize,
    cells: Vec<Cell>,
    report: Report,
}

// Check two independent ledgers: sum changes cell by cell, and debit the
// initial minus spent bath concentration on every nonreflecting patch.
fn audit(before: &[Cell], pulse: &Pulse, end: &Sample) -> [f64; 8] {
    let mut delta = [0.0; 3];
    let (mut gain, mut loss, mut peak) = (0.0, 0.0, 0.0_f64);
    let volume = 1.0 / before.len() as f64;
    assert_eq!(before.len(), end.cells.len());
    for (u, v) in before.iter().zip(&end.cells) {
        assert!(fields(*v).iter().all(|x| x.is_finite() && *x >= 0.0));
        assert!(v.m <= CAPACITY && v.t <= 1.0 + 1e-12 && v.a <= 1.3 && v.b <= 1.3);
        let dm = v.m - u.m;
        gain += dm.max(0.0) * volume;
        loss += (-dm).max(0.0) * volume;
        peak = peak.max(v.m);
        delta[0] += (v.a - u.a + dm) * volume;
        delta[1] += (v.b - u.b + dm) * volume;
        delta[2] += (v.t - u.t) * volume;
    }
    let mut net = [0.0; 3];
    let mut bath_error = 0.0_f64;
    for p in 0..PATCHES {
        let flux = solutes(end.report.flux[p]);
        match (pulse.baths[p], end.report.spent[p]) {
            (None, None) => assert_eq!(flux, [0.0; 3]),
            (Some(fresh), Some(spent)) => {
                for k in 0..3 {
                    let debit = (solutes(fresh)[k] - solutes(spent)[k]) * BATH_VOLUME;
                    let error = (debit - flux[k]).abs();
                    assert!(error < 1e-12);
                    bath_error = bath_error.max(error);
                    net[k] += flux[k];
                }
            }
            _ => panic!("bath presence changed on patch {p}"),
        }
    }
    let mut balance = 0.0_f64;
    for k in 0..3 {
        let error = (delta[k] - net[k]).abs();
        assert!(error < 1e-12);
        balance = balance.max(error);
    }
    [
        net[0], net[1], net[2], balance, bath_error, gain, loss, peak,
    ]
}

fn compare(coarse: &Sample, fine: &Sample) -> [f64; 3] {
    let n = coarse.n;
    let k = fine.n / n;
    assert_eq!(fine.n, n * k);
    // Restrict fine fields conservatively, including tracer and solid.
    let mut restricted = vec![[0.0; 4]; n.pow(3)];
    for (i, c) in fine.cells.iter().enumerate() {
        let x = i % fine.n / k;
        let y = i / fine.n % fine.n / k;
        let z = i / fine.n.pow(2) / k;
        let target = &mut restricted[x + n * (y + n * z)];
        for (sum, value) in target.iter_mut().zip(fields(*c)) {
            *sum += value / k.pow(3) as f64;
        }
    }
    let mut field_l1 = 0.0;
    for (c, block) in coarse.cells.iter().zip(restricted) {
        for (a, b) in fields(*c).into_iter().zip(block) {
            field_l1 += (a - b).abs() / n.pow(3) as f64;
        }
    }
    let mut flux_peak = 0.0_f64;
    for (p, q) in coarse.report.flux.iter().zip(&fine.report.flux) {
        for (a, b) in solutes(*p).into_iter().zip(solutes(*q)) {
            flux_peak = flux_peak.max((a - b).abs() / BATH_VOLUME);
        }
    }
    let mineral = (coarse.report.inventory.m - fine.report.inventory.m).abs();
    [field_l1, flux_peak, mineral]
}

fn run(
    case: usize,
    n: usize,
    series: &str,
    schedule: fn(usize, &Pulse) -> usize,
    previous: Option<&[Sample]>,
) -> Vec<Sample> {
    let model = Model::new(n, SEED);
    let mut cells = model.initial();
    let mut history = Vec::new();
    let mut time = 0.0;
    for (i, pulse) in protocol(case).iter().enumerate() {
        let before = cells.clone();
        let count = schedule(n, pulse);
        let report = model.advance_refined(&mut cells, pulse, count / steps(n, pulse));
        assert_eq!(report.substeps, count);
        assert_eq!(report.inventory, model.inventory(&cells));
        let end = Sample {
            n,
            cells: cells.clone(),
            report,
        };
        let measures = audit(&before, pulse, &end);
        time += pulse.duration;
        let updates = count * cells.len();
        print!(
            "{case}\t{}\t{SEED}\t{series}\t{n}\t{}\t{time:.4}\t{count}\t{updates}",
            i + 1,
            pulse.duration
        );
        for v in fields(report.inventory).into_iter().chain(measures) {
            print!("\t{v:e}");
        }
        if let Some(other) = previous {
            for v in compare(&other[i], &end) {
                print!("\t{v:e}");
            }
        } else {
            print!("\tNA\tNA\tNA");
        }
        for v in report.flux.into_iter().flat_map(solutes) {
            print!("\t{:e}", v / BATH_VOLUME);
        }
        println!();
        history.push(end);
    }
    history
}

fn main() {
    print!("case\tpulse\tseed\tseries\tn\tduration\ttime\tsteps\tcell_updates\ta\tb\tt\tm");
    print!("\tnet_a\tnet_b\tnet_t\tbalance\tbath_error\tgain_m\tloss_m\tpeak_m");
    print!("\tfield_l1\tflux_peak_fraction\tabs_delta_m");
    for p in 0..PATCHES {
        print!("\tp{p}_a\tp{p}_b\tp{p}_t");
    }
    println!();
    for case in 0..CASES {
        let base = run(case, 8, "base", steps, None);
        let middle = run(case, 16, "mesh_dt", steps, Some(&base));
        run(case, 32, "mesh_dt", steps, Some(&middle));
        run(case, 8, "time", |n, p| 2 * steps(n, p), Some(&base));
        let common = run(case, 8, "common", |_, p| common_steps(p), None);
        run(case, 16, "space", |_, p| common_steps(p), Some(&common));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_clock_keeps_all_exposure_boundaries() {
        let pulses: Vec<_> = (0..CASES).flat_map(protocol).collect();
        assert_eq!(pulses.len(), 19);
        for p in &pulses {
            for n in [8, 16] {
                assert_eq!(common_steps(p) % steps(n, p), 0);
            }
        }
        let wash = protocol(6);
        let rest = protocol(7);
        assert_eq!(wash[..2], rest[..2]);
        assert_eq!(
            wash[2..].iter().map(|p| p.duration).sum::<f64>(),
            rest[2].duration
        );
    }

    #[test]
    fn wash_loses_solid_late_and_rest_reacts_without_transfer() {
        let model = Model::new(8, SEED);
        let mut cells = model.initial();
        let wash = protocol(6);
        for p in &wash[..2] {
            model.advance(&mut cells, p);
        }
        let loaded = model.inventory(&cells).m;
        assert!(loaded > 0.0);
        let mut closed = cells.clone();
        let r = model.advance(&mut closed, &protocol(7)[2]);
        assert_eq!(r.flux, [Water::default(); PATCHES]);
        assert!(r.inventory.m > loaded);
        for p in &wash[2..5] {
            model.advance(&mut cells, p);
        }
        let prior = model.inventory(&cells).m;
        let final_wash = model.advance(&mut cells, &wash[5]);
        assert!(final_wash.inventory.m < prior && prior < r.inventory.m);
    }

    #[test]
    fn compares_restricted_tracer_and_signed_patch_errors() {
        let blank = |n: usize| Sample {
            n,
            cells: vec![Cell::default(); n.pow(3)],
            report: Report::default(),
        };
        let mut coarse = blank(4);
        let mut fine = blank(8);
        fine.cells[3 + 8 * (5 + 8 * 7)].t = 1.0;
        coarse.cells[1 + 4 * (2 + 4 * 3)].t = 0.125;
        assert_eq!(compare(&coarse, &fine), [0.0; 3]);
        fine.cells[0].t = 1.0;
        fine.report.flux[23].b = -BATH_VOLUME;
        assert_eq!(compare(&coarse, &fine), [1.0 / 512.0, 1.0, 0.0]);
    }

    #[test]
    #[should_panic(expected = "bath presence changed on patch 0")]
    fn rejects_a_missing_spent_bath() {
        let model = Model::new(8, SEED);
        let initial = model.initial();
        let mut cells = initial.clone();
        let pulse = protocol(0)[0];
        let mut report = model.advance(&mut cells, &pulse);
        report.spent[0] = None;
        audit(
            &initial,
            &pulse,
            &Sample {
                n: 8,
                cells,
                report,
            },
        );
    }
}
