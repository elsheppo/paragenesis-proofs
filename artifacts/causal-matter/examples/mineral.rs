//! Fixed physical experiment. Run with cargo run --release --example mineral.
use causal_matter::mineral::{Cell, Model, Pulse, Water, CAPACITY, PATCHES};
use std::time::Instant;

const SEED: u64 = 73;

fn exposure(step: usize) -> Pulse {
    // Opposed A and B feeds. Reverse only the y feeds halfway through.
    let a = |a| {
        Some(Water {
            a,
            ..Water::default()
        })
    };
    let b = |b| {
        Some(Water {
            b,
            ..Water::default()
        })
    };
    let mut pulse = Pulse::default();
    for q in 0..4 {
        pulse.baths[q] = a(0.95);
        pulse.baths[q + 4] = b(1.0);
        pulse.baths[q + 8] = if step < 4 { b(0.9) } else { a(0.8) };
        pulse.baths[q + 12] = if step < 4 { a(0.8) } else { b(0.9) };
        pulse.baths[q + 16] = if q % 2 == 0 { a(0.5) } else { b(0.6) };
    }
    pulse
}

struct Sample {
    n: usize,
    cells: Vec<Cell>,
    flux: Vec<[Water; PATCHES]>,
    mineral: f64,
}

fn form(n: usize, factor: usize) -> Sample {
    let model = Model::new(n, SEED);
    let mut cells = model.initial();
    let mut flux = Vec::new();
    let mut steps = 0;
    let start = Instant::now();
    for step in 0..8 {
        let report = model.advance_refined(&mut cells, &exposure(step), factor);
        flux.push(report.flux);
        steps += report.substeps;
    }
    let elapsed = start.elapsed();
    let inventory = model.inventory(&cells);
    let mut min_ratio = 1.0_f64;
    let mut blocked = 0;
    for (i, c) in cells.iter().enumerate() {
        let ratio = model.diffusivity(i, c.m) / model.diffusivity(i, 0.0);
        min_ratio = min_ratio.min(ratio);
        blocked += usize::from(c.m >= 0.8 * CAPACITY);
    }
    let blocked = blocked as f64 / cells.len() as f64;
    let (mut a, mut b) = (0.0, 0.0);
    for q in flux.iter().flatten() {
        a += q.a;
        b += q.b;
    }
    let imbalance = (a - inventory.a - inventory.m)
        .abs()
        .max((b - inventory.b - inventory.m).abs());
    println!("form n={n} refinement={factor} steps={steps} solid={:.8} min_D/g={min_ratio:.6} filled_over_80pct={blocked:.6} balance={imbalance:.3e} time={elapsed:.2?}",inventory.m);
    assert!(imbalance < 1e-12 && min_ratio < 0.025 && blocked > 0.0);
    Sample {
        n,
        cells,
        flux,
        mineral: inventory.m,
    }
}

fn distance(coarse: &Sample, fine: &Sample) -> [f64; 2] {
    // Volume-weighted L1 on the coarser grid. Restrict by block averaging.
    let k = fine.n / coarse.n;
    assert_eq!(coarse.n * k, fine.n);
    let mut restricted = vec![Cell::default(); coarse.cells.len()];
    for (i, c) in fine.cells.iter().enumerate() {
        let [x, y, z] = [i % fine.n, i / fine.n % fine.n, i / (fine.n * fine.n)].map(|v| v / k);
        let d = &mut restricted[x + coarse.n * (y + coarse.n * z)];
        d.a += c.a;
        d.b += c.b;
        d.m += c.m;
    }
    let w = 1.0 / k.pow(3) as f64;
    let field = coarse
        .cells
        .iter()
        .zip(restricted)
        .map(|(u, v)| (u.a - v.a * w).abs() + (u.b - v.b * w).abs() + (u.m - v.m * w).abs())
        .sum::<f64>()
        / coarse.cells.len() as f64;
    let flux = coarse
        .flux
        .iter()
        .flatten()
        .zip(fine.flux.iter().flatten())
        .map(|(u, v)| (u.a - v.a).abs() + (u.b - v.b).abs())
        .sum::<f64>();
    [field, flux]
}

fn probe(model: &Model, mut cells: Vec<Cell>) -> (f64, f64) {
    // Flank the specimen with equilibrium water. Label only the -x side.
    let mut pulse = Pulse::default();
    for p in 0..8 {
        pulse.baths[p] = Some(Water {
            a: 0.15,
            b: 0.15,
            t: if p < 4 { 1.0 } else { 0.0 },
        });
    }
    let (mut entered, mut left) = (0.0, 0.0);
    for _ in 0..3 {
        let report = model.advance(&mut cells, &pulse);
        entered += report.flux[..4].iter().map(|q| q.t).sum::<f64>();
        left -= report.flux[4..8].iter().map(|q| q.t).sum::<f64>();
    }
    assert!((entered - left - model.inventory(&cells).t).abs() < 1e-12);
    (entered, left)
}

fn challenge(sample: &Sample) {
    let model = Model::new(sample.n, SEED);
    let virgin = probe(&model, model.initial());
    let after = probe(&model, sample.cells.clone());
    let mut washed = sample.cells.clone();
    let wash = Pulse {
        baths: [Some(Water::default()); PATCHES],
        ..Pulse::default()
    };
    for _ in 0..12 {
        model.advance(&mut washed, &wash);
    }
    let remaining = model.inventory(&washed).m;
    println!(
        "probe n={} tracer_in={:.8}->{:.8} tracer_out={:.6e}->{:.6e} washed_solid={remaining:.8}",
        sample.n, virgin.0, after.0, virgin.1, after.1
    );
    assert!(after.0 < virgin.0 && after.1 > 0.0 && after.1 < virgin.1);
    assert!(remaining < sample.mineral);
}

fn convergence(label: &str, a: &Sample, b: &Sample, c: &Sample) {
    let ab = distance(a, b);
    let bc = distance(b, c);
    println!(
        "{label} field_L1={:.7e}->{:.7e} flux_L1={:.7e}->{:.7e}",
        ab[0], bc[0], ab[1], bc[1]
    );
    assert!(bc[0] < ab[0] && bc[1] < ab[1]);
}

fn main() {
    let coarse = form(8, 1);
    convergence("temporal", &coarse, &form(8, 2), &form(8, 4));
    let medium = form(16, 1);
    let fine = form(32, 1);
    convergence("spatial+temporal", &coarse, &medium, &fine);
    challenge(&coarse);
    challenge(&medium);
    challenge(&fine);
}
