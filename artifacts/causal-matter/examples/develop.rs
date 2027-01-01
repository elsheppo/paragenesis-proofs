//! Public development example. No challenge file, trained parameters or case lookup.
#[path = "inquiry/codec.rs"]
mod codec;
use causal_matter::mineral::{Cell, Model, Pulse, Water, BATH_VOLUME, CAPACITY, PATCHES};

const SEED: u64 = 17;
const PULSES: usize = 3;
const CHANNELS: usize = PULSES * (3 * PATCHES + 4) + 3 * PATCHES;

// Opposed feeds around the cube with a repeated, high-contrast tracer pattern.
fn formation(k: usize) -> Pulse {
    let mut pulse = Pulse::default();
    for (p, bath) in pulse.baths.iter_mut().enumerate() {
        let left = p / 4 % 2 == 0;
        let same = k < 2 || p < 8;
        *bath = Some(Water {
            a: f64::from(left == same),
            b: f64::from(left != same),
            t: f64::from((p + k).is_multiple_of(3)),
        });
    }
    pulse
}

// Wash with labeled water, challenge a subset from another direction, wash again.
fn challenge(k: usize) -> Pulse {
    let mut pulse = Pulse::default();
    for (p, bath) in pulse.baths.iter_mut().enumerate() {
        *bath = match k {
            0 => Some(Water {
                t: f64::from(p < 4),
                ..Water::default()
            }),
            1 if p >= 12 => Some(Water {
                a: f64::from(p >= 20),
                b: f64::from(p < 20),
                t: f64::from(p % 2 == 0),
            }),
            1 => None,
            2 => Some(Water::default()),
            _ => unreachable!(),
        };
    }
    pulse
}

fn inventory(c: Cell) -> [f64; 4] {
    [c.a, c.b, c.t, c.m / CAPACITY]
}

fn max_error(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(x, y)| {
            assert!(x.is_finite() && y.is_finite());
            (x - y).abs()
        })
        .fold(0.0, f64::max)
}

struct Path {
    readings: Vec<f64>,
    solid: Vec<f64>,
    residual: f64,
    updates: usize,
}

fn probe(s: usize, model: &Model, mut cells: Vec<Cell>, closed: bool) -> Path {
    let mut readings = Vec::with_capacity(CHANNELS);
    let mut solid = Vec::with_capacity(PULSES * 8);
    let mut updates = 0;
    let mut net = [0.0; PATCHES * 3];
    let mut residual = 0.0_f64;
    for k in 0..PULSES {
        let pulse = if closed {
            Pulse::default()
        } else {
            challenge(k)
        };
        let before = model.inventory(&cells);
        let report = model.advance(&mut cells, &pulse);
        let after = report.inventory;
        let mut expected = [before.a + before.m, before.b + before.m, before.t];
        updates += report.substeps * cells.len();
        for (p, q) in report.flux.iter().enumerate() {
            for (j, v) in [q.a, q.b, q.t].into_iter().enumerate() {
                expected[j] += v;
                readings.push(v / BATH_VOLUME);
                net[3 * p + j] += v;
            }
        }
        residual = residual.max(max_error(
            &expected,
            &[after.a + after.m, after.b + after.m, after.t],
        ));
        readings.extend(inventory(after));
        let mut octants = [0.0; 8];
        for (i, c) in cells.iter().enumerate() {
            let index =
                (i % s) / (s / 2) + 2 * ((i / s % s) / (s / 2)) + 4 * ((i / (s * s)) / (s / 2));
            octants[index] += c.m;
        }
        solid.extend(octants.map(|m| m * 8.0 / cells.len() as f64 / CAPACITY));
    }
    readings.extend(net.map(|v| v / (BATH_VOLUME * PULSES as f64)));
    assert_eq!(readings.len(), CHANNELS);
    Path {
        readings,
        solid,
        residual,
        updates,
    }
}

struct Run {
    open: Path,
    closed: Path,
    contrast: Vec<f64>,
}

fn run(side: usize, seed: u64, cells: Vec<Cell>) -> Run {
    let model = Model::new(side, seed);
    let open = probe(side, &model, cells.clone(), false);
    let closed = probe(side, &model, cells, true);
    let contrast = open
        .readings
        .iter()
        .zip(&closed.readings)
        .map(|(a, b)| a - b)
        .collect();
    Run {
        open,
        closed,
        contrast,
    }
}

fn main() {
    println!(
        "source side bits bytes form_updates probe_updates jump balance absolute contrast octants"
    );
    let mut samples = Vec::new();
    for side in [4, 8, 16, 32] {
        let model = Model::new(side, SEED);
        let mut cells = model.initial();
        let mut updates = 0;
        for k in 0..4 {
            updates += model.advance(&mut cells, &formation(k)).substeps * cells.len();
        }
        let blocked = cells.iter().filter(|c| c.m >= 0.8 * CAPACITY).count();
        eprintln!("side={side} blocked={blocked}/{}", cells.len());
        samples.push((side, cells, updates));
    }
    let (n, x, _) = samples.last().unwrap();
    let reference = run(*n, SEED, x.clone());
    for (source, cells, form) in &samples {
        let initial = inventory(Model::new(*source, SEED).inventory(cells));
        for s in [4, 8, 16, 32] {
            if s != *source && *source != *n {
                continue;
            }
            for bits in [64, 8, 12, 16] {
                let bytes = codec::encode(*source, SEED, cells, s, bits);
                let (side, seed, y) = codec::decode(&bytes).unwrap();
                let jump = max_error(&initial, &inventory(Model::new(side, seed).inventory(&y)));
                let test = run(side, seed, y);
                let a = max_error(&reference.open.readings, &test.open.readings)
                    .max(max_error(&reference.closed.readings, &test.closed.readings));
                let d = max_error(&reference.contrast, &test.contrast);
                let o = max_error(&reference.open.solid, &test.open.solid)
                    .max(max_error(&reference.closed.solid, &test.closed.solid));
                let balance = test.open.residual.max(test.closed.residual);
                assert!(jump < 2e-12 && balance < 2e-12);
                if s == *n && bits == 64 {
                    assert_eq!((a, d, o), (0.0, 0.0, 0.0));
                }
                println!("{source} {side} {bits} {} {form} {} {jump:.3e} {balance:.3e} {a:.6e} {d:.6e} {o:.6e}", bytes.len(), test.open.updates);
            }
        }
    }
}
