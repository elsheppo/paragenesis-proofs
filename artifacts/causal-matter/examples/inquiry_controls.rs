//! Post-opening controls for BLIND.md. No codec, fitted parameters or scorer.
//! Read the boundary from initial minus spent bath concentration. Mineral
//! readings and losses are fractions of capacity, including the spatial mean.
//! Each row gives the sample count behind its check, then the measurement.
//! Closed flux and passive reactive gaps must equal zero exactly. Any
//! violation aborts the run before the corresponding zero can be printed.
//! Local loss is the average positive endpoint decline across cells. Both
//! loss counts ignore drops at or below 1e-10 of capacity. The f1 through f5
//! effects are final mineral differences from the same history under closure.
//! Run with RAYON_NUM_THREADS=3 cargo +1.95.0 run --release --locked --offline --example inquiry_controls.
#[path = "inquiry/blind.rs"]
mod blind;

use causal_matter::mineral::{Cell, Model, Pulse, Water, BATH_VOLUME, CAPACITY, PATCHES};
use rayon::prelude::*;

const FLUX: usize = PATCHES * 3;
const EPS: f64 = 0.01;

struct Step {
    readings: [f64; FLUX + 4],
    // Retain snapshots only for pairs where the tracer alone changes.
    reactive: Vec<[f64; 3]>,
    closed: usize,
    budget: f64,
    flux_error: f64,
}

fn expose(model: &Model, x: &mut [Cell], p: &Pulse, snapshot: bool) -> Step {
    let before = model.inventory(x);
    let r = model.advance(x, p);
    let y = r.inventory;
    let mut balance = [
        before.a + before.m - y.a - y.m,
        before.b + before.m - y.b - y.m,
        before.t - y.t,
    ];
    let mut s = Step {
        readings: [0.; FLUX + 4],
        reactive: vec![],
        closed: 0,
        budget: 0.,
        flux_error: 0.,
    };
    for i in 0..PATCHES {
        let flux = r.flux[i];
        match (p.baths[i], r.spent[i]) {
            (None, None) => {
                assert_eq!(flux, Water::default());
                s.closed += 1;
            }
            (Some(w), Some(v)) => {
                let lost = [w.a - v.a, w.b - v.b, w.t - v.t];
                for (k, m) in [flux.a, flux.b, flux.t].into_iter().enumerate() {
                    let err = (lost[k] - m / BATH_VOLUME).abs();
                    assert!(err < 1e-10);
                    s.flux_error = s.flux_error.max(err);
                    balance[k] += BATH_VOLUME * lost[k];
                    s.readings[3 * i + k] = lost[k];
                }
            }
            _ => panic!("bath presence changed"),
        }
    }
    for residual in balance {
        assert!(residual.abs() < 1e-10);
        s.budget = s.budget.max(residual.abs());
    }
    s.readings[FLUX..].copy_from_slice(&[y.a, y.b, y.t, y.m / CAPACITY]);
    assert!(s.readings.iter().all(|v| v.is_finite()));
    if snapshot {
        s.reactive = x.iter().map(|c| [c.a, c.b, c.m]).collect();
    }
    s
}

struct Run {
    formation: Vec<Step>,
    branches: Vec<Vec<Step>>,
    local_drop: f64,
}

fn simulate(model: &Model, index: usize, history: &[Pulse], futures: &[Vec<Pulse>]) -> Run {
    let mut x = model.initial();
    let label_pair = matches!(index, 4 | 5);
    let formation = history
        .iter()
        .map(|p| expose(model, &mut x, p, label_pair))
        .collect();
    let mut local_drop = 0.;
    let branches = futures
        .iter()
        .enumerate()
        .map(|(j, drive)| {
            let mut y = x.clone();
            let steps = drive
                .iter()
                .map(|p| expose(model, &mut y, p, label_pair || matches!(j, 1 | 4)))
                .collect();
            if j == 1 {
                // Immobile mineral. A local decline is evidence for dissolution
                // even when net precipitation elsewhere conceals it in the mean.
                local_drop = x
                    .iter()
                    .zip(y)
                    .map(|(u, v)| (u.m - v.m).max(0.))
                    .sum::<f64>()
                    / (x.len() as f64 * CAPACITY);
            }
            steps
        })
        .collect();
    Run {
        formation,
        branches,
        local_drop,
    }
}

fn max(values: impl Iterator<Item = f64>) -> f64 {
    values.reduce(f64::max).unwrap()
}

fn dye_gap(a: &Step, b: &Step) -> f64 {
    assert!(!a.reactive.is_empty());
    assert!(
        a.reactive == b.reactive,
        "passive dye changed a reactive field"
    );
    let mut gap = 0_f64;
    for (j, (x, y)) in a.readings.iter().zip(b.readings).enumerate() {
        if j % 3 == 2 {
            gap = gap.max((x - y).abs());
        } else {
            assert_eq!(*x, y, "passive dye changed chemistry at channel {j}");
        }
    }
    gap
}

fn ab_gap(a: &Step, b: &Step) -> f64 {
    max((0..FLUX)
        .filter(|j| j % 3 != 2)
        .map(|j| (a.readings[j] - b.readings[j]).abs()))
}

fn mineral(s: &Step) -> f64 {
    s.readings[FLUX + 3]
}

fn controls(runs: &[Run], emit: &impl Fn(&str, usize, f64)) {
    let all = || {
        runs.iter()
            .flat_map(|r| r.formation.iter().chain(r.branches.iter().flatten()))
    };
    let pulses = all().count();
    assert_eq!(pulses, 12 * (4 + 6 * 3));
    let closed: usize = all().map(|s| s.closed).sum();
    emit("closed_flux", closed, 0.);
    emit(
        "bath_flux_error",
        PATCHES * pulses - closed,
        max(all().map(|s| s.flux_error)),
    );
    emit("budget_residual", pulses, max(all().map(|s| s.budget)));
    assert!(runs[10].branches[0]
        .iter()
        .all(|s| s.readings == [0.; FLUX + 4]));

    let history = |h: usize| {
        runs[h]
            .formation
            .iter()
            .chain(runs[h].branches.iter().flatten())
    };
    let past = max(history(4).zip(history(5)).map(|(x, y)| dye_gap(x, y)));
    let future = max(runs
        .iter()
        .flat_map(|r| r.branches[1].iter().zip(&r.branches[4]))
        .map(|(x, y)| dye_gap(x, y)));
    assert!(past > 0. && future > 0.);
    emit("passive_reactive_gap", 4 + 6 * 3 + 12 * 3, 0.);
    emit("passive_history_dye_gap", 4 + 6 * 3, past);
    emit("passive_future_dye_gap", 12 * 3, future);

    // Every paired history receives the same six continuations. Use A and B
    // alone so dye differences cannot stand in for a chemical response.
    for (h, name) in [
        (0, "face_match_ab"),
        (2, "history_order_ab"),
        (6, "cube_match_ab"),
    ] {
        let pairs = runs[h]
            .branches
            .iter()
            .flatten()
            .zip(runs[h + 1].branches.iter().flatten());
        emit(name, 6 * 3, max(pairs.map(|(x, y)| ab_gap(x, y))));
    }
    emit(
        "future_order_common_rinse_ab",
        12,
        max(runs
            .iter()
            .map(|r| ab_gap(&r.branches[2][2], &r.branches[3][2]))),
    );

    let m8 = mineral(&runs[8].formation[3]);
    let m9 = mineral(&runs[9].formation[3]);
    emit(
        "formation_rinse_signed_loss",
        1,
        mineral(&runs[9].formation[1]) - m9,
    );
    emit("formation_closed_minus_rinse", 1, m8 - m9);
    let losses = || {
        runs.iter()
            .map(|r| mineral(&r.formation[3]) - mineral(&r.branches[1][2]))
    };
    emit("rinse_net_loss_max", 12, max(losses()));
    emit(
        "rinse_net_loss_count",
        12,
        losses().filter(|x| *x > 1e-10).count() as f64,
    );
    emit(
        "rinse_local_loss_max",
        12,
        max(runs.iter().map(|r| r.local_drop)),
    );
    emit(
        "rinse_local_loss_count",
        12,
        runs.iter().filter(|r| r.local_drop > 1e-10).count() as f64,
    );
    for j in 1..6 {
        let effect = || {
            runs.iter()
                .map(|r| mineral(&r.branches[j][2]) - mineral(&r.branches[0][2]))
        };
        emit(
            &format!("f{j}_minus_closed_m_min"),
            12,
            -max(effect().map(|x| -x)),
        );
        emit(&format!("f{j}_minus_closed_m_max"), 12, max(effect()));
    }
}

// All intermediate readings and cumulative transfers, independent of the
// score implementation. Preserve the entire crossed matrix for comparisons.
type Matrix = Vec<Vec<Vec<f64>>>;
fn readings(runs: &[Run]) -> Matrix {
    runs.iter()
        .map(|r| {
            r.branches
                .iter()
                .map(|b| {
                    let mut row: Vec<_> = b.iter().flat_map(|s| s.readings).collect();
                    row.extend(
                        (0..FLUX).map(|j| b.iter().map(|s| s.readings[j]).sum::<f64>() / 3.),
                    );
                    assert_eq!(row.len(), 300);
                    row
                })
                .collect()
        })
        .collect()
}

fn compare(old: &Matrix, new: &Matrix) -> (f64, f64, usize) {
    let (mut direct, mut contrast, mut failed) = (0_f64, 0_f64, 0);
    for h in 0..12 {
        for f in 0..6 {
            let delta = |i: usize, j: usize| new[h][i][j] - old[h][i][j];
            let raw = max((0..300).map(|j| delta(f, j).abs()));
            let matched = max((0..300).map(|j| (delta(f, j) - delta(0, j)).abs()));
            direct = direct.max(raw);
            contrast = contrast.max(matched);
            failed += usize::from(raw.max(matched) > EPS);
        }
    }
    (direct, contrast, failed)
}

fn main() {
    let (hidden, past, future) = blind::cases(0.06);
    println!("seed\tmesh\tcheck\tsamples\tvalue");
    for seed in [17, hidden] {
        let mut previous = vec![];
        for n in [8, 16, 32] {
            let model = Model::new(n, seed);
            let runs: Vec<_> = past
                .par_iter()
                .enumerate()
                .map(|(h, p)| simulate(&model, h, p, &future))
                .collect();
            let emit = |name: &str, count: usize, value: f64| {
                assert!(value.is_finite() && count > 0);
                println!("{seed}\t{n}\t{name}\t{count}\t{value:.12e}");
            };
            controls(&runs, &emit);
            let current = readings(&runs);
            for (side, old) in &previous {
                let (raw, matched, failed) = compare(old, &current);
                emit(&format!("vs_{side}_raw"), 72, raw);
                emit(&format!("vs_{side}_contrast"), 72, matched);
                emit(&format!("vs_{side}_failed"), 72, failed as f64);
            }
            previous.push((n, current));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn contrast_uses_the_same_history_and_can_fail_alone() {
        let old = vec![vec![vec![0.; 300]; 6]; 12];
        let mut new = old.clone();
        new[11][0][FLUX + 3] = -0.006;
        new[11][5][FLUX + 3] = 0.006;
        assert_eq!(compare(&old, &new), (0.006, 0.012, 1));
        for branch in &mut new[11] {
            branch[FLUX + 3] = 0.006;
        }
        assert_eq!(compare(&old, &new), (0.006, 0., 0));
    }

    #[test]
    fn a_nonzero_internal_response_cannot_hide_behind_equal_readings() {
        let m = Model::new(4, 17);
        let blank = || expose(&m, &mut m.initial(), &Pulse::default(), true);
        let a = blank();
        let mut b = blank();
        b.readings[FLUX + 2] += 0.125;
        assert_eq!(dye_gap(&a, &b), 0.125);
        b.reactive[7][2] += 1e-9;
        assert!(std::panic::catch_unwind(|| dye_gap(&a, &b)).is_err());
    }
}
