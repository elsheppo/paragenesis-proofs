//! Independent checks of the complementary-growth study. No production hooks.
//! The fixture stores the two *predicted* histories. Recompute them from the
//! geometry and switch times before testing the existing layer index.
mod probes;

use super::Layer;
use crate::{
    eikonal::{BotryoidField, BotryoidNucleus},
    math::Vec3,
};
use std::array::from_fn;
use std::f64::consts::PI;

type Triple = [f64; 3];
type History = [Triple; 8];

#[derive(serde::Deserialize)]
struct Fixture {
    x: Triple,
    r: Triple,
    dose: f64,
    cuts: [f64; 6],
    first: History,
    second: History,
}

fn fixture() -> Fixture {
    serde_json::from_str(include_str!("../../../tests/complementary_growth.json")).unwrap()
}

// Orthogonal-polynomial collocation on each surface. Set the deficit to 1
// directly at L Chebyshev nodes per sphere. Solve the resulting dense linear
// system by elimination. No translation formula or reflection iteration.
fn capture(x: Triple, r: Triple, l: usize) -> Triple {
    let n = 3 * l;
    let mut rows = vec![vec![0.; n + 1]; n];
    for (row, values) in rows.iter_mut().enumerate() {
        let i = row / l;
        let theta = PI * ((row % l) as f64 + 0.5) / l as f64;
        let axis = x[i] + r[i] * theta.cos();
        let transverse = r[i] * theta.sin();
        for j in 0..3 {
            let dist = (axis - x[j]).hypot(transverse);
            let z = (axis - x[j]) / dist;
            let ratio = r[j] / dist;
            let (mut prev, mut p, mut scale) = (0., 1., ratio);
            for k in 0..l {
                values[j * l + k] = scale * p;
                let a = k as f64;
                (prev, p) = (p, ((2. * a + 1.) * z * p - a * prev) / (a + 1.));
                scale *= ratio;
            }
        }
        values[n] = 1.;
    }
    for j in 0..n {
        let pivot = (j..n)
            .max_by(|&a, &b| rows[a][j].abs().total_cmp(&rows[b][j].abs()))
            .unwrap();
        rows.swap(pivot, j);
        let (done, rest) = rows.split_at_mut(j + 1);
        let base = &done[j];
        assert!(base[j].abs() > 1e-12);
        for row in rest {
            let scale = row[j] / base[j];
            for (value, src) in row[j + 1..].iter_mut().zip(&base[j + 1..]) {
                *value -= scale * src;
            }
        }
    }
    let mut sol = vec![0.; n];
    for i in (0..n).rev() {
        let rest: f64 = (i + 1..n).map(|k| rows[i][k] * sol[k]).sum();
        sol[i] = (rows[i][n] - rest) / rows[i][i];
    }
    from_fn(|i| r[i] * sol[i * l])
}

// Integrate radii in uniform increments of total deposited mass. This also
// integrates the coating stage, whose study implementation uses a cubic solve.
fn replay(f: &Fixture, swap: bool, degree: usize, steps: usize) -> History {
    let mut layers = [f.r; 8];
    let mut previous = 0.;
    let mut r = f.r;
    for (j, cut) in f.cuts.into_iter().chain([1.]).enumerate() {
        let coat = (j % 2 == 0) ^ swap;
        let step = (cut - previous) * f.dose / (steps as f64);
        previous = cut;
        let increment = |r: Triple| -> Triple {
            let w = if coat {
                r.map(|v| v * v)
            } else {
                capture(f.x, r, degree + 1)
            };
            let total = w.iter().sum::<f64>();
            from_fn(|i| step * w[i] / (3. * total * r[i] * r[i]))
        };
        for _ in 0..steps {
            let a = increment(r);
            let b = increment(from_fn(|i| r[i] + 0.5 * a[i]));
            let c = increment(from_fn(|i| r[i] + 0.5 * b[i]));
            let d = increment(from_fn(|i| r[i] + c[i]));
            r = from_fn(|i| r[i] + (a[i] + 2. * b[i] + 2. * c[i] + d[i]) / 6.);
        }
        layers[j + 1] = r;
    }
    layers
}

fn metrics(h: &History, swap: bool) -> [[f64; 4]; 3] {
    let mut result = [[0.; 4]; 3];
    for (j, step) in h.windows(2).enumerate() {
        let phase = (j % 2) ^ usize::from(swap);
        for (i, observations) in result.iter_mut().enumerate() {
            observations[phase] += step[1][i].powi(3) - step[0][i].powi(3);
            observations[phase + 2] += 2. * (step[1][i] - step[0][i]);
        }
    }
    result
}

#[test]
fn independent_collocation_replays_both_schedules() {
    let f = fixture();
    for (degree, steps, tol) in [(12, 48, 1e-7), (20, 128, 1e-9)] {
        let left = replay(&f, false, degree, steps);
        let right = replay(&f, true, degree, steps);
        let dr = left
            .iter()
            .chain(&right)
            .flatten()
            .zip(f.first.iter().chain(&f.second).flatten())
            .map(|(a, b)| (a - b).abs())
            .fold(0., f64::max);
        let a = metrics(&left, false);
        let b = metrics(&right, true);
        let diff = a
            .iter()
            .flatten()
            .zip(b.iter().flatten())
            .map(|(v, w)| (v - w).abs())
            .fold(0., f64::max);
        println!("degree {degree} steps {steps} largest boundary error {dr:e} inventory or chord difference {diff:e}");
        assert!(dr < tol && diff < tol);
        for k in 0..2 {
            assert!((a.iter().map(|m| m[k]).sum::<f64>() - f.dose / 2.).abs() < tol);
        }
    }
}

// Store the initial seed, seven material layers and a common 0.12 mm skin.
// Geometry and event indices use the real engine. A and B are study tags.
fn bind(x: Triple, h: &History) -> BotryoidField {
    let mut sites = Vec::new();
    let mut layers = Vec::new();
    for i in 0..3 {
        let parent_grain = i as u32;
        let mut previous = None;
        let mut before = 0f32;
        let radius = h[7][i] as f32;
        for (event, after) in h
            .iter()
            .map(|s| s[i] as f32)
            .chain([radius + 0.12])
            .enumerate()
        {
            layers.push(Layer {
                event,
                parent_grain,
                surface_key: None,
                previous,
                cell: parent_grain,
                arrival: 1.,
                before_mm: before,
                after_mm: after,
                uptake: (4. * PI / 3.) * (f64::from(after).powi(3) - f64::from(before).powi(3)),
            });
            previous = Some(layers.len() - 1);
            before = after;
        }
        sites.push(BotryoidNucleus {
            contact: None,
            center: Vec3::new(x[i] as f32, 0., 0.),
            shell_radius_mm: before,
            previous_radius_mm: radius,
            frost_thickness_mm: 0.,
            axis: Vec3::new(1., 0., 0.),
            stretch: 1.,
            parent_grain,
            surface_key: None,
            born_at: 0,
            mineral_kind: 0,
            phase_seed: parent_grain,
        });
    }
    BotryoidField::from_fronts(sites, 0., Vec3::new(12., 4., 4.)).with_layers(&layers)
}

#[test]
fn spatial_queries_keep_history_when_geometry_matches() {
    let f = fixture();
    let first = bind(f.x, &f.first);
    let second = bind(f.x, &f.second);
    // Equal-volume probes throughout each bounding cube. This includes the
    // engine's own micro-relief, absent from the analytic spherical solution.
    let mut support = [0usize; 3];
    let (mut same, mut different) = (0usize, 0usize);
    let mut state = 0x6eb1_e8afu32;
    let mut coord = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        6.6 * ((state >> 8) as f32 / 16777216. - 0.5)
    };
    for i in 0..3 {
        assert_eq!(first.layer_indices(i as u32).count(), 9);
        for _ in 0..100_000 {
            let p = Vec3::new(f.x[i] as f32 + coord(), coord(), coord());
            let a = first.evaluate(p);
            let b = second.evaluate(p);
            assert_eq!(a.is_some(), b.is_some());
            if let (Some(a), Some(b)) = (a, b) {
                assert_eq!(a.shell_sdf_mm.to_bits(), b.shell_sdf_mm.to_bits());
                assert_eq!(a.previous_sdf_mm.to_bits(), b.previous_sdf_mm.to_bits());
                assert_eq!(a.owner.is_some(), b.owner.is_some());
                if let (Some(u), Some(v)) = (a.owner, b.owner) {
                    assert_eq!(u.nucleus, v.nucleus);
                    assert_eq!(u.nucleus, i as u32);
                    match u.event {
                        0 | 8 => {
                            assert_eq!(u.event, v.event);
                            support[usize::from(u.event == 8) * 2] += 1;
                        }
                        1..=7 => {
                            assert!((1..=7).contains(&v.event));
                            support[1] += 1;
                            if u.event % 2 == v.event % 2 {
                                different += 1;
                            } else {
                                same += 1;
                            }
                        }
                        _ => panic!("unexpected layer event"),
                    }
                }
            }
        }
    }
    let fraction = different as f64 / (same + different) as f64;
    println!("seed, deposit, cap samples = {support:?}, changed {different}, fraction {fraction}");
    assert!(support.iter().all(|&n| n > 3000));
    assert!((0.935..0.952).contains(&fraction));
}
