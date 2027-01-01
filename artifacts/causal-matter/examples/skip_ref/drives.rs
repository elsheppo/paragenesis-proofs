//! Public development inputs. Patch IDs follow MINERAL.md. All durations
//! and concentrations are dimensionless and independent of mesh size.
use causal_matter::mineral::{Pulse, Water, PATCHES};

pub const CASES: usize = 8;

fn local(duration: f64, baths: &[(usize, f64, f64, f64)]) -> Pulse {
    let mut pulse = Pulse {
        duration,
        ..Pulse::default()
    };
    for &(patch, a, b, t) in baths {
        pulse.baths[patch] = Some(Water { a, b, t });
    }
    pulse
}

fn distributed(duration: f64, bath: impl Fn(usize) -> Water) -> Pulse {
    Pulse {
        duration,
        baths: std::array::from_fn(|patch| Some(bath(patch))),
    }
}

/// Start each case from a clean specimen. Every entry supplies fresh baths.
pub fn protocol(case: usize) -> Vec<Pulse> {
    match case {
        0 => vec![local(0.0005, &[(0, 0.14, 0.12, 1.0)])],
        1 => vec![local(
            0.005,
            &[(0, 1.0, 1.0, 1.0), (8, 1.0, 0.9, 0.0), (16, 0.9, 1.0, 0.0)],
        )],
        2 => [0.001, 0.002, 0.005]
            .into_iter()
            .enumerate()
            .map(|(step, duration)| {
                distributed(duration, |patch| {
                    let phase = (patch + step) % 3;
                    Water {
                        a: if phase == 0 { 0.0 } else { 0.95 },
                        b: if phase == 0 { 0.45 } else { 0.0 },
                        t: f64::from(phase == 1),
                    }
                })
            })
            .collect(),
        3 => vec![local(
            0.06,
            &[(0, 1.0, 0.0, 1.0), (8, 0.0, 1.0, 0.0), (16, 0.0, 0.85, 0.0)],
        )],
        4 => vec![distributed(0.06, |patch| Water {
            a: 0.18,
            b: 0.17,
            t: f64::from(patch < 4),
        })],
        5 => (0..3)
            .map(|step| {
                distributed(0.06, |patch| {
                    let positive_face = (patch / 4) % 2 == 1;
                    let feeds_a = positive_face == (step == 2);
                    Water {
                        a: if feeds_a { 1.0 } else { 0.0 },
                        b: if feeds_a { 0.0 } else { 0.55 },
                        t: f64::from(patch < 4 && step == 0),
                    }
                })
            })
            .collect(),
        6 | 7 => {
            let feed = local(
                0.06,
                &[(0, 1.0, 0.7, 1.0), (8, 0.7, 1.0, 0.0), (16, 0.9, 0.9, 0.0)],
            );
            let mut pulses = vec![feed; 2];
            if case == 6 {
                let wash = Pulse {
                    duration: 0.06,
                    baths: [Some(Water::default()); PATCHES],
                };
                pulses.extend([wash; 4]);
            } else {
                pulses.push(local(0.24, &[]));
            }
            pulses
        }
        _ => panic!("unknown development case {case}"),
    }
}
