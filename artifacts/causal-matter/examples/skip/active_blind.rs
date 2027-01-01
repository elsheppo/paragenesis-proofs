//! Active precipitation from a clean start. Each entry denotes a fresh
//! finite bath. Omitted patches reflect, including during sealed holds.

use causal_matter::mineral::{Pulse, Water, PATCHES};

pub const CASES: usize = 10;

type Bath = [f64; 3]; // A, B, tracer
const A: Bath = [1.0, 0.0, 0.0];
const B: Bath = [0.0, 1.0, 0.0];
const TAG_A: Bath = [1.0, 0.0, 1.0];
const TAG_B: Bath = [0.0, 1.0, 1.0];
const MIX: Bath = [1.0, 1.0, 0.0];
const WATER: Bath = [0.0; 3];
const DYE: Bath = [0.0, 0.0, 1.0];

fn pulse(duration: f64, groups: &[(&[usize], Bath)]) -> Pulse {
    let mut baths = [None; PATCHES];
    for &(patches, [a, b, t]) in groups {
        for &p in patches {
            assert!(baths[p].replace(Water { a, b, t }).is_none());
        }
    }
    Pulse { duration, baths }
}

fn immerse(duration: f64, [a, b, t]: Bath) -> Pulse {
    Pulse {
        duration,
        baths: [Some(Water { a, b, t }); PATCHES],
    }
}

pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    const X: &[usize] = &[0, 1, 2, 3, 4, 5, 6, 7];
    const Y: &[usize] = &[8, 9, 10, 11, 12, 13, 14, 15];
    const Z: &[usize] = &[16, 17, 18, 19, 20, 21, 22, 23];
    const LEFT: &[usize] = &[0, 1, 2, 3, 8, 10, 12, 14, 16, 18, 20, 22];
    const RIGHT: &[usize] = &[4, 5, 6, 7, 9, 11, 13, 15, 17, 19, 21, 23];
    const LOW_Y: &[usize] = &[16, 17, 20, 21];
    const HIGH_Y: &[usize] = &[18, 19, 22, 23];

    match case {
        // Start with equal concentrations at every port, then break symmetry.
        0 => (
            17431,
            vec![
                immerse(0.163, MIX),
                pulse(0.096, &[(X, TAG_A), (Y, B), (Z, [0.48, 0.81, 0.35])]),
            ],
        ),
        // Separate reagents meet along edges. Change which axis supplies B.
        1 => (
            93083,
            vec![
                pulse(0.112, &[(X, A), (Y, TAG_B), (Z, B)]),
                pulse(0.078, &[(X, B), (Y, A), (Z, TAG_A)]),
                pulse(0.127, &[(X, TAG_A), (Y, WATER), (Z, B)]),
            ],
        ),
        // Bisect both vertical bores. Switch only the lower ends first.
        2 => (
            312859,
            vec![
                pulse(
                    0.103,
                    &[(LOW_Y, TAG_A), (HIGH_Y, B), (&[0, 4], B), (&[3, 7], A)],
                ),
                pulse(0.041, &[(&[16, 17, 22, 23], B), (&[18, 19, 20, 21], A)]),
                pulse(0.091, &[(LOW_Y, B), (HIGH_Y, TAG_A), (&[0, 3, 4, 7], MIX)]),
                pulse(0.064, &[(LOW_Y, DYE), (HIGH_Y, WATER)]),
            ],
        ),
        // A shared bath at each end of a diagonal and single-species flanks.
        // Leave the deposited material in contact with trapped solute.
        3 => (
            624931,
            vec![
                pulse(0.185, &[(&[0, 7], MIX), (&[8, 23], TAG_A), (&[16, 15], B)]),
                pulse(0.106, &[]),
                pulse(
                    0.078,
                    &[(&[0, 7], WATER), (&[8, 23], B), (&[16, 15], TAG_A)],
                ),
            ],
        ),
        // Deplete a modest mixed supply, refresh, then repeatedly extract.
        4 => (
            875267,
            vec![
                immerse(0.093, [0.47, 0.41, 0.86]),
                immerse(0.081, [0.39, 0.51, 0.0]),
                immerse(0.093, WATER),
                immerse(0.097, WATER),
                immerse(0.101, WATER),
            ],
        ),
        // Move the limiting reactant across the midplane with each refill.
        5 => (
            1295041,
            vec![
                pulse(
                    0.057,
                    &[(LEFT, [0.31, 1.0, 0.0]), (RIGHT, [0.96, 0.37, 1.0])],
                ),
                pulse(0.029, &[(LEFT, A), (RIGHT, B)]),
                pulse(0.089, &[(LEFT, TAG_B), (RIGHT, A)]),
                pulse(
                    0.116,
                    &[(LEFT, [0.87, 0.46, 0.71]), (RIGHT, [0.52, 0.92, 0.0])],
                ),
            ],
        ),
        // Feed three faces of each of four corners. Move the mixed bath
        // around the corner and finally sample the complementary corners.
        6 => (
            2065163,
            vec![
                pulse(
                    0.114,
                    &[
                        (&[0, 3, 5, 6], TAG_B),
                        (&[8, 14, 13, 11], A),
                        (&[16, 22, 19, 21], MIX),
                    ],
                ),
                pulse(
                    0.073,
                    &[
                        (&[0, 3, 5, 6], MIX),
                        (&[8, 14, 13, 11], B),
                        (&[16, 22, 19, 21], TAG_A),
                    ],
                ),
                pulse(
                    0.111,
                    &[
                        (&[1, 2, 4, 7], DYE),
                        (&[9, 10, 12, 15, 17, 18, 20, 23], WATER),
                    ],
                ),
            ],
        ),
        // Let two faces deplete before rinsing their channel mouths.
        7 => (
            3768947,
            vec![
                pulse(
                    0.258,
                    &[
                        (&[8, 9, 10, 11], [1.0, 0.68, 0.0]),
                        (&[12, 13, 14, 15], [0.63, 1.0, 1.0]),
                    ],
                ),
                pulse(
                    0.098,
                    &[
                        (&[8, 9, 14, 15], WATER),
                        (&[10, 11, 12, 13], MIX),
                        (Z, TAG_B),
                    ],
                ),
            ],
        ),
        // Cycle supply among pairs of faces, maintaining a mixed source
        // beside freshly rinsed material. Close all ports before the probe.
        8 => (
            5357701,
            vec![
                pulse(0.067, &[(X, [0.74, 0.83, 0.0]), (Y, A), (Z, TAG_B)]),
                pulse(0.082, &[(X, WATER), (Y, MIX), (Z, A)]),
                pulse(0.077, &[(X, TAG_B), (Y, WATER), (Z, MIX)]),
                pulse(0.103, &[]),
                pulse(
                    0.089,
                    &[
                        (&[0, 4, 8, 9, 16, 17], DYE),
                        (&[3, 7, 14, 15, 22, 23], WATER),
                    ],
                ),
            ],
        ),
        // Unequal patch loads, a brief selective reversal, and a long
        // second feed interrupted by a local wash and a final refill.
        9 => (
            7546319,
            vec![
                pulse(
                    0.091,
                    &[
                        (&[1, 5, 8, 15, 18, 20], [0.89, 0.57, 0.23]),
                        (&[0, 6, 11, 19, 23], TAG_A),
                        (&[2, 4, 9, 12, 16, 22], B),
                    ],
                ),
                pulse(0.013, &[(&[6, 11, 19], TAG_B), (&[4, 9, 16, 22], A)]),
                pulse(
                    0.159,
                    &[
                        (&[3, 5, 8, 14, 17, 21], [0.62, 0.99, 0.77]),
                        (&[2, 7, 12, 18], A),
                        (&[0, 10, 15, 20], B),
                    ],
                ),
                pulse(0.074, &[(&[3, 7, 8, 14, 15, 17, 18, 21], WATER)]),
                pulse(
                    0.103,
                    &[
                        (&[0, 2, 9, 13, 16, 19, 20], MIX),
                        (&[5, 6, 10, 11, 23], DYE),
                    ],
                ),
            ],
        ),
        _ => panic!("unknown active program {case}"),
    }
}
