//! Two groups of ten fresh physical programs independent of mesh size.

use causal_matter::mineral::{Pulse, Water};

pub const CASES: usize = 20;
const SEALED: [&str; 6] = ["........"; 6];

// Faces follow -x, +x, -y, +y, -z, +z. Each pair is one quadrant.
// The letter selects a fresh reagent bath and the digit gives tracer
// concentration in ninths. Two dots close the quadrant completely.
fn pulse(duration: f64, faces: [&str; 6]) -> Pulse {
    let mut input = Pulse {
        duration,
        ..Pulse::default()
    };
    for (face, row) in faces.iter().enumerate() {
        assert_eq!(row.len(), 8);
        for (q, pair) in row.as_bytes().chunks_exact(2).enumerate() {
            if pair == b".." {
                continue;
            }
            let [a, b] = match pair[0] {
                b'W' => [0.0, 0.0],
                b'A' => [1.0, 0.0],
                b'B' => [0.0, 1.0],
                b'a' => [0.76, 0.0],
                b'b' => [0.0, 0.81],
                b'M' => [1.0, 1.0],
                b'm' => [0.74, 0.86],
                b'R' => [0.83, 0.25],
                b'S' => [0.28, 0.79],
                b'H' => [0.64, 0.48],
                b'G' => [0.42, 0.57],
                b'L' => [0.21, 0.24],
                b'C' => [0.13, 0.16],
                _ => panic!("unknown feed {}", char::from(pair[0])),
            };
            assert!(pair[1].is_ascii_digit());
            let t = f64::from(pair[1] - b'0') / 9.0;
            input.baths[4 * face + q] = Some(Water { a, b, t });
        }
    }
    input
}

pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    match case {
        // Segregate the reactants by transverse half and by oblique cut.
        0 => (
            40_921_573,
            vec![pulse(
                0.519,
                [
                    "a8B0A2B9", "A1b9..b3", "A9a3A0a7", "b0B7b2B1", "a3A0B9..", "..A6b5B0",
                ],
            )],
        ),
        1 => (
            41_716_937,
            vec![pulse(
                0.471,
                [
                    "A9b1a5A0", "B3B9a0..", "a7B2..A8", "b8B3A1B0", "A2B9b1B7", "a6A0A8b2",
                ],
            )],
        ),
        // Sparse contacts with limited reagent in the outlying baths.
        2 => (
            42_594_217,
            vec![pulse(
                0.358,
                [
                    "M4....m7", "....M1..", "..H2..M8", "m0......", "..M9G0..", "M5....M3",
                ],
            )],
        ),
        // Nearly maximal deposition with asymmetric sinks and labels.
        3 => (
            43_176_143,
            vec![pulse(
                0.544,
                [
                    "M4M9M1M7", "m8M0M6M2", "M9M3W0M1", "M0M7M2M9", "M8M0M9m1", "M4M6M0M8",
                ],
            )],
        ),
        4 => (
            44_854_901,
            vec![pulse(
                0.396,
                [
                    "H9G0L8S1", "m0C4R6G7", "R8H2..L9", "C9S3G0G4", "L5m9C0H1", "..H2G7S9",
                ],
            )],
        ),
        // Reverse unequal loads across x, retaining a few isolated receivers.
        5 => (
            45_105_457,
            vec![
                pulse(
                    0.061,
                    [
                        "a3A8A1A9", "B0b7B4B1", "A7B2a9b5", "A8B0a6B2", "A2b9..B6", "a5B4A9B0",
                    ],
                ),
                pulse(
                    0.489,
                    [
                        "B9B1b8B0", "A5A0a8A3", "b1A8B0A4", "B2a9W0A8", "b9A1..a0", "B4A7B2A9",
                    ],
                ),
            ],
        ),
        // Displace an uneven supply after a partial rinse.
        6 => (
            46_355_363,
            vec![
                pulse(
                    0.054,
                    [
                        "R8..m4M3", "G1B9..A3", "b0M7H5..", "..B4S0R9", "M0m3..C8", "H3a9B1..",
                    ],
                ),
                pulse(
                    0.040,
                    [
                        "W0..W9..", "..W5..W0", "..W4W1..", "....W0W7", "W2W9..W3", "W8..W0..",
                    ],
                ),
                pulse(
                    0.349,
                    [
                        "..M8A3..", "B2R7S1M4", "M0..B9H1", "a6G0M9..", "S5M3..A2", "m9B0..S6",
                    ],
                ),
            ],
        ),
        // Allow sealed exchange before inverting a tracer gradient.
        7 => (
            47_116_037,
            vec![
                pulse(
                    0.039,
                    [
                        "H1G9a0R7", "B9m3A1S0", "S4R0A9B6", "R9..S1a2", "..A7b3M9", "B0H1A6R9",
                    ],
                ),
                pulse(0.029, SEALED),
                pulse(
                    0.018,
                    [
                        "W0W9W8W0", "W9..W1W7", "W8W1..W9", "..W2W9W4", "W5W0W3..", "W1W8W0W7",
                    ],
                ),
                pulse(
                    0.539,
                    [
                        "M9M0m1G9", "R0S4M8M2", "m1M8A9R0", "G3M7S0H5", "S4m9M6..", "B8M1M9H2",
                    ],
                ),
            ],
        ),
        // Split the dominant feeds at the patch boundaries of the bores.
        8 => (
            48_573_773,
            vec![
                pulse(
                    0.029,
                    [
                        "A1m0b9..", "R9H0..B4", "S8..A2m0", "S2a9B0A3", "B7b0A2A9", "a4A9B3b0",
                    ],
                ),
                pulse(
                    0.064,
                    [
                        "G7B4a0S9", "W5A9S7..", "A0R7..M2", "W3B2S9..", "M7a1S0..", "B9A2R4W1",
                    ],
                ),
                pulse(
                    0.388,
                    [
                        "A8S1B5..", "b0R9A3B7", "R4A0W9B1", "..b7A9S0", "a9A7B1b0", "B1b8A0A9",
                    ],
                ),
            ],
        ),
        9 => (
            49_968_901,
            vec![
                pulse(
                    0.075,
                    [
                        "a1G8S0..", "R0b9..m3", "A9R4S2B1", "a2H8..B0", "S1A0b9M2", "m4G9..H0",
                    ],
                ),
                pulse(
                    0.405,
                    [
                        "B7R0R8A2", "b9R1S8A0", "..M3A9S8", "B4G1H9A7", "R8H3..B0", "S6G0a9H1",
                    ],
                ),
            ],
        ),
        // Renew the major charge, then change the limiting species and label.
        10 => (
            51_273_569,
            vec![
                pulse(
                    0.099,
                    [
                        "B9A1R7H4", "m3M4B1a8", "..S9a0M1", "B3R7S9W0", "m0S2G8A9", "A9b0R5..",
                    ],
                ),
                pulse(
                    0.109,
                    [
                        "R8a6A0m5", "S2B7B9M1", "a0B8R2S9", "R9G1H7S0", "B1m7a2M6", "A8B3S0m9",
                    ],
                ),
                pulse(
                    0.027,
                    [
                        "S1b3B9G4", "R7A2A0W8", "b9A1S7R0", "S0H8G2R9", "A8W2b7W3", "B1A6R9W0",
                    ],
                ),
            ],
        ),
        11 => (
            52_848_191,
            vec![
                pulse(
                    0.141,
                    [
                        "a9..m0M7", "G1R3B9..", "R0..H7A3", "..G4a9M0", "B5S2M8..", "..b0R9H1",
                    ],
                ),
                pulse(
                    0.031,
                    [
                        "W0....W8", "..W4W0..", "W7..W0..", "..W0..W9", "W2W9....", "..W5W0W4",
                    ],
                ),
                pulse(
                    0.118,
                    [
                        "M0S9a4..", "..M6M8R0", "B9H3..M6", "R8A0B3..", "M1..m7G9", "S0M3..A6",
                    ],
                ),
                pulse(
                    0.044,
                    [
                        "W8R0B6..", "..W3W0S9", "A2G9..W3", "S0B7A6..", "W9..W0H3", "R8W7..B0",
                    ],
                ),
            ],
        ),
        12 => (
            53_406_679,
            vec![
                pulse(
                    0.178,
                    [
                        "M0M3S9M1", "M6M2M9m5", "H0M7..M3", "m9M1R5M2", "M1H6m8B0", "M4M9M1M7",
                    ],
                ),
                pulse(
                    0.045,
                    [
                        "W9W0..W8", "W2..W0W4", "W7W0W8W0", "W0W9W1W7", "W8..W0W9", "W3W0W7W2",
                    ],
                ),
            ],
        ),
        // Isolate reacting material between replenishments on different axes.
        13 => (
            54_672_029,
            vec![
                pulse(
                    0.074,
                    [
                        "A0A4b9S3", "R9B0a6B7", "m0....M8", "..m3M6..", "........", "........",
                    ],
                ),
                pulse(
                    0.082,
                    [
                        "........", "........", "A8..R1M0", "M9B7..S3", "m0R5B4M9", "S3M8a6B1",
                    ],
                ),
                pulse(0.054, SEALED),
                pulse(
                    0.137,
                    [
                        "M7A9S0B3", "R3M6M1b8", "........", "........", "A9S0M3H7", "B0M9R4G1",
                    ],
                ),
                pulse(
                    0.021,
                    [
                        "W1B0R8a6", "S8W2W9A3", "..W5W9..", "W6....W3", "b1R9W5G0", "A8W0S7H9",
                    ],
                ),
            ],
        ),
        // Step between weak cofeeds and charges close to equilibrium.
        14 => (
            55_096_589,
            vec![
                pulse(
                    0.063,
                    [
                        "C1H7L4G0", "L9H0G6C2", "m5G0C8R2", "G7C4S1H3", "H3L0G9L5", "C6L4m0H2",
                    ],
                ),
                pulse(
                    0.084,
                    [
                        "G0L2H8C3", "S7G3L1H9", "C8G0H1L4", "L0H5m9G1", "R7H4L0G9", "H8m2G5L0",
                    ],
                ),
                pulse(
                    0.076,
                    [
                        "H7C0m2L9", "L3S0C6H8", "G5H9L4R0", "H9L4G1C3", "L0G7C9H3", "m4C1L9S0",
                    ],
                ),
                pulse(
                    0.076,
                    [
                        "L1G8C0m3", "H9C7G0L1", "S8L3H0G4", "m3G7C6R9", "G9C1H4L0", "G8L0R1C3",
                    ],
                ),
                pulse(
                    0.078,
                    [
                        "C9L2G4H8", "m1L5H9G3", "L5G7R4C8", "H0C2m8L4", "C4L9G0H7", "S0H8L3G2",
                    ],
                ),
            ],
        ),
        // Exchange which side of each edge receives a given reagent.
        15 => (
            56_823_167,
            vec![
                pulse(
                    0.146,
                    [
                        "B1A9a5B0", "A0B9b3A2", "a8B0B1A3", "b4A9a0B5", "A9b0..a4", "B1a8A4B0",
                    ],
                ),
                pulse(
                    0.128,
                    [
                        "a9B2B0A7", "B8a1A6B9", "B0A5a7b9", "A8B3b9A0", "B1A7W0B9", "A8B1b5A7",
                    ],
                ),
            ],
        ),
        16 => (
            57_471_491,
            vec![
                pulse(
                    0.094,
                    [
                        "S1m8M4..", "R8b2B0H9", "A0M9R4H1", "S9B0..A7", "G4A8b6..", "..S5m0A4",
                    ],
                ),
                pulse(
                    0.071,
                    [
                        "..M5R0B9", "B7S4..M3", "a4R9M1..", "G5..H2M8", "M0R5B8..", "H7M0..G8",
                    ],
                ),
                pulse(0.046, SEALED),
                pulse(
                    0.105,
                    [
                        "B9A0S2M7", "A0b9B3m5", "S4B8m0R2", "a8B0R6M9", "M3G9H0A4", "A7m1a9B5",
                    ],
                ),
                pulse(
                    0.014,
                    [
                        "A1B9R8W0", "B9A1a6W3", "R0a3W9S7", "B0A8S3W1", "W7H1G9B5", "B2W9B0A8",
                    ],
                ),
            ],
        ),
        // Four offset, partially wetted windows.
        17 => (
            58_267_503,
            vec![
                pulse(
                    0.064,
                    [
                        "..R8b0..", "M1....M9", "a4..S1..", "..M3..R0", "M6M1....", "....B0H4",
                    ],
                ),
                pulse(
                    0.099,
                    [
                        "a9M1....", "....R7B3", "M9....M0", "..S1m6..", "..H9..S0", "B1..M8..",
                    ],
                ),
                pulse(
                    0.091,
                    [
                        "R7..M0..", "..S3..a9", "....M8B2", "H3M9....", "A0....m7", "..M4B0..",
                    ],
                ),
                pulse(
                    0.112,
                    [
                        "....H2M7", "B6M0....", "..R8..b1", "M2..H8..", "..G9A3..", "m8....M0",
                    ],
                ),
            ],
        ),
        18 => (
            59_520_107,
            vec![
                pulse(
                    0.126,
                    [
                        "R8a9A2S0", "B4S0G8R9", "H3m0A1S7", "A7R9B5H0", "S3G8b1A9", "M1R9S0H6",
                    ],
                ),
                pulse(
                    0.098,
                    [
                        "W0W4W9..", "W6W1..W0", "W7..W4W0", "..W1W4W9", "W6W0W9..", "W4..W9W3",
                    ],
                ),
                pulse(
                    0.143,
                    [
                        "H0G9R1S8", "m8C3M6m0", "M1R8b0S9", "B9M0a8G1", "S8H1M4m0", "M0b4G9M2",
                    ],
                ),
                pulse(
                    0.049,
                    [
                        "G9H0S8R1", "W1M6W3W9", "W8S1a9R0", "A0W9b1H8", "R1G8W5W9", "W9a5H0W7",
                    ],
                ),
            ],
        ),
        // Repeated extraction followed by a final probe on selected patches.
        19 => (
            60_582_031,
            vec![
                pulse(
                    0.115,
                    [
                        "M0G3R9m1", "S8H0M2m9", "m4M0M7b1", "A3M8m5S0", "M9m7R0H6", "G0M1S9m4",
                    ],
                ),
                pulse(
                    0.109,
                    [
                        "W1W9W2W0", "W0W4W6W9", "W9W1W5W0", "W6W0W7W2", "W0W8W4W9", "W9W2W5W0",
                    ],
                ),
                pulse(
                    0.088,
                    [
                        "W0W0W0W0", "W0W0W0W0", "W0W0W0W0", "W0W0W0W0", "W0W0W0W0", "W0W0W0W0",
                    ],
                ),
                pulse(
                    0.095,
                    [
                        "W8..W0..", "..W2..W9", "W3....W7", "..W1W9..", "W0W5....", "....W9W1",
                    ],
                ),
            ],
        ),
        _ => panic!("unknown reproduction program {case}"),
    }
}
