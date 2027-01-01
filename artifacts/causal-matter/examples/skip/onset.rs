//! Prospective onset challenges. Start a fresh specimen for every case.
//! Listed bath concentrations are inputs. Crossing the bath threshold
//! does not imply that a cell reaches saturation during that exposure.

use causal_matter::mineral::{Pulse, Water};

pub const CASES: usize = 12;

const ALL: &[usize] = &[
    0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23,
];
const EVEN: &[usize] = &[0, 3, 4, 7, 8, 11, 12, 15, 16, 19, 20, 23];
const ODD: &[usize] = &[1, 2, 5, 6, 9, 10, 13, 14, 17, 18, 21, 22];
const LEFT: &[usize] = &[0, 1, 2, 3];
const RIGHT: &[usize] = &[4, 5, 6, 7];
const NEAR: &[usize] = &[0, 8, 16];
const FAR: &[usize] = &[7, 15, 23];
const WASH: [f64; 3] = [0.0; 3];

// Duration in thousandths of L²/D₀. Each patch gets a separate fresh
// reservoir, even when multiple patches have the same initial [a, b, t].
fn pulse(time: u16, groups: &[(&[usize], [f64; 3])]) -> Pulse {
    let mut p = Pulse::default();
    p.duration = f64::from(time) / 1000.0;
    for &(ports, [a, b, t]) in groups {
        for &i in ports {
            assert!(p.baths[i].is_none());
            p.baths[i] = Some(Water { a, b, t });
        }
    }
    p
}

pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    match case {
        // Uniform ramp through the equal-component equilibrium bath.
        0 => (
            0x41b6_7acf_e345_9a20,
            vec![
                pulse(45, &[(ALL, [0.125, 0.125, 0.0])]),
                pulse(45, &[(ALL, [0.145, 0.145, 0.0])]),
                pulse(45, &[(ALL, [0.150, 0.150, 1.0])]),
                pulse(45, &[(ALL, [0.168, 0.168, 0.0])]),
                pulse(45, &[(ALL, [0.190, 0.190, 0.0])]),
                pulse(45, &[(ALL, [0.210, 0.210, 0.0])]),
                pulse(30, &[]),
            ],
        ),
        // Complementary ramps at opposite corners, then wash only one.
        1 => (
            0xa0fd_9562_754b_3de1,
            vec![
                pulse(52, &[(NEAR, [0.39, 0.051, 0.2]), (FAR, [0.051, 0.39, 0.0])]),
                pulse(48, &[(NEAR, [0.39, 0.062, 0.3]), (FAR, [0.062, 0.39, 0.0])]),
                pulse(44, &[(NEAR, [0.39, 0.081, 0.5]), (FAR, [0.081, 0.39, 0.0])]),
                pulse(44, &[(NEAR, [0.39, 0.107, 0.8]), (FAR, [0.107, 0.39, 0.0])]),
                pulse(42, &[(NEAR, WASH)]),
                pulse(50, &[(NEAR, WASH)]),
            ],
        ),
        // Individually undersaturated checkerboards. Mixing can precipitate.
        2 => (
            0x7b33_56ed_fa92_19c8,
            vec![
                pulse(58, &[(EVEN, [0.23, 0.06, 0.0]), (ODD, [0.06, 0.23, 1.0])]),
                pulse(56, &[(EVEN, [0.29, 0.06, 0.0]), (ODD, [0.06, 0.29, 0.0])]),
                pulse(54, &[(EVEN, [0.35, 0.06, 0.0]), (ODD, [0.06, 0.35, 0.0])]),
                pulse(52, &[(EVEN, [0.05, 0.41, 1.0]), (ODD, [0.41, 0.05, 0.0])]),
                pulse(80, &[]),
            ],
        ),
        // One isolated port with long preload and a sudden counterfeed.
        3 => (
            0x2604_3b87_98fc_a52e,
            vec![
                pulse(125, &[(&[3], [0.69, 0.0, 0.0])]),
                pulse(65, &[(&[3], [0.0, 0.48, 1.0])]),
                pulse(83, &[(&[3], [0.0, 0.48, 0.0])]),
            ],
        ),
        // Unequal component ratios at equal bath products. Exchange ends.
        4 => (
            0x9183_e47f_2d69_84aa,
            vec![
                pulse(
                    43,
                    &[(LEFT, [0.30, 0.073, 0.0]), (RIGHT, [0.073, 0.30, 0.0])],
                ),
                pulse(
                    47,
                    &[(LEFT, [0.30, 0.075, 1.0]), (RIGHT, [0.075, 0.30, 0.0])],
                ),
                pulse(
                    51,
                    &[(LEFT, [0.30, 0.082, 0.0]), (RIGHT, [0.082, 0.30, 0.0])],
                ),
                pulse(
                    55,
                    &[(LEFT, [0.30, 0.115, 0.0]), (RIGHT, [0.115, 0.30, 0.0])],
                ),
                pulse(
                    75,
                    &[(LEFT, [0.115, 0.30, 0.0]), (RIGHT, [0.30, 0.115, 1.0])],
                ),
            ],
        ),
        // One long mixed exposure with lateral tracer sinks.
        5 => (
            0x65ca_d19b_0f27_44e6,
            vec![pulse(
                301,
                &[(EVEN, [0.34, 0.225, 0.95]), (ODD, [0.18, 0.32, 0.0])],
            )],
        ),
        // Short alternating replenishments on adjacent z quadrants.
        6 => (
            0xc5d9_309b_7a5e_08b1,
            vec![
                pulse(12, &[]),
                pulse(
                    32,
                    &[
                        (&[16, 20], [0.22, 0.09, 0.0]),
                        (&[18, 22], [0.08, 0.24, 0.2]),
                    ],
                ),
                pulse(29, &[(&[16, 20], [0.24, 0.105, 0.0])]),
                pulse(25, &[(&[18, 22], [0.115, 0.29, 0.5])]),
                pulse(21, &[(&[16, 20], [0.28, 0.145, 1.0])]),
                pulse(17, &[(&[18, 22], [0.155, 0.32, 0.0])]),
                pulse(13, &[(&[16, 20], [0.31, 0.18, 0.0])]),
                pulse(9, &[(&[18, 22], [0.205, 0.35, 0.0])]),
                pulse(5, &[(&[16, 18, 20, 22], [0.36, 0.25, 0.0])]),
                pulse(67, &[]),
                pulse(53, &[(&[16, 18, 20, 22], WASH)]),
            ],
        ),
        // A single abrupt feed followed by closed redistribution.
        7 => (
            0x0e84_fa15_37dc_929f,
            vec![
                pulse(
                    84,
                    &[
                        (&[0, 3, 4, 7], [0.375, 0.26, 0.7]),
                        (&[8, 12], [0.13, 0.29, 0.0]),
                    ],
                ),
                pulse(193, &[]),
            ],
        ),
        // Near-equilibrium preload, then a moving belt of enriched ports.
        8 => (
            0xf1b2_7cc8_8419_76db,
            vec![
                pulse(67, &[(ALL, [0.149, 0.149, 0.0])]),
                pulse(51, &[(ALL, [0.151, 0.151, 0.0])]),
                pulse(46, &[(&[0, 2, 8, 10], [0.245, 0.185, 1.0])]),
                pulse(41, &[(&[1, 3, 12, 14], [0.185, 0.245, 0.0])]),
                pulse(36, &[(&[5, 7, 13, 15], [0.265, 0.205, 0.0])]),
                pulse(31, &[(&[4, 6, 9, 11], [0.205, 0.265, 0.0])]),
                pulse(42, &[(LEFT, WASH), (RIGHT, WASH)]),
            ],
        ),
        // A strong deposition control with repeated dilute replacements.
        9 => (
            0x3d81_ea04_671a_f92c,
            vec![
                pulse(44, &[(EVEN, [0.62, 0.45, 0.0]), (ODD, [0.42, 0.57, 0.0])]),
                pulse(39, &[(EVEN, [0.62, 0.45, 1.0]), (ODD, [0.42, 0.57, 0.0])]),
                pulse(35, &[(ALL, WASH)]),
                pulse(39, &[(ALL, WASH)]),
                pulse(43, &[(ALL, WASH)]),
                pulse(47, &[(ALL, WASH)]),
                pulse(51, &[(ALL, WASH)]),
                pulse(55, &[(ALL, WASH)]),
            ],
        ),
        // Approach onset twice, separated by localized depletion.
        10 => (
            0x5982_bc67_0c34_28d5,
            vec![
                pulse(35, &[(NEAR, [0.164, 0.126, 0.0]), (FAR, [0.16, 0.14, 0.0])]),
                pulse(49, &[(NEAR, [0.21, 0.17, 0.0]), (FAR, [0.19, 0.165, 0.0])]),
                pulse(38, &[(NEAR, [0.25, 0.22, 0.8]), (FAR, [0.215, 0.19, 0.0])]),
                pulse(47, &[(NEAR, WASH), (FAR, [0.145, 0.145, 0.0])]),
                pulse(41, &[(NEAR, WASH), (FAR, [0.15, 0.15, 0.0])]),
                pulse(33, &[(NEAR, [0.16, 0.16, 0.0]), (FAR, [0.165, 0.165, 1.0])]),
                pulse(61, &[(NEAR, [0.22, 0.27, 0.0]), (FAR, [0.25, 0.22, 0.0])]),
            ],
        ),
        // Strong separated feeds switch across all seams, then tracer wash.
        11 => (
            0xe304_768b_1ad5_c679,
            vec![
                pulse(72, &[(EVEN, [0.93, 0.0, 0.0]), (ODD, [0.0, 0.79, 0.0])]),
                pulse(63, &[(EVEN, [0.0, 0.79, 0.0]), (ODD, [0.93, 0.0, 0.0])]),
                pulse(48, &[(LEFT, [0.0, 0.0, 1.0]), (RIGHT, WASH)]),
                pulse(59, &[(ALL, WASH)]),
                pulse(73, &[(ALL, WASH)]),
            ],
        ),
        _ => panic!("unknown onset case {case}"),
    }
}
