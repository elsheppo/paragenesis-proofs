//! Finite baths specified in physical time and face quadrants only.
//! Each program starts in a clean specimen. Unlisted quadrants reflect.

use causal_matter::mineral::{Pulse, Water, PATCHES};

pub const CASES: usize = 10;

// Each triple is [A, B, tracer].
type Feed = [f64; 3];
const A: Feed = [1.0, 0.0, 0.0];
const AT: Feed = [1.0, 0.0, 1.0];
const B: Feed = [0.0, 1.0, 0.0];
const BT: Feed = [0.0, 1.0, 1.0];
const DYE: Feed = [0.0, 0.0, 1.0];
const RINSE: Feed = [0.0; 3];

fn all(duration: f64, [a, b, t]: Feed) -> Pulse {
    Pulse {
        duration,
        baths: [Some(Water { a, b, t }); PATCHES],
    }
}

fn expose(duration: f64, groups: &[(&[usize], Feed)]) -> Pulse {
    let mut pulse = Pulse {
        duration,
        ..Pulse::default()
    };
    for &(patches, [a, b, t]) in groups {
        for &p in patches {
            assert!(pulse.baths[p].is_none());
            pulse.baths[p] = Some(Water { a, b, t });
        }
    }
    pulse
}

pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    // Nominal longitudinal and transverse channel mouths.
    const MOUTHS: &[usize] = &[0, 3, 4, 7, 8, 9, 14, 15];
    const FLANKS: &[usize] = &[1, 2, 5, 6, 10, 11, 12, 13];
    const EVEN: &[usize] = &[0, 3, 5, 6, 8, 11, 13, 14, 16, 19, 21, 22];
    const ODD: &[usize] = &[1, 2, 4, 7, 9, 10, 12, 15, 17, 18, 20, 23];

    match case {
        // Reverse every concentration gradient in one switch.
        0 => (1069, vec![all(0.223, AT), all(0.019, B)]),

        // Paint a thin tracer layer at channel entrances, then strip it.
        1 => (
            8191,
            vec![
                all(0.382, B),
                expose(0.006, &[(MOUTHS, BT), (FLANKS, RINSE)]),
                expose(0.028, &[(MOUTHS, [1.0, 0.47, 0.0]), (FLANKS, AT)]),
                expose(0.007, &[(MOUTHS, RINSE), (FLANKS, DYE)]),
            ],
        ),

        // Three patches share the low corner. Sample each side separately.
        2 => (
            25717,
            vec![
                expose(0.202, &[(&[0, 8, 16], AT)]),
                expose(0.021, &[(&[0, 8, 16], [0.61, 1.0, 0.0])]),
                expose(0.025, &[(&[0], B), (&[8], RINSE), (&[16], BT)]),
            ],
        ),

        // Split each z bore at y = 1/2. The split reverses between faces.
        3 => (
            53239,
            vec![
                expose(0.316, &[(&[16, 17, 22, 23], B)]),
                expose(
                    0.011,
                    &[(&[16, 17, 22, 23], BT), (&[18, 19, 20, 21], RINSE)],
                ),
                expose(0.056, &[(&[16, 17, 22, 23], A), (&[18, 19, 20, 21], AT)]),
            ],
        ),

        // Refresh opposite checkerboards in quick succession.
        4 => (
            64817,
            vec![
                expose(0.237, &[(EVEN, AT), (ODD, [0.26, 0.0, 0.0])]),
                expose(0.014, &[(EVEN, RINSE), (ODD, AT)]),
                expose(0.015, &[(ODD, B), (EVEN, [0.38, 1.0, 1.0])]),
                expose(0.027, &[(EVEN, B), (ODD, [0.38, 1.0, 1.0])]),
                expose(0.022, &[(EVEN, DYE), (ODD, RINSE)]),
            ],
        ),

        // Feed the lower half of the side walls and the floor. Leave the
        // floor sealed during the second exposure to separate edge effects.
        5 => (
            117193,
            vec![
                expose(0.197, &[(&[0, 1, 4, 5, 8, 9, 12, 13, 16, 17, 18, 19], B)]),
                expose(0.079, &[(&[0, 1, 4, 5, 8, 9, 12, 13], [1.0, 0.19, 1.0])]),
            ],
        ),

        // Enrich one end of both x channels. Drive dye in from the other end.
        6 => (
            131101,
            vec![
                expose(0.266, &[(&[0, 1, 2, 3], A)]),
                expose(0.059, &[(&[0, 3], AT), (&[1, 2], RINSE)]),
                expose(0.044, &[(&[0, 3], [0.5, 1.0, 0.0]), (&[1, 2], B)]),
                expose(0.060, &[(&[0, 1, 2, 3], RINSE), (&[4, 5, 6, 7], DYE)]),
            ],
        ),

        // Invert the contrast between channel mouths and slower material.
        7 => (
            381439,
            vec![
                all(0.210, BT),
                expose(0.009, &[(MOUTHS, RINSE), (FLANKS, B)]),
                expose(0.023, &[(FLANKS, [1.0, 0.63, 0.0])]),
                expose(0.045, &[(MOUTHS, AT), (FLANKS, A)]),
                expose(0.076, &[(MOUTHS, RINSE), (FLANKS, DYE)]),
            ],
        ),

        // Keep the two ends of a body diagonal chemically similar but label
        // only one. Follow the counterfeed with a change of sampling axis.
        8 => (
            730241,
            vec![
                expose(0.398, &[(&[0, 8, 16], AT), (&[7, 15, 23], A)]),
                expose(0.052, &[(&[0, 8, 16, 7, 15, 23], [0.32, 1.0, 0.0])]),
                expose(0.049, &[(&[2, 5, 10, 13, 18, 21], BT)]),
                expose(0.108, &[(&[8, 9, 10, 11], RINSE), (&[12, 13, 14, 15], DYE)]),
            ],
        ),

        // After a global load, renew A on alternating pairs of faces.
        // Wash every patch twice before tracing the vertical bores.
        9 => (
            1000003,
            vec![
                all(0.372, B),
                all(0.068, BT),
                expose(0.040, &[(&[0, 1, 2, 3, 4, 5, 6, 7], A)]),
                expose(0.042, &[(&[8, 9, 10, 11, 12, 13, 14, 15], A)]),
                all(0.077, RINSE),
                all(0.061, RINSE),
                expose(
                    0.067,
                    &[(&[16, 17, 18, 19], DYE), (&[20, 21, 22, 23], RINSE)],
                ),
            ],
        ),
        _ => panic!("unknown counterfeed program {case}"),
    }
}
