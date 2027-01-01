use causal_matter::mineral::{Pulse, Water};

pub const CASES: usize = 12;

/// Each mask has six hex digits, left to right -x, +x, -y, +y, -z, +z.
/// In each digit bit q selects quadrant q. The first chemical is A in
/// even cases and B in odd ones. The two feeds occupy distinct baths.
pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    const ALL: u32 = 0xff_ff_ff;
    let feed = |duration: f64, first: u32, second: u32, tracer: u32| {
        assert_eq!(first & second, 0);
        let (a, b) = if case.is_multiple_of(2) {
            (first, second)
        } else {
            (second, first)
        };
        let mut pulse = Pulse {
            duration,
            ..Pulse::default()
        };
        for (p, bath) in pulse.baths.iter_mut().enumerate() {
            let bit = 1 << (20 - 4 * (p / 4) + p % 4);
            if (a | b) & bit != 0 {
                *bath = Some(Water {
                    a: f64::from(a & bit != 0),
                    b: f64::from(b & bit != 0),
                    t: f64::from(tracer & bit != 0),
                });
            }
        }
        pulse
    };
    match case {
        // Uniform preload, brief reversal on the entire surface.
        0 => (
            0x68a9_21f3,
            vec![feed(0.259, ALL, 0, 0), feed(0.068, 0, ALL, 0)],
        ),
        // Fill from the channel and bore faces, leaving the y walls reflecting.
        1 => (
            0xdb67_048a_23cf_7e11,
            vec![
                feed(0.298, 0xff_00_ff, 0, 0xf0_00_0f),
                feed(0.287, 0, ALL, 0),
            ],
        ),
        // One replenishment of the same species before a sharp switch.
        2 => (
            0x1f86_2995_aa50,
            vec![
                feed(0.218, 0x99_ff_66, 0, 0),
                feed(0.118, ALL, 0, 0x66_00_99),
                feed(0.037, 0, ALL, ALL),
            ],
        ),
        // Exchange checkerboards, then keep both reagents supplied.
        3 => (
            0xfc2d_108c,
            vec![
                feed(0.196, 0x96_96_96, 0, 0x90_90_90),
                feed(0.128, 0x69_69_69, 0, 0),
                feed(0.104, 0, 0x96_96_96, 0),
                feed(0.238, 0x96_96_96, 0x69_69_69, 0x06_06_06),
            ],
        ),
        // Counterfeed rotates around opposed pairs of faces.
        4 => (
            0x06ad_d78b_3294_fa22,
            vec![
                feed(0.202, ALL, 0, 0),
                feed(0.048, 0, 0xff_00_00, 0),
                feed(0.076, 0, 0x00_00_ff, 0),
                feed(0.101, 0, 0x00_ff_00, 0),
                feed(0.175, 0x00_00_ff, 0xff_ff_00, 0),
            ],
        ),
        // Refill across y, then switch the three sets of walls separately.
        5 => (
            0x831d_0be2_3fb7,
            vec![
                feed(0.225, 0x33_ff_cc, 0, 0x00_ff_00),
                feed(0.107, 0xcc_ff_33, 0, 0xcc_00_33),
                feed(0.095, 0, 0xff_00_ff, 0),
                feed(0.063, 0, 0x00_ff_00, 0x00_f0_00),
                feed(0.070, 0, ALL, 0),
            ],
        ),
        // First load through three adjacent faces, then their opposites.
        6 => (
            0x29a7_c231_01bd_ca71,
            vec![
                feed(0.170, 0xf0_f0_f0, 0, 0),
                feed(0.081, 0x0f_0f_0f, 0, 0),
                feed(0.058, 0x99_66_ff, 0, 0),
                feed(0.063, 0, 0xf0_f0_f0, 0),
                feed(0.029, 0, 0x0f_0f_0f, 0),
                feed(0.066, 0, ALL, 0),
                feed(0.100, 0x66_99_00, 0x99_66_ff, 0),
            ],
        ),
        // Repeatedly refresh the loading baths, then sweep diagonal pairs.
        7 => (
            0x57e0_48b5,
            vec![
                feed(0.180, ALL, 0, 0x99_99_99),
                feed(0.090, 0xff_99_99, 0, 0),
                feed(0.122, 0xff_66_66, 0, 0),
                feed(0.064, 0, 0x99_99_99, 0x99_00_00),
                feed(0.034, 0, 0x66_66_66, 0x00_66_00),
                feed(0.080, 0, 0x96_69_96, 0x00_00_96),
                feed(0.043, 0, 0x69_96_69, 0),
                feed(0.059, 0, ALL, 0),
            ],
        ),
        // Initial load confined to the x < 1/2 side of the body.
        8 => (
            0x6f45_e816_f39a_1058,
            vec![
                feed(0.346, 0xf0_55_55, 0, 0xf0_00_00),
                feed(0.121, 0, 0x0f_aa_aa, 0x0f_00_00),
                feed(0.169, 0, 0xff_55_55, 0),
            ],
        ),
        // Reverse both the x-channel mouths and the vertical bores.
        9 => (
            0xab11_1f89_2807,
            vec![
                feed(0.209, 0x99_00_ff, 0, 0),
                feed(0.121, 0x99_ff_ff, 0, 0),
                feed(0.078, 0, 0x99_00_ff, 0),
                feed(0.070, 0x99_00_ff, 0x66_ff_00, 0),
                feed(0.118, 0x66_ff_00, 0x99_00_ff, 0),
            ],
        ),
        // Many replacements before a single counterfeed.
        10 => (
            0x95cf_3130_0d53_aef4,
            vec![
                feed(0.196, 0x66_99_ff, 0, 0),
                feed(0.100, 0x99_ff_66, 0, 0x99_00_00),
                feed(0.066, 0xff_66_99, 0, 0),
                feed(0.058, 0x55_55_55, 0, 0),
                feed(0.046, 0xaa_aa_aa, 0, 0xaa_aa_aa),
                feed(0.041, ALL, 0, 0),
                feed(0.036, ALL, 0, ALL),
                feed(0.110, 0, ALL, 0),
            ],
        ),
        // Long reaction with stripe direction and source assignments changing.
        11 => (
            0xc252_9623,
            vec![
                feed(0.177, ALL, 0, 0x00_ff_00),
                feed(0.142, 0, 0x3c_c3_5a, 0),
                feed(0.174, 0x5a_a5_c3, 0xa5_5a_3c, 0),
                feed(0.194, 0xc3_3c_a5, 0x3c_c3_5a, 0x00_00_ff),
            ],
        ),
        _ => panic!("unknown preload case"),
    }
}
