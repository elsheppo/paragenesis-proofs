//! A clean specimen for each program. The first ten end with sustained
//! supply and the next ten use repeated changes of finite reservoirs.

use causal_matter::mineral::{Pulse, Water};

pub const CASES: usize = 20;
const CLOSED: [&str; 6] = ["...."; 6];

// Each string gives four quadrants in reference order on one face.
// The six faces run -x, +x, -y, +y, -z, +z. Each byte of dye labels
// the corresponding face, high pair of bits first, in thirds of full
// concentration. Dots seal their quadrant and ignore its dye label.
fn pulse(duration: f64, faces: [&str; 6], dye: u64) -> Pulse {
    assert_eq!(dye >> 48, 0);
    let mut pulse = Pulse {
        duration,
        ..Pulse::default()
    };
    for (f, row) in faces.iter().enumerate() {
        assert_eq!(row.len(), 4);
        for (q, code) in row.bytes().enumerate() {
            let [a, b] = match code {
                b'.' => continue,
                b'W' => [0.0, 0.0],
                b'A' => [1.0, 0.0],
                b'B' => [0.0, 1.0],
                b'a' => [0.87, 0.0],
                b'b' => [0.0, 0.74],
                b'M' => [1.0, 1.0],
                b'P' => [0.81, 0.92],
                b'T' => [0.93, 0.64],
                b'F' => [0.57, 0.78],
                b'C' => [0.31, 0.32],
                b'H' => [0.66, 0.51],
                b'Q' => [0.46, 0.47],
                b'R' => [0.95, 0.22],
                b'S' => [0.25, 0.90],
                _ => panic!("unknown reagent code {}", char::from(code)),
            };
            let patch = 4 * f + q;
            let t = ((dye >> (46 - 2 * patch)) & 3) as f64 / 3.0;
            pulse.baths[patch] = Some(Water { a, b, t });
        }
    }
    pulse
}

pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    match case {
        // Keep reagents on opposite sides of the horizontal midplane
        // and then on opposite sides of an inclined plane.
        0 => (
            0x7c12_0a61_bc39_802d,
            vec![pulse(
                0.417,
                ["AABb", "a.BB", "aA.b", "A.BB", "AAa.", "BbBB"],
                0x1b_e0_61_4b_e8_36,
            )],
        ),
        1 => (
            0xc185_33e0_4fb7_1a03,
            vec![pulse(
                0.536,
                ["ABbB", "Aa.B", "aABa", "Ba.b", "A.bA", "bABB"],
                0x96_c3_b1_61_7a_3c,
            )],
        ),
        // Heavy deposition and a small number of isolated inlets.
        2 => (
            0x12aa_714f_a36b_d893,
            vec![pulse(
                0.482,
                ["MMMM", "MPMM", "MMMT", "MMMM", "M.MF", "WMMM"],
                0x39_e2_83_1b_f0_63,
            )],
        ),
        3 => (
            0x3579_d162_cc48_0f57,
            vec![pulse(
                0.374,
                ["..M.", ".M.P", "T..M", "..P.", "M...", ".M.F"],
                0x2d_26_c7_b8_c1_37,
            )],
        ),
        4 => (
            0xd8f6_8590_7342_e931,
            vec![pulse(
                0.458,
                ["QSRa", "HTbF", "bAH.", "P.WT", "QSaB", "FRQW"],
                0x2e_16_c9_74_1b_98,
            )],
        ),
        // Exchange sides after a single charge.
        5 => (
            0x41c6_5fe3_817a_b507,
            vec![
                pulse(
                    0.073,
                    ["aAAa", "BbBB", "aBAB", "A.aB", "aBAb", "Aba."],
                    0xc9_4e_a7_1f_80_6b,
                ),
                pulse(
                    0.455,
                    ["B.bB", "AaAA", "BabA", "B.bA", "BAWa", "bAB."],
                    0x36_b1_58_e0_4f_94,
                ),
            ],
        ),
        6 => (
            0x9162_a538_b84d_c603,
            vec![
                pulse(
                    0.026,
                    ["R.HS", ".P.b", "SMA.", ".B.a", "..FM", "T..A"],
                    0x53_3e_b1_27_1b_a4,
                ),
                pulse(
                    0.054,
                    ["W.M.", "aWB.", "T.PF", "A.HS", "SR.W", ".M.A"],
                    0xe3_0b_c4_1d_67_38,
                ),
                pulse(
                    0.347,
                    ["Fa.B", ".aSF", "RMT.", "B..P", "AWMS", "Pa.B"],
                    0x0f_3b_e1_65_b2_49,
                ),
            ],
        ),
        // Pause bath exchange, then rinse before the final refill.
        7 => (
            0xf01e_83d1_acb2_4579,
            vec![
                pulse(
                    0.038,
                    ["MRAP", "QSBR", "MA..", "bRPH", "FRS.", ".MAb"],
                    0x71_d2_b6_38_3d_83,
                ),
                pulse(0.022, CLOSED, 0),
                pulse(
                    0.035,
                    ["WWW.", "W.W.", "W.WW", ".WW.", "WWW.", ".W.W"],
                    0x2c_40_8b_1c_38_21,
                ),
                pulse(
                    0.501,
                    ["ARSP", "PHbB", "BSAT", "PM.F", "Sa.b", "aRQB"],
                    0xd8_a7_73_83_60_3a,
                ),
            ],
        ),
        8 => (
            0x020b_e63f_d7ac_4913,
            vec![
                pulse(
                    0.101,
                    ["CQQF", "CHQW", "R.SQ", "QHT.", "CQaC", "bCHQ"],
                    0xb6_13_9c_3a_63_b2,
                ),
                pulse(
                    0.558,
                    ["b.aA", "ABB.", "BRSa", "a.BT", "PRbA", "BASH"],
                    0x86_fc_1a_b3_17_6d,
                ),
            ],
        ),
        9 => (
            0x69b2_c41e_f573_1387,
            vec![
                pulse(
                    0.046,
                    ["PSF.", "R..a", "bTMQ", "HSA.", ".MaT", "a.BP"],
                    0xd2_1b_97_08_3d_52,
                ),
                pulse(
                    0.035,
                    ["RMTP", "aAB.", "P.Wa", ".BSR", "WbSR", "F.HW"],
                    0x4b_8c_a1_3e_1b_b7,
                ),
                pulse(
                    0.013,
                    ["BWaT", "WSaP", ".M..", ".RAW", "P..a", "b..S"],
                    0x8f_63_a3_39_c2_91,
                ),
                pulse(
                    0.381,
                    ["P..M", "a.MS", "..PT", "MR..", ".F.P", "..MB"],
                    0x75_8e_a6_34_17_d9,
                ),
            ],
        ),
        // Short terminal changes following different substantial charges.
        10 => (
            0x5cda_0439_2f7b_c967,
            vec![
                pulse(
                    0.141,
                    ["RFaB", "H.PS", "bMaR", "APTB", "RB.a", "a.SM"],
                    0xab_32_64_92_1b_27,
                ),
                pulse(
                    0.107,
                    ["SaRP", "BMTQ", "AHBS", "F.Pa", "RMBT", "BHaM"],
                    0x69_0e_4b_f3_1a_b7,
                ),
                pulse(
                    0.041,
                    ["RbSW", "AWFC", "BQAR", "T.Wb", "SWAF", "AHbW"],
                    0x96_f1_b4_0c_e5_48,
                ),
            ],
        ),
        11 => (
            0x8074_df39_2dae_f151,
            vec![
                pulse(
                    0.098,
                    ["M..W", "S.RF", "..bP", "AMPB", "Ta.H", "S..A"],
                    0x72_eb_1e_31_da_62,
                ),
                pulse(
                    0.033,
                    ["WM..", "B.AW", "AP..", "WWW.", "Wb..", "a..W"],
                    0xcf_36_90_c1_67_48,
                ),
                pulse(
                    0.139,
                    ["MMPS", "MRaB", "SBAF", "AbMM", "a.RH", "MMS."],
                    0x33_cc_b2_61_38_79,
                ),
                pulse(
                    0.017,
                    ["WWWR", "WSbA", "RABT", "BaWW", "b.SQ", "WWR."],
                    0xcc_33_4d_9e_c7_86,
                ),
            ],
        ),
        12 => (
            0xb3d9_1496_cf70_15a1,
            vec![
                pulse(
                    0.074,
                    ["FAMP", "BR.S", "ASbA", "RH.B", "BP..", ".aSM"],
                    0x83_34_e2_5f_b1_1b,
                ),
                pulse(
                    0.112,
                    ["S.RT", "aBW.", "MPAW", "F.SA", "H.Pb", "bAM."],
                    0x1b_23_b1_59_e4_07,
                ),
                pulse(0.052, CLOSED, 0),
                pulse(
                    0.108,
                    ["MAAP", "a.RM", "BSAB", "BAST", "SRaM", "TMPB"],
                    0x2f_43_9c_6c_74_13,
                ),
                pulse(
                    0.032,
                    ["WBB.", "b.SW", "ARBA", ".BRF", "RaBW", "FWWA"],
                    0xd0_bc_63_93_8b_ec,
                ),
            ],
        ),
        13 => (
            0x4f3b_c06d_b810_948d,
            vec![
                pulse(
                    0.188,
                    ["MMTF", "FMPM", "PMMH", "MPMT", "aMSM", "RMPM"],
                    0xc6_8d_1e_73_2d_e9,
                ),
                pulse(
                    0.047,
                    ["W.WW", "WW.W", "W.W.", ".W.W", "WWW.", ".WWW"],
                    0x29_63_c1_0f_c2_16,
                ),
            ],
        ),
        // Regular renewals with unequal mixtures on successive faces.
        14 => (
            0x3812_b7a4_de9f_5115,
            vec![
                pulse(
                    0.075,
                    ["RSQH", "C.TQ", "TFC.", "F.QC", "HFPC", "QP.C"],
                    0x64_81_e8_63_a5_2f,
                ),
                pulse(
                    0.067,
                    ["FHQ.", "T.FP", "R.CS", "QHCP", "AQaH", "RSQC"],
                    0xd1_27_0b_a3_67_93,
                ),
                pulse(
                    0.088,
                    [".PQH", "HFC.", "SRWQ", "P..C", "CQRH", "HaBF"],
                    0xbb_82_65_a2_0c_97,
                ),
                pulse(
                    0.096,
                    ["RQSP", "TQWC", "BC.H", "T.FC", "RP.C", "S.CT"],
                    0xa4_68_36_d1_8f_63,
                ),
            ],
        ),
        15 => (
            0x7a65_b9f2_0e4d_3191,
            vec![
                pulse(
                    0.105,
                    ["B..M", "PM.S", "TRB.", "a..A", "M..F", ".BaR"],
                    0x88_1f_65_63_e8_27,
                ),
                pulse(
                    0.115,
                    [".AP.", "..aR", "...M", ".SB.", ".Aa.", "H..b"],
                    0x34_a6_71_0c_28_93,
                ),
                pulse(
                    0.112,
                    ["A..S", "FB.P", "HaR.", "B..b", "b..R", ".MPT"],
                    0x72_b1_4c_e8_82_36,
                ),
                pulse(
                    0.069,
                    [".WM.", "..WT", "...W", ".WW.", ".WT.", "W..W"],
                    0x24_65_d1_36_2c_c3,
                ),
            ],
        ),
        // Remove every bath during the middle of the program.
        16 => (
            0x214b_9a73_865e_d107,
            vec![
                pulse(
                    0.057,
                    ["BASR", "PHa.", "S.QM", "RPA.", "TSBA", "H.PR"],
                    0x9e_84_57_b0_6c_26,
                ),
                pulse(
                    0.094,
                    ["PaSB", "T.FB", "WPH.", "a.SB", "MB.H", "RaMP"],
                    0xe5_39_93_23_6b_8c,
                ),
                pulse(0.067, CLOSED, 0),
                pulse(
                    0.072,
                    ["WS.Q", "HAMT", "WRaB", "BWW.", "ST.P", "aB.W"],
                    0xc2_9e_72_48_23_8c,
                ),
                pulse(
                    0.095,
                    ["SaWB", "W.BT", "MR.W", "FMT.", ".WMH", "WR.a"],
                    0xae_12_8b_31_9c_24,
                ),
            ],
        ),
        17 => (
            0xa8c2_f617_b9ed_405b,
            vec![
                pulse(
                    0.131,
                    ["AAab", "B.bB", "BBAa", "aA.B", ".aBB", "bBaa"],
                    0xfe_34_0b_8d_36_7b,
                ),
                pulse(
                    0.139,
                    ["b.BB", "aAAa", "Aa.B", "BBaA", "Ab.a", "AAbB"],
                    0x13_e7_c1_49_9a_b1,
                ),
            ],
        ),
        18 => (
            0x0837_4edf_c650_9b17,
            vec![
                pulse(
                    0.069,
                    ["AMA.", "TR.S", "..MB", "R..B", "ABSR", "Sa.."],
                    0xeb_80_c3_89_13_d4,
                ),
                pulse(
                    0.051,
                    ["abPB", "HRaQ", "F.AC", "BSMT", ".aAM", "bTPF"],
                    0x62_87_2e_83_19_72,
                ),
                pulse(
                    0.043,
                    ["W..W", "WW.W", "W.W.", ".W.W", ".W.W", "..WW"],
                    0xca_61_b0_32_01_f4,
                ),
                pulse(
                    0.109,
                    ["PMSB", "MA.R", "PbSP", "HMA.", "AaTB", "SBTM"],
                    0x6c_43_8b_6a_4d_3b,
                ),
                pulse(
                    0.035,
                    ["WWRA", "WB.S", "WaRW", "FWB.", "BbFA", "RAFW"],
                    0x93_bc_74_95_b2_c4,
                ),
            ],
        ),
        19 => (
            0x6339_51ef_2b81_cda7,
            vec![
                pulse(
                    0.097,
                    ["SPPH", "TM.M", "PMPM", "HPPM", "bPRM", "SaTP"],
                    0x2f_63_a2_1c_c1_c7,
                ),
                pulse(
                    0.078,
                    ["CWWQ", "W.WW", "WWCW", "WW.W", ".WCW", "W.WC"],
                    0x82_21_0d_92_36_43,
                ),
                pulse(0.141, ["WWWW", "WWWW", "WWWW", "WWWW", "WWWW", "WWWW"], 0),
                pulse(
                    0.084,
                    ["P..W", ".W.R", "W.W.", "b.WW", "..Sa", "AW.."],
                    0xe0_33_4e_43_97_2d,
                ),
            ],
        ),
        _ => panic!("unknown falsification program {case}"),
    }
}
