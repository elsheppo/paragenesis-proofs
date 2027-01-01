//! Finite, independently replaced baths. The first ten programs end with
//! a long exposure. The other ten use shorter, repeated exposures.

use causal_matter::mineral::{Pulse, Water};

pub const CASES: usize = 20;

// Each row lists -x, +x, -y, +y, -z, +z. Within a face, read quadrants
// in patch order. Lowercase a, b and m label the corresponding feed.
// Every symbol specifies a separate reservoir. A dot seals the patch.
fn pulse(duration: f64, faces: [&str; 6]) -> Pulse {
    let mut exposure = Pulse {
        duration,
        ..Pulse::default()
    };
    for (face, row) in faces.iter().enumerate() {
        assert_eq!(row.len(), 4);
        for (quadrant, symbol) in row.bytes().enumerate() {
            let [a, b, t] = match symbol {
                b'.' => continue,
                b'W' => [0.0, 0.0, 0.0],
                b'T' => [0.0, 0.0, 1.0],
                b'A' => [1.0, 0.0, 0.0],
                b'a' => [1.0, 0.0, 1.0],
                b'B' => [0.0, 1.0, 0.0],
                b'b' => [0.0, 1.0, 1.0],
                b'M' => [1.0, 1.0, 0.0],
                b'm' => [1.0, 1.0, 1.0],
                b'R' => [1.0, 0.36, 0.27],
                b'S' => [0.39, 0.97, 0.68],
                b'G' => [0.51, 0.52, 0.43],
                b'Q' => [0.25, 0.26, 0.93],
                b'L' => [0.14, 0.15, 0.07],
                _ => panic!("unknown bath {}", char::from(symbol)),
            };
            exposure.baths[4 * face + quadrant] = Some(Water { a, b, t });
        }
    }
    exposure
}

pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    match case {
        // Single charges. Opposed faces, an isolated set of mixed patches,
        // near-total loading, competing ports and a dilute background.
        0 => (
            93_071,
            vec![pulse(
                0.391,
                ["AAaA", "BbBB", "aA.A", "BBBb", "BaAA", "bB.B"],
            )],
        ),
        1 => (
            145_693,
            vec![pulse(
                0.453,
                ["M..m", "..M.", ".M..", "....", "m.M.", "...M"],
            )],
        ),
        2 => (
            208_771,
            vec![pulse(
                0.547,
                ["mMMM", "MmMm", "MMRM", "mMMM", "MMMm", "MSmM"],
            )],
        ),
        3 => (
            367_229,
            vec![pulse(
                0.334,
                ["SRA.", "RBSb", "BARS", "bW.R", "aSB.", "AaBS"],
            )],
        ),
        4 => (
            579_941,
            vec![pulse(
                0.508,
                ["GQ.G", "QGLG", "GGQG", "LGGR", "G.GS", "GQGG"],
            )],
        ),
        // Short initial exposures. Invert the opposing feeds, interrupt
        // deposition, or shift the active contact to different patches.
        5 => (
            913_219,
            vec![
                pulse(0.092, ["BB.B", "aAAA", "AaaA", "bB.B", "BMBb", "AaAR"]),
                pulse(0.402, ["Aa.A", "BbBB", "BBbB", "aA.A", "AWAa", "BbBS"]),
            ],
        ),
        6 => (
            1_304_957,
            vec![
                pulse(0.038, ["M..m", "mMM.", "..SR", "MM..", "BbaA", "AaBB"]),
                pulse(0.029, ["W..T", "WWW.", "...W", "TT..", "W.WW", "T.WW"]),
                pulse(0.483, [".RR.", "Sm.S", "AA.B", ".Aab", "AaBB", "bBAA"]),
            ],
        ),
        7 => (
            1_621_561,
            vec![
                pulse(0.026, ["AaB.", "BM.a", "SB.R", "a.RM", "MAaB", "S.B."]),
                pulse(0.041, ["bW.R", "AM.b", "AS.B", "R.WB", "BA.b", "R.S."]),
                pulse(0.028, ["....", "....", "....", "....", "....", "...."]),
                pulse(0.356, ["RSm.", ".mAB", "MaM.", "MMS.", "RRm.", "bMBM"]),
            ],
        ),
        8 => (
            2_258_297,
            vec![
                pulse(0.082, ["m.A.", ".B.S", "ab..", "..bR", "A..M", ".S.."]),
                pulse(0.529, ["a.BB", "AAA.", "B..A", "bB..", ".b.a", "A..B"]),
            ],
        ),
        9 => (
            2_841_319,
            vec![
                pulse(0.045, ["mSRA", "R.Sb", "BAAB", "B.bS", ".RAA", "Sm.M"]),
                pulse(0.056, ["WWWW", "W.WW", "WWWW", "W.WW", ".WWW", "WW.W"]),
                pulse(0.441, ["G.AS", "RaSQ", "Sa.W", "GSRB", "a..R", "SGBS"]),
            ],
        ),
        // Shorter sequences. Rotate supply and tracer labels independently.
        10 => (
            3_196_873,
            vec![
                pulse(0.075, ["aBRB", "BSaA", "SbRA", "ASbB", ".a.B", "Bb.A"]),
                pulse(0.059, ["SBAa", "ARbB", "BbAS", "BaRA", ".B.A", "Aa.B"]),
                pulse(0.072, ["WmAR", "TbSA", "BaBS", "aBRB", ".M.S", "aA.W"]),
                pulse(0.058, ["aBSW", "bRAT", "AaBR", "bBSA", ".S.M", "bB.T"]),
                pulse(0.093, ["BmWa", "RmSa", "BSSB", "aRGA", ".R.A", "AB.b"]),
            ],
        ),
        // Dense loading beside a few open sinks, then exchange their roles.
        11 => (
            4_130_017,
            vec![
                pulse(0.103, ["MmWM", "MMMm", "WTMM", "MM.M", "MmMM", "TWmM"]),
                pulse(0.137, ["WWmW", "WTWW", "RSWT", "WTMW", "WW.W", "MmWW"]),
            ],
        ),
        // Narrow mixed contacts and successively wider extractions.
        12 => (
            4_918_069,
            vec![
                pulse(0.083, [".Mm.", "R..S", ".b.A", "S.R.", "A..B", "..m."]),
                pulse(0.085, [".SM.", "M..R", ".B.a", "R.S.", "B..A", "..M."]),
                pulse(0.062, [".WT.", "W..W", ".W.W", "T.W.", "W..T", "..W."]),
                pulse(0.054, ["WWTW", "WTWW", ".WWT", "WWW.", "WWW.", ".TWW"]),
                pulse(0.120, ["WWWW", "WWWW", "WWWW", "WWWW", "WWWW", "WWWW"]),
            ],
        ),
        // Shift between adjacent face pairs, leaving the last pair sealed.
        13 => (
            5_654_357,
            vec![
                pulse(0.097, ["SRmA", "....", "MBbG", "....", "....", "...."]),
                pulse(0.072, ["....", "....", "....", "BbRA", "SmAM", "...."]),
                pulse(0.082, ["....", "BMmS", "aGMR", "....", "....", "...."]),
                pulse(0.114, ["RaAB", "....", "....", "....", "....", "BSMb"]),
            ],
        ),
        // Mix near-saturation receivers with fresh concentrated sources.
        14 => (
            6_328_223,
            vec![
                pulse(0.128, ["GRQG", "SQGL", "LQSG", "GQRR", "GQLS", "LQQM"]),
                pulse(0.071, ["LQSG", "RGGL", "QGQL", "LRGS", "LQSR", "QQGL"]),
                pulse(0.123, ["QSGR", "GLQG", "LSQR", "RGLQ", "GLGS", "LGMQ"]),
            ],
        ),
        // Interrupt repeated A-rich exposures, then make A limiting.
        15 => (
            7_420_553,
            vec![
                pulse(0.073, ["RaAR", "AR.R", "RmRA", "ABaR", "ARBR", ".RBA"]),
                pulse(0.081, ["aRMR", "RaAR", ".RAA", "RRaB", "RBRa", ".BaR"]),
                pulse(0.071, ["....", "....", "....", "....", "....", "...."]),
                pulse(0.069, ["SbBS", "BS.S", "SMSB", "BAbS", "BSAS", ".SAB"]),
                pulse(0.083, ["SMbS", "SbBS", ".SBB", "SSbA", "SASb", ".AbS"]),
            ],
        ),
        // Isolated groups, then disjoint contacts with one shared receiver.
        16 => (
            8_126_087,
            vec![
                pulse(0.104, ["R..M", "....", "M.b.", "..aS", ".m..", "..M."]),
                pulse(0.125, [".AW.", "bSRB", ".S.a", "MB..", "R.BA", "b.WM"]),
            ],
        ),
        // Unbalanced repeated exchanges with both reflecting and washed sites.
        17 => (
            9_714_133,
            vec![
                pulse(0.053, ["G.aB", "aMB.", "BS.W", "SRaM", "W.BR", "aS.Q"]),
                pulse(0.058, [".SMb", "M.WA", "a.RM", "bSW.", ".QAR", "S.aB"]),
                pulse(0.056, ["WSQR", "BW.M", "B.Rb", "M..G", "AWAS", ".Mab"]),
                pulse(0.060, ["aB.R", "SR.M", "AMST", ".M.B", "RGWa", "ABb."]),
                pulse(0.071, ["mBAS", "aW.R", "aRQ.", "MTRa", "bb.A", "SbM."]),
            ],
        ),
        // Opposed charges, a lateral switch and two different washes.
        18 => (
            10_443_293,
            vec![
                pulse(0.103, ["BBBS", "aAAR", "R.AS", ".BbA", "ASBS", "RBaS"]),
                pulse(0.068, ["TWRW", "WWWS", "AAAM", "bBBm", "A.BR", "BA.S"]),
                pulse(0.141, ["WTWW", "TWWW", "W..W", ".WTW", "W..W", ".WT."]),
                pulse(0.139, ["....", "....", "WTTW", "WWWW", "WWWW", "WWTW"]),
            ],
        ),
        // Offset the last two refills from the initial contact region.
        19 => (
            11_287_019,
            vec![
                pulse(0.142, ["B.aR", "AmS.", "S.Gm", ".BaR", "ARSG", "BRSA"]),
                pulse(0.046, ["TR.W", ".BWa", "W.RW", "SA.W", "WWGW", "WbTW"]),
                pulse(0.091, ["A.SB", "BRM.", "R.bS", ".AbR", "SAGB", "MQAG"]),
                pulse(0.109, [".bMW", "ST.a", "RS.W", "RW.M", "S.RW", "SW.a"]),
                pulse(0.074, [".MAW", "TB.R", "aM.B", "AG.T", "M.BR", "MM.S"]),
            ],
        ),
        _ => panic!("unknown enduring program {case}"),
    }
}
