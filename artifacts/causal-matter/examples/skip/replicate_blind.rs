//! Independent replication with 10 long final exposures and 10 programs
//! of shorter renewed baths. Start each program with a clean specimen.

use causal_matter::mineral::{Pulse, Water};

pub const CASES: usize = 20;

// The four positions on each face follow the reference patch numbering.
// The six faces run from -x through +x, -y, +y, -z and +z. Lowercase
// labels include dye. Every non-dot position gets its own new bath.
fn pulse(duration: f64, faces: [&str; 6]) -> Pulse {
    let mut exposure = Pulse {
        duration,
        ..Pulse::default()
    };
    for (face, quadrants) in faces.iter().enumerate() {
        assert_eq!(quadrants.len(), 4);
        for (offset, label) in quadrants.bytes().enumerate() {
            let [a, b, t] = match label {
                b'.' => continue,
                b'W' => [0.0, 0.0, 0.0],
                b'T' => [0.0, 0.0, 1.0],
                b'A' => [1.0, 0.0, 0.0],
                b'a' => [1.0, 0.0, 1.0],
                b'B' => [0.0, 1.0, 0.0],
                b'b' => [0.0, 1.0, 1.0],
                b'M' => [1.0, 1.0, 0.0],
                b'm' => [1.0, 1.0, 1.0],
                b'R' => [0.93, 0.29, 0.18],
                b'S' => [0.32, 0.99, 0.89],
                b'G' => [0.46, 0.54, 0.35],
                b'H' => [0.59, 0.43, 0.71],
                b'L' => [0.11, 0.19, 0.04],
                _ => panic!("unknown bath {}", char::from(label)),
            };
            exposure.baths[4 * face + offset] = Some(Water { a, b, t });
        }
    }
    exposure
}

pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    match case {
        // Separate A and B across x = 1/2, then across an oblique plane.
        0 => (
            17_910_251,
            vec![pulse(
                0.497,
                ["AaAA", "BbB.", "ABaB", ".BAB", "a.AB", "aB.B"],
            )],
        ),
        1 => (
            18_416_039,
            vec![pulse(
                0.538,
                ["AaaB", "AbBb", "Aa.B", "abBB", ".AaB", "ABb."],
            )],
        ),
        // Concentrated cofeeds, sparse diagonal contacts, competing sinks.
        2 => (
            19_026_427,
            vec![pulse(
                0.551,
                ["MmmM", "MMmM", "MmMM", "mMMS", "Mm.M", "MRmM"],
            )],
        ),
        3 => (
            20_751_697,
            vec![pulse(
                0.427,
                ["M..M", ".m..", "..R.", "...m", ".M..", "S.M."],
            )],
        ),
        4 => (
            21_194_587,
            vec![pulse(
                0.371,
                ["aSBB", "R.GW", "BaRM", "SWAB", "Gb.R", "AHbG"],
            )],
        ),
        // Swap the y halves. Leave an unmatched outlet near a vertical bore.
        5 => (
            22_345_423,
            vec![
                pulse(0.089, ["AbaB", "ABa.", "aAAA", "bBBB", "AabB", "aAB."]),
                pulse(0.465, ["BaBa", "bAB.", "BBbB", "AaaA", "bBAa", "BBaW"]),
            ],
        ),
        // Drain only a subset of the initial contacts before moving them.
        6 => (
            23_771_383,
            vec![
                pulse(0.054, ["B.Rm", "a.MS", ".RbA", "G..M", "SMA.", "a..B"]),
                pulse(0.032, ["W..W", "..W.", ".T.W", "W..W", "WW..", "...T"]),
                pulse(0.342, [".m.B", ".S.A", "m..R", ".M.A", "B..M", ".MG."]),
            ],
        ),
        // Seal all patches while chemistry continues before a tracer rinse.
        7 => (
            24_817_453,
            vec![
                pulse(0.043, ["mMMM", "A..B", "RGM.", "SBBa", ".a.m", "S.MR"]),
                pulse(0.028, ["....", "....", "....", "....", "....", "...."]),
                pulse(0.025, ["TWWW", "T..W", "WWT.", "W.WW", ".W.W", "W.TW"]),
                pulse(0.404, ["B.RS", "mAGA", "WBGm", "RmMW", "AaSb", "BS.R"]),
            ],
        ),
        // Two unequal preloads before a broad, weaker charge.
        8 => (
            25_161_277,
            vec![
                pulse(0.023, ["RRA.", ".BAG", "SbAm", "SW.a", ".RBM", "A..a"]),
                pulse(0.041, ["WWBR", "aM..", "GaRW", "bMR.", "SW.A", "Bab."]),
                pulse(0.518, ["G.HG", "GGHL", "H..G", "HG.G", "LGHG", "GHH."]),
            ],
        ),
        // Separate the z ends with an irregular band of closed patches.
        9 => (
            26_659_103,
            vec![
                pulse(0.074, ["S.G.", ".m.H", "Aa.B", "MB.S", "B.aM", "R..A"]),
                pulse(0.447, [".aBB", "A.B.", "Aa.B", ".aBb", "AAaA", "BbBB"]),
            ],
        ),
        // Short terminal probes following different substantial charges.
        10 => (
            27_948_643,
            vec![
                pulse(0.110, ["AAbS", "RSaB", "mR..", ".BMG", "BS.A", "aA.B"]),
                pulse(0.118, ["SMb.", ".BRa", "M.SB", "ARM.", "SRBG", "Hm.R"]),
                pulse(0.036, ["W.TW", ".WaB", "W.TW", "aWW.", "WTW.", "T..W"]),
            ],
        ),
        11 => (
            28_430_051,
            vec![
                pulse(0.076, ["B.AS", "RAaB", "bSWB", "bRSS", "G.AR", ".A.b"]),
                pulse(0.096, ["M.RB", "bSAM", "R.AG", "bRaB", "R.SA", "RB.A"]),
                pulse(0.154, ["aA.B", "BAaA", "AaB.", "Sb.B", "mMBa", "B.RS"]),
                pulse(0.023, ["Bb.A", "ABbB", "BbA.", "Ra.A", "MMAa", "A.SR"]),
            ],
        ),
        12 => (
            29_084_297,
            vec![
                pulse(0.094, ["GmM.", "G.Mm", "MR.m", "M..S", "Mm.W", "SM.."]),
                pulse(0.055, ["WTR.", "T.WW", "W..T", "W..W", "WT.W", "WW.."]),
                pulse(0.079, ["....", "....", "....", "....", "....", "...."]),
                pulse(0.112, ["bRAM", "aASB", "G.SG", "AR.B", "b..A", "BRSH"]),
                pulse(0.048, ["..Mm", "M...", "a..T", "S..R", "M..M", "a..."]),
            ],
        ),
        13 => (
            30_543_719,
            vec![
                pulse(0.194, ["mM.M", "MMRM", "MmMM", "MSmM", "M.Mm", "MRMM"]),
                pulse(0.029, ["TWW.", ".WTT", "WWWW", "WWWT", "WT.W", ".WWT"]),
            ],
        ),
        // Advance a narrow strip of mixed contacts across different faces.
        14 => (
            31_845_617,
            vec![
                pulse(0.067, ["..mM", "M..R", ".S..", "a..b", ".M..", "...."]),
                pulse(0.087, ["..SM", "..mM", ".b..", "...R", "M..A", "M..."]),
                pulse(0.108, ["b.S.", "..Mm", "M..M", ".A..", "...R", "M.S."]),
                pulse(0.114, ["R.A.", "..b.", "Mm.M", ".m.S", "....", "W.SW"]),
            ],
        ),
        // Long sealed hold followed by a fresh, brief mixed charge.
        15 => (
            32_963_831,
            vec![
                pulse(0.115, ["A.bS", "BR.M", "AAAM", ".SBB", "BA.G", "mSAR"]),
                pulse(0.093, ["a.Ba", "S.GM", "bABa", ".SMR", ".ABM", "Rb.A"]),
                pulse(0.054, ["WR.W", "WT.W", "W.WW", "T.WW", "WW.W", ".TWW"]),
                pulse(0.103, ["....", "....", "....", "....", "....", "...."]),
                pulse(0.042, ["GR.S", ".BSR", "AATm", "S..W", "Wm.T", ".RAA"]),
            ],
        ),
        // Segregated patches shift to a different dividing plane.
        16 => (
            33_172_039,
            vec![
                pulse(0.141, ["BAba", "bA.A", "BbBB", "AAaa", "BbAa", ".bAA"]),
                pulse(0.129, ["A.bB", "aA.B", "Aab.", "AABB", "AaaA", "bBB."]),
            ],
        ),
        // Dilute and concentrated contacts exchange locations each time.
        17 => (
            34_163_837,
            vec![
                pulse(0.063, ["MGHL", "MbGR", "aLSH", "SM.G", "H.LR", "MSLG"]),
                pulse(0.074, ["LHRM", "HaSL", "GMaB", "GL.S", "R.MG", "LGMH"]),
                pulse(0.098, ["RSMG", "a.MR", "MLGS", "Lm.H", "G.BA", "RSLB"]),
                pulse(0.073, ["GLHM", "S.GL", "GMAB", "RS.B", "M.RH", "LGmG"]),
                pulse(0.071, ["mGRS", "H.BR", "ALSM", "GL.a", "S.Gb", "RSLB"]),
            ],
        ),
        // Renew two disjoint regions, hold briefly and wash both.
        18 => (
            35_640_211,
            vec![
                pulse(0.092, ["M..B", ".aR.", "m..A", "BS..", ".Am.", "..SR"]),
                pulse(0.139, [".RA.", "G..b", ".Sb.", "..MA", "R..m", "GR.."]),
                pulse(0.045, ["....", "....", "....", "....", "....", "...."]),
                pulse(0.096, ["WWTW", "WTWW", "TWWW", "WTWW", "WWWW", "WT.T"]),
            ],
        ),
        // Tracer changes sides during repeated selective replacement.
        19 => (
            36_138_659,
            vec![
                pulse(0.157, ["aRSS", "ABBM", "M..a", "RGbB", "BSAM", "H..b"]),
                pulse(0.048, ["TW.W", "a.mS", "T.RW", "WM.B", "b.WW", ".aWT"]),
                pulse(0.104, ["M.Gb", "BRaA", "aMR.", "RS.W", "BHRG", "SMB."]),
                pulse(0.014, [".b.W", "R.GT", "W..B", "A.T.", "W..a", "A.W."]),
            ],
        ),
        _ => panic!("unknown replication program {case}"),
    }
}
