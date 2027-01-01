//! Frozen schedules for independent evaluation, one clean specimen per case.
use causal_matter::mineral::{Pulse, Water};

pub const CASES: usize = RUNS.len();

pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    let (seed, rows) = RUNS[case];
    let pulses = rows
        .iter()
        .map(|&(ticks, faces)| {
            let mut pulse = Pulse {
                duration: f64::from(ticks) / 1000.0,
                ..Pulse::default()
            };
            let mut codes = faces.bytes().filter(|&c| c != b' ');
            for bath in &mut pulse.baths {
                *bath = recipe(codes.next().expect("missing patch"));
            }
            assert!(codes.next().is_none(), "extra patch");
            pulse
        })
        .collect();
    (seed, pulses)
}

fn recipe(code: u8) -> Option<Water> {
    let (a, b, t) = match code {
        b'-' => return None,
        b'W' => (0.0, 0.0, 0.0),
        b'w' => (0.035, 0.048, 0.93),
        b'A' => (1.0, 0.0, 0.81),
        b'B' => (0.0, 1.0, 0.10),
        b'X' => (1.0, 1.0, 0.0),
        b'Z' => (0.94, 0.94, 1.0),
        b'M' => (0.63, 0.61, 0.96),
        b'P' => (0.97, 0.31, 0.03),
        b'Q' => (0.29, 0.96, 0.91),
        b'a' => (0.91, 0.022, 0.04),
        b'b' => (0.023, 0.93, 0.71),
        b's' => (0.172, 0.145, 0.42),
        _ => panic!("unknown bath code"),
    };
    Some(Water { a, b, t })
}

// Each row specifies a fresh set of baths. Durations are in thousandths of
// physical time. Face order is -x +x -y +y -z +z, in increasing patch order.
type Run = (u64, &'static [(u16, &'static str)]);
const RUNS: &[Run] = &[
    // Exchange the three baths that meet at a corner, then feed its opposite.
    (
        0xe474_e79a_92dd_6a2e,
        &[
            (24, "X--- ---B P--- ---Q Z--- ---A"),
            (43, "Z--- ---B X--- ---A X--- ---B"),
            (22, "W-A- -B-Z w-B- --AZ W-A- -B-X"),
            (39, "W--- ---X W--- ---Z W--- ---X"),
            (67, "W--P B--X W--Q A--P W--X P--Q"),
            (56, "W--A B--W W--B A--W W--Q P--W"),
            (71, "Q--Z W--A P--Z W--B X--X W--M"),
        ],
    ),
    // Load the two longitudinal channels and reverse the feeds across the links.
    (
        0x48c6_f61a_1146_0b9f,
        &[
            (52, "A--B B--A AA-- --BB PQPQ QPQP"),
            (37, "A--B B--A AA-- --BB XWZW WZXW"),
            (19, "B--A A--B ww-- --WW --AB BA--"),
            (60, "Q--P P--Q BB-- --AA --AB BA--"),
            (49, "W--W W--W WW-- --WW W-W- -w-w"),
            (43, "---- ---- ---- ---- ---- ----"),
            (62, "PAAQ QBBP BA-- --BA XAXA BZBZ"),
        ],
    ),
    // Deplete a dense surface layer in stages, maintaining feed on a shrinking area.
    (
        0x4f8d_4dc8_5b4a_4e6e,
        &[
            (21, "XXXX ZZZZ XXXX ZZZZ XXXX ZZZZ"),
            (34, "ZZZZ XXXX ZZZZ XXXX ZZZZ XXXX"),
            (29, "WWXX ZZZZ WWWX ZZZZ WWWW ZZXX"),
            (38, "wwwW WWZZ WWWW WWZX wwww WWXX"),
            (44, "WWWW WWWZ WWWW WWWX WWWW WWWX"),
            (67, "W-W- -W-X W-W- -W-Z W-W- -W-X"),
            (86, "AAAB BBBP AAAB BBBQ AAAB BBBM"),
        ],
    ),
    // Checkerboards of complementary reactants with intermittent drains.
    (
        0xe032_6c5f_337b_15f2,
        &[
            (35, "ABBA BAAB BAAB ABBA ABBA BAAB"),
            (32, "BAAB ABBA ABBA BAAB BAAB ABBA"),
            (29, "PWWQ WXXW WZZW QWWP QWWP WXXW"),
            (20, "WWBA ABWW WWAB BAWW AWWA WBBW"),
            (39, "X--Z -WW- -ww- Z--X -X-X W-W-"),
            (48, "WZZW PWWQ QWWP WXXW WZZW PWWQ"),
            (40, "-AA- B--B B--B -AA- -AA- B--B"),
            (59, "QPPQ PQQP PQQP QPPQ QPPQ PQQP"),
        ],
    ),
    // Exhaust a minority reagent introduced into a large excess of its partner.
    (
        0xb075_de18_2ca0_6eab,
        &[
            (54, "AAAA AAAA AAAA AAAA AAAA AAAA"),
            (27, "B--- AAAA B--- AAAA B--- AAAA"),
            (19, "---- A--A ---- A--A Z--- A--A"),
            (26, "-B-B ---- --BB ---- W-B- ----"),
            (33, "B--B -B-- BB-- --B- B--B --B-"),
            (51, "W--W -X-- WW-- --X- W--W --X-"),
            (48, "W--W -W-- WW-- --W- W--W --W-"),
            (77, "BBBB BBBB BBBB BBBB BBBB BBBB"),
        ],
    ),
    // Brush the solubility threshold next to fresh mixed baths.
    (
        0x9269_321e_5b36_e95e,
        &[
            (38, "PP-- --QQ XQ-- --ZP QPPQ PQQP"),
            (31, "MM-- --MM XX-- --ZZ aabb bbaa"),
            (39, "aass ssbb aa-- --bb aabb bbaa"),
            (33, "b-sX Zs-a b-X- -Z-a wwbX ZaWW"),
            (62, "W-aX Zb-W W-X- -Z-W WWaX ZbWW"),
            (53, "w--- ---w w--- ---w ssbb aass"),
            (68, "QPBB AAPQ MPMQ QMPM XXWW wwZZ"),
        ],
    ),
    // Advance a mixed feed around four faces. Replace each previous feed with sinks.
    (
        0x8142_66be_f263_7df2,
        &[
            (39, "XXXX ---- ---- ---- AA-- --BB"),
            (22, "WWWW ---- ZZZZ ---- -A-A B-B-"),
            (41, "wwww XXXX WWWW ---- --AA BB--"),
            (31, "---- WWWW wwww ZZZZ A-A- -B-B"),
            (38, "XXXX wwww ---- WWWW AA-- --BB"),
            (49, "WWWW ---- ZZZZ wwww -A-A B-B-"),
            (67, "-QQ- P--P XXXX ---- WWWW WWWW"),
            (34, "-WW- W--W wwww XXXX BBBB AAAA"),
        ],
    ),
    // Split the ends of vertical bores across adjacent hot and cold quadrants.
    (
        0x2e1d_e06a_ed7d_f7e6,
        &[
            (29, "---- ---- ---- ---- XAZB BZAX"),
            (46, "---- ---- ---- ---- AXBZ ZBXA"),
            (38, "A--B ---- --PQ ---- WWXX ZZWW"),
            (24, "---- B--A ---- QP-- wwww WWWW"),
            (41, "---- ---- ---- ---- B-B- -A-A"),
            (67, "B--A A--B --WW ww-- XWZW WXWZ"),
            (74, "W--W W--W --QQ PP-- WWWW WWWW"),
        ],
    ),
    // Long undisturbed draws from each finite reservoir between switches.
    (
        0xc67f_8b22_1090_e8b6,
        &[
            (125, "XQAP QPBX AXBZ BZAX PQPQ ZZXX"),
            (159, "WWWW APWQ wwww XWWZ WWWW BZZB"),
            (93, "ZWWX WWAA PPQQ W--- -XB- A---"),
        ],
    ),
    // Uneven bursts at alternating edges followed by a long release.
    (
        0x53b3_5412_9429_3268,
        &[
            (8, "XP-- -Q-Z AABB BBAA X--B Q--Z"),
            (17, "XP-- -Q-Z AABB BBAA X--B Q--Z"),
            (10, "PZ-- -Q-X BBAA AABB Z--B Q--X"),
            (7, "WW-- -X-P QWWP PWWQ W--A P--Z"),
            (29, "www- -Z-P BZZB AXXA W--A P--X"),
            (15, "-AZB X--Q WPWP WQWQ Z--B Q--W"),
            (13, "-BXA Z--P QWQW PWPW X--A P--W"),
            (5, "-WWW W--W XXXX ZZZZ W--W W--W"),
            (36, "Q-P- -Q-P WWWW WWWW BAAZ XABB"),
            (12, "W-W- -W-W wwww wwww ZBBA BAAX"),
            (23, "A-B- -A-B ZWZW XWXW WWWW wwww"),
            (9, "Q-P- -X-Z WZWZ WXWX WWAB BAww"),
            (45, "A-B- -A-B WWWW WWWW WWWW wwww"),
            (74, "ZW-- --WX W--- ---W QPBA ABPQ"),
        ],
    ),
    // Allow the specimen to react between unequal deliveries with no exterior flux.
    (
        0x86cb_d902_66d0_ee90,
        &[
            (41, "ABAQ PBAB APAP QBQB X--Z -ZX-"),
            (34, "---- ---- ---- ---- ---- ----"),
            (31, "BABP QAQA BPBP AQAQ W--W -ww-"),
            (52, "---- ---- ---- ---- ---- ----"),
            (47, "WWWW --ZZ WWWW Z--A WWWW X--B"),
            (30, "wwww --XX wwww X--B wwww Z--A"),
            (49, "---- ---- ---- ---- ---- ----"),
            (39, "ZAAZ BMMB W--W WWWW XWWX WWWW"),
        ],
    ),
    // Drive the lower and upper halves in opposite directions, then cross the divide.
    (
        0x40c4_5062_e6c3_20cf,
        &[
            (45, "AABB BBAA PPQQ QQPP XXXX ZZZZ"),
            (14, "AABB BBAA AABB BBAA PPPP QQQQ"),
            (35, "WWBB BBAA WWBB BBAA WZWW WZZW"),
            (49, "WWXX XXWW WWZZ ZZWW WXWX ZWZW"),
            (44, "WW-- --WW WW-- --WW -B-B A-A-"),
            (36, "-Z-- --P- W--Q P--W WBWB AWAW"),
            (66, "--BA BA-- --AB AB-- WWWW wwww"),
            (51, "X-B- -Z-A P-A- -Q-B BBWW WWAA"),
        ],
    ),
    // Displace independent combinations of mixed, single and empty baths.
    (
        0x7029_d5b8_465d_c35c,
        &[
            (17, "XZ-A BXMP A-BX WP-Q Q-MB PX-Q"),
            (35, "ZWAB -XWP X-PQ ABBX -XZM Q-PA"),
            (64, "WPBX AZWW -BZW XBW- AMAA QWWW"),
            (21, "A-BP --WW QAXW -WXZ WX-Q AW-Z"),
            (26, "WWXA P-PQ -BWZ X-QA PA-X B-WX"),
            (47, "wW-Q WB-A P-WW ZW-Z WPWW Q-BX"),
            (38, "B--- XPAW A-XQ WWWW WMWW ZWXP"),
            (73, "X-AW XWQ- BZ-P WA-P PWQZ AW-W"),
        ],
    ),
    // Concentrate an isolated source, then replace it while feeding a distant edge.
    (
        0x9a70_cd04_f2de_9b7e,
        &[
            (59, "-X-- ---- ---- ---- ---- ----"),
            (39, "-Z-- ---- P--- Q--- --B- ----"),
            (40, "-W-- --X- WQ-- W--- --W- -P--"),
            (46, "-W-- --Z- WA-- W--- --W- -B--"),
            (32, "---- --W- AB-- PQ-- --XX -W-W"),
            (31, "---- --W- BA-- QP-- --ZW -W-W"),
            (65, "-M-- ---- ---- ---- ---- ----"),
            (43, "-Q-- --P- -X-- B--- --A- -Z--"),
        ],
    ),
];
