use causal_matter::mineral::{PATCHES, Pulse, Water};

// Each even case and its successor share one fresh specimen. Both start clean.
const SEEDS: [u64; 10] = [
    0x3a70_faec_9892_705e,
    0xe04c_eef5_3b9f_f9e4,
    0x6b17_0ba5_4886_bc45,
    0xd2b6_cf77_6e1e_263d,
    0xa244_4295_c93b_b973,
    0x4792_ed98_88ce_207e,
    0x9adb_487e_54e0_f5f8,
    0xfec8_4c51_4109_204c,
    0x223f_2ee7_b92d_1a67,
    0xea52_ba57_aa6b_0c94,
];

pub const CASES: usize = 2 * SEEDS.len();

fn water(a: f64, b: f64, t: f64) -> Water {
    Water { a, b, t }
}

fn all(duration: f64, bath: Option<Water>) -> Pulse {
    Pulse {
        duration,
        baths: [bath; PATCHES],
    }
}

fn local(duration: f64, ports: &[(usize, Water)]) -> Pulse {
    let mut pulse = all(duration, None);
    for &(p, bath) in ports {
        assert!(pulse.baths[p].replace(bath).is_none());
    }
    pulse
}

pub fn protocol(case: usize) -> (u64, Vec<Pulse>) {
    let pair = case / 2;
    let second = case % 2 == 1;
    let a = water(1.0, 0.0, 0.0);
    let b = water(0.0, 1.0, 0.0);
    let t = water(0.0, 0.0, 1.0);
    let zero = Water::default();
    let hold = all(0.06, None);
    let rinse = all(0.06, Some(zero));
    let pulses = match pair {
        // No forcing vs a weak, spatially extensive input.
        0 => vec![if second {
            all(0.06, Some(water(0.0011, 0.0007, 0.0019)))
        } else {
            hold
        }],
        // A single channel mouth, with only the exposure time changed.
        1 => vec![local(
            if second { 0.0016 } else { 0.0005 },
            &[(0, water(0.48, 0.46, 0.47))],
        )],
        // Can small per-bath tracer transfers accumulate in the inventory?
        2 => {
            let label = all(0.005, Some(water(0.0, 0.0, 0.065)));
            let mut series = vec![label; 6];
            if !second {
                series[1..].fill(all(0.005, None));
            }
            series
        }
        // Opposed feeds along both x channels, with or without reversal.
        3 => {
            let drive = |l, r| local(0.06, &[(0, l), (3, l), (4, r), (7, r)]);
            let left = water(1.0, 0.0, 0.94);
            let first = drive(left, b);
            vec![first, if second { drive(b, left) } else { first }, rinse]
        }
        // Three disjoint contacts vs three faces sharing the (+,-,+) corner.
        4 => {
            let (pb, pt) = if second { (11, 21) } else { (12, 17) };
            let ports = [(6, a), (pb, b), (pt, t)];
            vec![local(0.005, &ports), local(0.06, &ports), rinse]
        }
        // Same total doses, first feed and final observation sequence.
        5 => {
            let x = all(0.06, Some(a));
            let y = all(0.06, Some(b));
            let mut series = vec![x, x, y, y, hold, rinse];
            if second {
                series.swap(1, 3);
            }
            series
        }
        // Change only B in a simultaneous feed, then challenge with tracer.
        6 => {
            let feed = all(
                0.06,
                Some(water(1.0, if second { 1.0 } else { 0.113 }, 0.0)),
            );
            vec![feed, feed, hold, all(0.06, Some(t)), rinse]
        }
        // A finite zero bath and a reflecting wall have different effects
        // on previously loaded material. Reopen the same ports to measure it.
        7 => {
            let source = water(0.83, 0.9, 1.0);
            let load = local(0.06, &[(16, source), (18, source)]);
            let rest = if second { rinse } else { hold };
            vec![load, rest, local(0.005, &[(16, zero), (18, zero)]), load]
        }
        // Same per-port doses in reverse order. Alternate A and B across
        // quadrant edges, including across each z bore at y = 0.5.
        8 => {
            let mosaic = |flip| Pulse {
                duration: 0.06,
                baths: std::array::from_fn(|p| {
                    let odd = matches!(p % 4, 1 | 2);
                    Some(if odd == flip { water(1.0, 0.0, 0.8) } else { b })
                }),
            };
            vec![mosaic(second), mosaic(!second), rinse]
        }
        // A brief distributed tracer input. Only the number of active
        // contacts changes, separating per-port and global readings.
        9 => {
            let mut pulse = all(0.0005, Some(water(0.0, 0.0, 0.71)));
            if !second {
                pulse.baths[8..].fill(None);
            }
            vec![pulse]
        }
        _ => panic!("unknown intervention {case}"),
    };
    (SEEDS[pair], pulses)
}
