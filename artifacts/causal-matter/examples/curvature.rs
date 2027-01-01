use causal_matter::network::{
    exchange::residence::{curvature::*, Reset},
    Tip,
};
use std::time::Instant;
fn main() {
    println!(
        "n\tpattern\tlate\tL\treads\tpilot\tpasses\tradius\tpositions\tmax_width\trow_updates\tus"
    );
    for n in [1, 4, 32, 1 << 20] {
        for (p, label) in ["empty", "shrinking", "loaded", "checker", "disordered"]
            .iter()
            .enumerate()
        {
            for late in [false, true] {
                for l in [16, 24, 32, 36] {
                    let hash = |[a, i, j, k]: Tip| 31 * a + 17 * i + 47 * j + 53 * k;
                    let site = |tip| {
                        let j = hash(tip);
                        if p < 4 {
                            Site {
                                height: 0.25,
                                reset: Reset::Both,
                            }
                        } else {
                            Site {
                                height: (j % 5) as f64 / 16.,
                                reset: [Reset::Keep, Reset::Satellite, Reset::Both][j % 3],
                            }
                        }
                    };
                    let source = |tip, d| match p {
                        0 => false,
                        1 => d == l as usize / 4,
                        2 => d == 1,
                        3 => hash(tip) % 2 == 0,
                        _ => {
                            ((hash(tip) % 127 + 1) >> (8usize.saturating_sub(d))) % 2 != 0 && d <= 8
                        }
                    };
                    let w = 2f64.powi(-l);
                    let now = Instant::now();
                    let y = acquire(n, late, w, site, source);
                    let us = now.elapsed().as_micros();
                    let [u, v] = y.values.expect("too narrow");
                    let found = u.width().max(v.width());
                    assert!(found <= w);
                    println!(
                        "{n}\t{label}\t{late}\t{l}\t{}\t{}\t{}\t{}\t{}\t{found:.6e}\t{}\t{us}",
                        y.bits, y.pilot_bits, y.passes, y.radius, y.positions, y.updates
                    );
                }
            }
        }
    }
}
