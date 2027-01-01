use causal_matter::network::{adaptive, guided, observe, sparse, Law, Tip, GATES};
use std::time::Instant;
fn world(tip: Tip, d: usize, kind: usize) -> bool {
    if kind == 0 {
        return false;
    }
    if kind == 1 {
        return d.is_multiple_of(2);
    }
    let [a, x, y, z] = tip;
    let id = (((a as u64) << 60) | ((z as u64) << 40) | ((y as u64) << 20) | x as u64)
        ^ 0x43f4_ce92_7291_133b;
    let mut t = id.wrapping_mul(0x9e37_79b9_7f4a_7c15);
    t = (t ^ (t >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    t = (t ^ (t >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    t ^= t >> 31;
    t >> (63 - d) & 1 != 0
}
fn main() {
    let mode = std::env::args().nth(1);
    let selective = std::env::args().nth(2).as_deref() == Some("sparse");
    let baseline = mode.as_deref() == Some("uniform");
    let law = match mode.as_deref() {
        Some("guided") => Some(Law::Fast),
        Some("mixed") => Some(Law::Checkerboard),
        Some("persistent") => Some(Law::Persistent),
        Some("moving") => Some(Law::Moving),
        Some("uniform") | None => None,
        _ => panic!("expected uniform, guided, mixed, persistent, moving or no argument"),
    };
    let more = if baseline {
        ""
    } else if matches!(law, Some(Law::Moving)) {
        "\tmandatory\tadjoint\tdiagnostic_bytes\tfront_updates"
    } else {
        "\tmandatory\tadjoint\tdiagnostic_bytes"
    };
    println!("side\tslots\tkind\teps\tg1\tg2\twidth\treads\topened\tdigits\tpasses\tradius\tupdates\tbuffer_bytes{more}\tus");
    for n in [1, 4, 32, 1 << 20] {
        for kind in 0..3 {
            for eps in [1e-2, 1e-4, 1e-6] {
                let start = Instant::now();
                let run = |s, d| world(s, d, kind);
                let a = if baseline {
                    observe(n, GATES, eps, 20, run)
                } else if let Some(law) = law {
                    if selective {
                        sparse(n, GATES, eps, 20, law, run)
                    } else {
                        guided(n, GATES, eps, 20, law, run)
                    }
                } else {
                    adaptive(n, GATES, eps, 20, run)
                };
                let us = start.elapsed().as_micros();
                let c = a.cost;
                let mut extra = if baseline {
                    String::new()
                } else {
                    format!("\t{}\t{}\t{}", c.mandatory, c.adjoint, c.diagnostic_bytes)
                };
                if matches!(law, Some(Law::Moving)) {
                    extra.push_str(&format!("\t{}", c.front_updates));
                }
                let out = a.output.expect("uncertified");
                assert!(out.width() <= eps && out.cut() <= 12);
                println!(
                    "{n}\t{}\t{kind}\t{eps}\t{}\t{}\t{:.9e}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{extra}\t{us}",
                    2 * (n as u64).pow(3),
                    out.gates[0],
                    out.gates[1],
                    out.width(),
                    c.presences,
                    c.present,
                    c.digits,
                    c.passes,
                    c.radius,
                    c.updates,
                    c.bytes
                );
            }
        }
    }
}
