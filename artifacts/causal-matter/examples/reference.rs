//! Run with cargo run --release --example reference.
use causal_matter::reference::{refined, solve, Reference};
use std::time::Instant;

fn line(kind: &str, w: f64, ell: f64, n: usize, r: Reference) {
    println!("{kind} w={w:.3} ell={ell:>3} n={n:4}  g={:.11e}  a={:.11e}  c={:.11e}  wall_mean={:.11e}  imbalance={:.2e}", r.g, r.a, r.center, r.mean_wall, (r.inlet-r.g-r.wall).abs());
}

fn main() {
    for w in [15.0, 0.001] {
        for ell in [2.0, 15.0, 100.0] {
            for n in [32, 128, 512, 2048, 8192] {
                line("FV", w, ell, n, solve(30.0, w, ell, n));
                line("RE", w, ell, n, refined(30.0, w, ell, n));
            }
        }
    }
    let count = 3000;
    for n in [64, 256, 1024] {
        let start = Instant::now();
        let mut checksum = 0.0;
        for i in 0..count {
            let w = 0.001 * 15000_f64.powf((i / 3) as f64 / 999.0);
            let ell = [2.0, 15.0, 100.0][i % 3];
            let r = refined(30.0, w, ell, n);
            checksum += r.g + r.center + r.mean_wall + r.wall + r.inlet + r.a;
        }
        println!(
            "n={n}, entries={count}, single thread {:.1} ms, checksum={checksum:.11}",
            start.elapsed().as_secs_f64() * 1e3
        );
    }
}
