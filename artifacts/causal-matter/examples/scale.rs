//! Warm serial timings. Equal depth, varying lane count. No timeline memoization.
use causal_matter::{
    bridge,
    history::{Accuracy, Engine},
    model::Case,
    oracle::Oracle,
    section::Section,
};
use std::{hint::black_box, time::Instant};
fn main() {
    println!("lanes\tseeds\treduced_ms\treveal_all_ms\tfull_ms\tformation_ratio\tend_to_end_ratio\tB_relative\ttape_bytes\tpixel_ns");
    for n in [8, 128, 1024, 8192, 65536] {
        let c = Case {
            counts: [n, n],
            ..Case::default()
        };
        let e = Engine::new(c, Accuracy::default());
        let oracle = Oracle::new(c, 256, 512);
        let runs = (4096 / n).clamp(3, 512);
        let sample = |j| e.grow(89271 + j as u64);
        let now = Instant::now();
        // A minimum 512 formation calls gives more than one clock tick even for large n.
        for j in 0..512 {
            black_box(sample(j));
        }
        let r = now.elapsed().as_secs_f64() / 512.;
        let mut reveal = 0.;
        let mut full = 0.;
        let mut err = 0_f64;
        for j in 0..runs {
            let t = sample(j);
            let now = Instant::now();
            let f: [Vec<bool>; 2] =
                std::array::from_fn(|i| bridge::reveal(t.seed, i, n, t.fast[i]));
            reveal += now.elapsed().as_secs_f64() / runs as f64;
            let now = Instant::now();
            let b = oracle.run([&f[0], &f[1]], 2.).b;
            full += now.elapsed().as_secs_f64() / runs as f64;
            err = err.max((b / t.summary.b - 1.).abs());
        }
        let t = sample(0);
        let s = Section::new(&e, &t, 0, 385.);
        let now = Instant::now();
        for i in 0..2048 {
            let z = i as f64 / 9000.;
            black_box(s.pixel(1., [-2., 3.], [z, z + 0.625]));
        }
        let px = now.elapsed().as_nanos() / 2048;
        assert!(err < 1e-5);
        println!(
            "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{:.2}\t{:.2}\t{err:e}\t{}\t{px}",
            2 * n,
            runs,
            r * 1e3,
            reveal * 1e3,
            full * 1e3,
            full / r,
            full / (reveal + r),
            serde_json::to_vec(&t).unwrap().len()
        );
    }
}
