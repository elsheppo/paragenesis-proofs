//! Fixed aperture oracle with a query counter. The certificate sees only the replies.
use causal_matter::aperture::{observe, required, MAIN};
use std::{hint::black_box, time::Instant};
fn main() {
    println!(
        "branches\twidth\tmain\tqueries\tmin_queries\tpasses\tslits_charged\tcut\tmax_width\tus"
    );
    for n in [64, 4096, 1 << 20, 1 << 40] {
        for eps in [1e-2, 1e-3, 1e-4, 1e-5] {
            for (k, &main) in MAIN.iter().enumerate() {
                let mut calls = 0;
                let start = Instant::now();
                let p = observe(n, eps, |i| {
                    assert_eq!(i, calls);
                    calls += 1;
                    if i == 0 {
                        main
                    } else {
                        (black_box(i as u64).wrapping_mul(0x98a5_e177_a42c_7573) >> 48) as f64
                            / 262144.
                    }
                })
                .expect("resolution floor");
                let us = start.elapsed().as_micros();
                let lower = required(n, eps);
                assert!(lower <= calls && calls == p.queries);
                assert_eq!(p.trace.cut, [[6, 6], [11, 11]][k]);
                println!(
                    "{n}\t{eps}\t{k}\t{calls}\t{lower}\t{}\t{}\t{}\t{:.9}\t{us}",
                    p.passes,
                    p.evaluated_slits,
                    p.trace.cut[0],
                    p.trace.width()
                );
            }
        }
    }
}
