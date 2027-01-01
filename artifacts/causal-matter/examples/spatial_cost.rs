//! Deterministic geometry inputs with separate query, work, buffer and wall counters.
use causal_matter::spatial::{observe, required, slots, Slot};
use std::{hint::black_box, time::Instant};

fn hidden([x, y, z]: Slot) -> bool {
    let v = ((x as u64) << 42) ^ ((y as u64) << 21) ^ z as u64;
    (v ^ 0x8a35_21c6_d1e2_f707).wrapping_mul(0xc6a4_a793_5bd1_e995) >> 63 != 0
}

fn main() {
    println!("n\tslots\teps\tsteps\tlayers\tqueries\tmandatory\tupdates\tbuffer_bytes\tmax_width\tcut\tmedian_ns");
    for n in [4, 64, 1 << 20] {
        for eps in [0.1, 1e-3, 1e-5, 1e-7] {
            let mut ns = [0u128; 31];
            let mut calls = 0;
            let mut last = None;
            for t in &mut ns {
                calls = 0;
                let start = Instant::now();
                let p = observe(n, 16, eps, |s| {
                    calls += 1;
                    hidden(black_box(s))
                })
                .unwrap();
                *t = start.elapsed().as_nanos();
                assert_eq!(calls, p.queries);
                assert_eq!(p.cut, 1);
                assert!(p.width() <= eps);
                last = Some(p);
            }
            ns.sort_unstable();
            let p = last.unwrap();
            let must = required(n, eps);
            assert!(calls >= must);
            println!(
                "{n}\t{}\t{eps:.0e}\t16\t{}\t{calls}\t{must}\t{}\t{}\t{:.12e}\t{}\t{}",
                slots(n),
                p.layers,
                p.updates,
                p.bytes,
                p.width(),
                p.cut,
                ns[15]
            );
        }
    }
}
