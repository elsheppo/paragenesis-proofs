use causal_matter::aperture::{bits, CRITICAL};
fn main() {
    println!("n\teps\tupper\tbits\tread_sites\tmax_digits\tpasses\tcharged_slits\ts\twidth");
    for n in [1, 64, 4096, 1 << 40] {
        for eps in [1., 1e-2, 1e-3, 1e-4, 1e-5, 1e-6] {
            for upper in [false, true] {
                let mut calls = 0;
                let p = bits(n, CRITICAL, eps, 18, |i, k| {
                    calls += 1;
                    if i == 1 {
                        k == 2 || (upper && k == 1)
                    } else {
                        k == 1
                    }
                })
                .unwrap();
                let s = if upper { 7 } else { 6 };
                assert_eq!(calls, p.bits);
                assert_eq!(p.trace.cut, [s, s]);
                println!(
                    "{n}\t{eps}\t{}\t{}\t{}\t{}\t{}\t{}\t{s}\t{:.9e}",
                    upper as u8,
                    p.bits,
                    p.sites,
                    p.max_depth,
                    p.passes,
                    p.evaluated,
                    p.trace.width()
                );
            }
        }
    }
}
