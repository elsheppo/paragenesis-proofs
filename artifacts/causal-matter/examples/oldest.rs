//! A 92-bit message can depend on the oldest of hundreds of inputs.
use causal_matter::network::exchange::residence::codec::{self, receiver::*};
use std::time::Instant;
fn probe() {
    let all = adversary(256);
    println!("n\tflips\tprefix_lower\treads\tdepth\tfractional_bits\tlabel_bits\toldest_word\tseal\tchanged_seal\tsame_18_control_message\tsharp_lower\tsharp_reads\tsharp_depth\toldest_depth\tallocation\twords_hex\tus");
    for n in [1usize, 2, 4, 8, 16, 32, 64, 128, 256] {
        let start = Instant::now();
        let w = &all[..n];
        let count = flips(w);
        assert_eq!(count, n);
        let mut visits = vec![0; n];
        let q = observe(n, |i, d| {
            assert_eq!(d, visits[i] + 1);
            visits[i] = d;
            d <= 7 && (w[i] >> (7 - d)) & 1 != 0
        });
        assert_eq!(q.clock, Some(Seal::Five));
        assert_eq!(visits.iter().sum::<usize>(), q.reads);
        let mut seen = vec![0; n];
        let sharp = allocate(n, |i, d| {
            assert_eq!(d, seen[i] + 1);
            seen[i] = d;
            d <= 7 && (w[i] >> (7 - d)) & 1 != 0
        });
        assert_eq!(seen, sharp.depths);
        assert_eq!(sharp.anchor, w);
        assert_eq!(sharp.query.clock, Some(Seal::Five));
        assert_eq!(sharp.anchor_lower, sharp.query.reads);
        assert!(sharp.query.reads <= q.reads);
        let mut x: Vec<_> = w.iter().map(|&v| v as f64 / 128.).collect();
        let a = encode_complete(&x);
        let raw = codec::encode(&x);
        x[n - 1] = 1.;
        let b = encode_complete(&x);
        let same = raw == codec::encode(&x);
        assert!(n <= 18 || same);
        let [u, v] = [a, b].map(|m| forecast(m).unwrap().clock.tick());
        assert_eq!([u, v], [5, 4]);
        let us = start.elapsed().as_micros();
        let alloc = seen
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let hex = w.iter().map(|x| format!("{x:02x}")).collect::<String>();
        // 1/r>2^3.442 and log2(1.08/.29)<1.9. Here n is dyadic.
        let lower = (3442 * n * (n - 1) / 2 + 1000 * n * n.ilog2() as usize)
            .saturating_sub(1900 * n)
            .div_ceil(1000);
        assert!(lower <= q.reads);
        println!("{n}\t{count}\t{lower}\t{}\t{}\t{}\t92\t{}\t{u}\t{v}\t{same}\t{}\t{}\t{}\t{}\t{alloc}\t{hex}\t{us}",q.reads,q.max_depth,q.fractional_bits,w[n-1],sharp.anchor_lower,sharp.query.reads,sharp.query.max_depth,seen[n-1]);
    }
}
fn main() {
    probe()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn histories() {
        probe()
    }
}
