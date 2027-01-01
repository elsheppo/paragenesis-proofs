//! Exhaust the 18-bit input cube, then probe long fractional histories.
//! The certificate covers every input, including non-binary histories.
use causal_matter::network::exchange::residence::codec::*;
fn sine_reference() -> [f64; HORIZON] {
    let mut h = [0.; HORIZON];
    h[0] = 0.5 * 0.5f64.tanh() + 0.25 / 0.5f64.cosh().powi(2);
    for k in (0..65536).rev() {
        let r = 1. / (1. + (std::f64::consts::PI * (2 * k + 1) as f64).powi(2));
        let mut v = 4. * r * (1. - r);
        for m in &mut h[1..] {
            v *= r;
            *m += v;
        }
    }
    h
}
fn audit() {
    let c = certificate();
    let coeff = sine_reference();
    let mut worst = [0f64; HORIZON];
    let mut past = [0.; 43];
    let mut random = 0x123456789abcdef0u64;
    for i in 0..(1usize << HORIZON) + 16384 {
        if i < (1 << HORIZON) {
            for (j, v) in past[..HORIZON].iter_mut().enumerate() {
                *v = ((i >> j) & 1) as f64;
            }
        } else {
            for v in &mut past {
                random = random
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                *v = (random >> 11) as f64 / (1u64 << 53) as f64;
            }
        }
        let msg = encode(&past);
        assert_eq!(msg[11] >> 4, 0);
        let y = decode(msg).unwrap();
        for (t, val) in y.into_iter().enumerate() {
            let actual = coeff[t..]
                .iter()
                .zip(&past)
                .map(|(m, u)| m * u)
                .sum::<f64>();
            let err = (actual - val).abs();
            worst[t] = worst[t].max(err);
            assert!(err < 2f64.powi(-44));
        }
    }
    println!("tick\tmeasured_abs\tcertificate_q62\tmax_with_binary64\tlimit\tminimum_modulus\tconvolution_q62\tapproximation_q62\tminor012_q123\tminor013_q123\tlabels");
    for (i, e) in worst.iter().enumerate() {
        println!(
            "{}\t{:.8e}\t{}\t{:.10e}\t{:.10e}\t{}\t{}\t{}\t{}\t{}\t{}",
            i + 1,
            e,
            c.fixed_error[i],
            (c.fixed_error[i] + 512) as f64 / Q as f64,
            2f64.powi(-44),
            c.minimum.get(i).copied().unwrap_or_default(),
            c.residual,
            c.approximation,
            c.volume[0],
            c.volume[1],
            LABELS
        );
    }
}
fn main() {
    audit()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn coverage() {
        audit()
    }
    #[test]
    fn padding() {
        let mut longest = [0xff; 12];
        longest[11] = 0x10;
        assert!(decode_fixed(longest).is_none());
        assert_eq!(encode(&[]), encode(&[0.; 128]));
        assert_eq!(encode(&[1.; 18]), encode(&[1.; 128]));
        for u in [0, 1, LABELS - 1, LABELS, (1 << 92) - 1] {
            let label = u.to_le_bytes()[..12].try_into().unwrap();
            assert_eq!(decode_fixed(label).is_some(), u < LABELS);
        }
    }
    #[test]
    fn fixed_and_float_agree() {
        let v = [0., 1., 0.5, 0.125, 0.75, 2f64.powi(-62)];
        let msg = encode_fixed(&v.map(|x| (x * Q as f64) as u64));
        assert_eq!(msg, encode(&v));
        let y = decode_fixed(msg).unwrap();
        assert!(y[0] > 0 && y[0] > y[1]);
    }
}
