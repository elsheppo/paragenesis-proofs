//! A 92-bit message for the equal-end experiment in NINETY_TWO.md.
//! Unit area and storage, no earlier contents, absolute tolerance 2^-44.
//! Only the most recent 18 controls are needed at encoding time.
//! No codebook, floating coefficients or iterative decoder.
pub mod receiver;
pub const HORIZON: usize = 18;
pub const BITS: usize = 92;
pub const Q: i128 = 1 << 62;
pub const P: i128 = 1 << 55;
pub const EPS: i128 = 1 << 18; // units of 1/Q
const STEP: i128 = 255 << 11;
const MOD: [i128; 3] = [4_100_000_000_001, 5_400_000_001, 160_001];
pub const LABELS: u128 = (MOD[0] * MOD[1] * MOD[2]) as u128;
// f = current - m0 z - m1 z^2 - ... . Coefficients rounded toward zero.
// Their exact aggregate error bound is checked by certificate().
pub(crate) const CURRENT: i128 = 2131139233011397477;
pub(crate) const M: [i128; HORIZON] = [
    1972282120091419577,
    144466129382279404,
    13069202208349117,
    1200201264114032,
    110394996439052,
    10156049023371,
    934350326727,
    85959888892,
    7908280921,
    727559218,
    66935206,
    6158016,
    566535,
    52121,
    4795,
    441,
    40,
    3,
];
// Short linear predictors for the centered return, denominator P.
// Derived by projecting each row on the first min(i,3) moment rows.
// Only the verified residual inequalities matter for the result.
const G: [[i128; 3]; HORIZON] = [
    [0, 0, 0],
    [2639044789083354, 0, 0],
    [-18980459151883, 3518488769334617, 0],
    [47984328232, -40840161936834, 3752883185254959],
    [5082153588, -4221627688434, 350232372016876],
    [475449015, -393589038463, 32276858787113],
    [43830745, -36268071923, 2970080271349],
    [4033418, -3337296836, 273253305724],
    [371084, -307037398, 25139290396],
    [34139, -28247418, 2312807235],
    [3140, -2598754, 212777508],
    [288, -239084, 19575460],
    [26, -21995, 1800935],
    [2, -2023, 165685],
    [0, -186, 15243],
    [0, -17, 1402],
    [0, -1, 129],
    [0, 0, 11],
];

fn prediction(i: usize, y: &[i128; 3]) -> i128 {
    G[i][0] * y[0] + G[i][1] * y[1] + G[i][2] * y[2]
}
fn nearest(x: i128, den: i128) -> i128 {
    (x + den / 2).div_euclid(den)
}
/// Fixed inputs in 0..=Q, newest first. Earlier zero padding is implicit.
/// Return exactly 12 little-endian bytes with a fixed zero upper nibble.
/// That nibble is padding and can be omitted on a bit stream.
pub fn encode_fixed(past: &[u64]) -> [u8; 12] {
    let (label, _) = bins(past, STEP, MOD);
    serialize(label)
}
fn bins(past: &[u64], step: i128, moduli: [i128; 3]) -> (i128, i128) {
    let mut label = 0;
    let mut first = 0;
    for i in (0..3).rev() {
        let mut v = 0i128;
        for (j, &a) in M[i..].iter().enumerate() {
            let x = i128::from(past.get(j).copied().unwrap_or(0));
            assert!(x <= Q);
            v += a * (x - Q / 2);
        }
        let bin = nearest(v, Q * step);
        label = label * moduli[i] + bin.rem_euclid(moduli[i]);
        if i == 0 {
            first = bin;
        }
    }
    (label, first)
}
fn serialize(label: i128) -> [u8; 12] {
    let mut msg = [0; 12];
    msg.copy_from_slice(&label.to_le_bytes()[..12]);
    msg
}
pub fn encode(past: &[f64]) -> [u8; 12] {
    encode_fixed(&inputs(past))
}
fn inputs(past: &[f64]) -> [u64; HORIZON] {
    let mut x = [0; HORIZON];
    for (p, &v) in x.iter_mut().zip(past) {
        assert!((0.0..=1.).contains(&v));
        *p = (v * Q as f64) as u64;
    }
    x
}
/// The denominator of all reported returns is Q*P. Append zeros forever.
/// Reject unused labels, including a nonzero padding nibble.
pub fn decode_fixed(msg: [u8; 12]) -> Option<[i128; HORIZON]> {
    let mut bytes = [0; 16];
    bytes[..12].copy_from_slice(&msg);
    let label = u128::from_le_bytes(bytes);
    if label >= LABELS {
        return None;
    }
    Some(unpack(label as i128, STEP, MOD).0)
}
fn unpack(mut code: i128, step: i128, moduli: [i128; 3]) -> ([i128; HORIZON], i128) {
    let mut n = [0; 3];
    for (i, &modulus) in moduli.iter().enumerate() {
        let residue = code % modulus;
        code /= modulus;
        let wraps = nearest(prediction(i, &n) - P * residue, P * modulus);
        n[i] = residue + modulus * wraps;
    }
    let mut y = [0; HORIZON];
    let mut shift = 0;
    for i in (0..HORIZON).rev() {
        shift += M[i];
        let v = if i < 3 { n[i] * P } else { prediction(i, &n) };
        y[i] = (shift * (P / 2) + v * step).clamp(0, Q * P);
    }
    (y, n[0])
}
pub fn decode(msg: [u8; 12]) -> Option<[f64; HORIZON]> {
    decode_fixed(msg).map(|y| y.map(|a| a as f64 / (Q * P) as f64))
}

#[derive(Debug)]
pub struct Certificate {
    /// Lower integer numerators of the two oriented minors, denominator 2^123.
    pub volume: [i128; 2],
    /// Ceiling of the convolution residual norm, in 1/Q units.
    pub residual: i128,
    /// L1 errors, including all past and future truncation and input rounding.
    pub approximation: i128,
    /// Sufficient modulus for each of the three digits.
    pub minimum: [i128; 3],
    /// Total absolute error, rounded up to integer units, before f64 conversion.
    pub fixed_error: [i128; HORIZON],
}
/// Deterministic short proof with checked-size integers. See NINETY_TWO.md
/// for the analytic factorial tail and the extension beyond 18 returns.
pub fn certificate() -> Certificate {
    const {
        assert!(LABELS <= 1u128 << BITS);
    }
    verify(STEP, MOD)
}
fn verify(step: i128, moduli: [i128; 3]) -> Certificate {
    // Q-scaled signed coefficients of C=cosh(sqrt(1-z)/2)
    // and S=sinh(sqrt(1-z)/2)/(sqrt(1-z)/2).
    let mut c = [0i128; HORIZON + 1];
    let mut s = c;
    let mut denom = 1i128;
    for j in 0i128..=12 {
        let mut choose = 1;
        for k in 0..=j {
            c[k as usize] += choose * Q / denom;
            s[k as usize] += choose * Q / (denom * (2 * j + 1));
            choose = -choose * (j - k) / (k + 1);
        }
        denom *= 4 * (2 * j + 1) * (2 * j + 2);
    }
    // Each polynomial has <=91 truncations of <1/Q and <1/Q tail.
    // A signed series inverse on the finite prefix has L1 norm <=100/99.
    assert!(100 * (c[0] - c[1..].iter().map(|v| v.abs()).sum::<i128>() - 92) > 99 * Q);
    assert!(CURRENT + M.iter().sum::<i128>() < Q && M.iter().all(|&v| v >= 0));
    let mut residual = 0;
    for i in 0..=HORIZON {
        let mut v = 2 * c[i] * CURRENT;
        for j in 0..i {
            v -= 2 * c[j] * M[i - 1 - j];
        }
        v -= Q * (s[i] - if i == 0 { 0 } else { s[i - 1] });
        residual += v.abs();
    }
    let residual = (residual + 2 * Q - 1) / (2 * Q);
    let coefficient_error = ((residual + 184) * 100 + 98) / 99;
    // sum beyond the last moment <= .5 * (.1)^18 < 3/Q
    let approximation = coefficient_error + 3 + 1;
    assert!(approximation <= 260);
    // First three outputs on four independent controls. The two
    // positive minors already exceed the volume affordable in 91 bits.
    let minor = |last: usize| {
        let lower = |i: usize| (M[i] - coefficient_error) >> 21;
        let upper = |i: usize| (M[i] + coefficient_error + (1 << 21) - 1) >> 21;
        let cols = [0, 1, last];
        let mut det = 0;
        for j in 0..3 {
            let [a, b, c] = [cols[j], cols[(j + 1) % 3], cols[(j + 2) % 3]];
            det += lower(a) * lower(1 + b) * lower(2 + c) - upper(a) * upper(1 + c) * upper(2 + b);
        }
        det
    };
    let volume = [minor(2), minor(3)];
    assert!(volume[0] > (1 << 84) && volume[1] > 0);
    assert!(volume[0] + volume[1] > 1 << 85); // 123+91-3*43
    let mut minimum = [0; 3];
    let mut fixed_error = [0; HORIZON];
    for i in 0..HORIZON {
        let norm = G[i].iter().map(|v| v.abs()).sum::<i128>();
        let mut err = 0;
        for j in 0..HORIZON {
            let col = |r: usize| M.get(j + r).copied().unwrap_or(0);
            err += (P * col(i) - prediction(i, &[col(0), col(1), col(2)])).abs();
        }
        if i < 3 {
            assert!(G[i][i..].iter().all(|&v| v == 0));
            minimum[i] = (err + step * (P + norm)) / (P * step) + 1;
            assert!(moduli[i] >= minimum[i]);
            fixed_error[i] = approximation + step / 2;
        } else {
            fixed_error[i] = approximation + (err + step * norm + 2 * P - 1) / (2 * P);
        }
        assert!(fixed_error[i] + 512 < EPS);
    }
    Certificate {
        volume,
        residual,
        approximation,
        minimum,
        fixed_error,
    }
}
