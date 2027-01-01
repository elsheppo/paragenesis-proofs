//! Four positive phases for the unit continuous passage. See LOOPS.md.
//! A phase is fixed on an oriented face. A fresh opportunity to empty
//! occurs each epoch after the first. The same film can refill.
use super::{CURRENT, M};
const Q: i128 = 1 << 62;
const MODES: [(i128, i128); 4] = [
    (2135865347827011, 267827229792910777),
    (16630565354413890, 225839130980508147),
    (51316980796306244, 445586572044270805),
    (424273584203493416, 3672433085609698175),
];
pub fn schedule(mut x: u64, t: usize) -> u16 {
    assert!(x < (1 << 60) && (1..=16).contains(&t));
    let mut n = 1_u64 << 60;
    for (i, (r, w)) in MODES.iter().enumerate() {
        let size = if i == 3 { n } else { (*w >> 2) as u64 };
        if x < size {
            n = size;
            let mut out = 0;
            for j in 1..t {
                let hold = ((n as i128 * r) >> 62) as u64;
                if x < hold {
                    out |= 1 << j;
                    n = hold;
                } else {
                    x -= hold;
                    n -= hold;
                }
            }
            return out;
        }
        x -= size;
        n -= size;
    }
    unreachable!()
}
/// Verify the dyadic moments for all temporal prefixes, using only
/// positive products. No eigenvalue solver or floating reference needed.
pub fn certificate() -> i128 {
    assert_eq!(MODES.iter().map(|m| m.1).sum::<i128>(), Q);
    let mut target = CURRENT;
    let mut worst = 0;
    for (j, m) in M.iter().enumerate().take(16) {
        let mut sum = 0;
        for (r, w) in MODES {
            assert!(r > 0 && r < Q / 10 && w > 0);
            let mut v = w;
            for _ in 0..j {
                v = (v * r) >> 62;
            }
            sum += v;
        }
        worst = worst.max((target * Q / CURRENT - sum).abs());
        target -= m;
    }
    assert!(worst <= 16);
    worst
}
pub fn bound(t: usize) -> f64 {
    let a = (t - 1) as i32;
    let err = 197. / CURRENT as f64 + 24. / Q as f64;
    0.5 * 3f64.powi(a) * err + 4. * 2f64.powi(a) / (1u64 << 60) as f64
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn moments() {
        let residual = certificate();
        assert!(bound(8) < 1.1e-13);
        assert!(residual <= 16);
        for t in 1..=16 {
            assert_eq!(schedule(0, t) & (1 << 1), if t > 1 { 2 } else { 0 });
            assert_eq!(schedule((1 << 60) - 1, t), 0);
        }
    }
}
