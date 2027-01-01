//! Integer log comparisons for large binomial and hypergeometric draws.
//! The proposal is a two-sided sequence of uniform blocks with halving weights.
//! No variable-precision exponentials or machine log/gamma are assumed.
use super::tape::{Coins, PRIME};
use std::sync::OnceLock;

pub const MAX: u64 = 1 << 40;
const ONE: i128 = 1 << 68;
const HALF: u32 = 58;
const BITS: u32 = 2 * HALF;
const MASK: u128 = (1 << HALF) - 1;

// floor(a*b/2^116) for nonnegative unit fractions. Cross-term plus
// low carry fits in u128. Avoid a 232-bit product.
fn times(a: u128, b: u128) -> u128 {
    let (h, l) = (a >> HALF, a & MASK);
    let (j, k) = (b >> HALF, b & MASK);
    h * j + ((h * k + j * l + ((l * k) >> HALF)) >> HALF)
}
fn frac(a: u128, b: u128) -> u128 {
    let x = a << HALF;
    ((x / b) << HALF) + (((x % b) << HALF) / b)
}
// 2 atanh(a/b), 0 <= 3a <= b <= 2^63.
fn ln_part(a: u128, b: u128) -> u128 {
    let mut v = frac(a, b);
    let z2 = times(v, v);
    let mut sum = v;
    for j in 1..40 {
        v = times(v, z2);
        if v == 0 {
            break;
        }
        sum += v / (2 * j + 1);
    }
    2 * sum
}
fn log_two() -> u128 {
    static L: OnceLock<u128> = OnceLock::new();
    *L.get_or_init(|| ln_part(1, 3))
}
fn ln(n: u64) -> u128 {
    let e = n.ilog2();
    let leading = 1u128 << e;
    e as u128 * log_two() + ln_part(n as u128 - leading, n as u128 + leading)
}
fn wide(a: u128, b: u64, shift: u32) -> i128 {
    let b = b as u128;
    (((a >> shift) * b) + (((a & ((1 << shift) - 1)) * b) >> shift)) as i128
}
fn scale(n: u64) -> i128 {
    (ln(n) >> (BITS - 68)) as i128
}
fn stirling(n: u64) -> i128 {
    let mut s = wide(ln(n), 2 * n + 1, BITS - 68 + 1) - n as i128 * ONE;
    let n = n as i128;
    let mut p = ONE / n;
    for den in [12, -360, 1260, -1680, 1188] {
        s += p / den;
        if p < 360 {
            break;
        }
        p /= n * n;
    }
    s
}
fn fact(n: u64) -> i128 {
    // log(n!) minus the same constant for every n, including zero.
    static SMALL: OnceLock<[i128; 65]> = OnceLock::new();
    if n > 64 {
        return stirling(n);
    }
    SMALL.get_or_init(|| {
        let mut t = [0; 65];
        t[64] = stirling(64);
        for i in (1..=64).rev() {
            t[i - 1] = t[i] - scale(i as u64);
        }
        t
    })[n as usize]
}

#[derive(Clone, Copy, Debug)]
pub enum Law {
    Bin { n: u64, yes: u64, total: u64 },
    Urn { n: u64, yes: u64, take: u64 },
}
impl Law {
    pub fn bounds(self) -> (u64, u64, u64) {
        match self {
            Self::Bin { n, yes, total } => {
                assert!(n <= MAX && yes <= total && total > 0 && total <= 1 << 60);
                if yes == total {
                    return (n, n, n);
                }
                if yes == 0 {
                    return (0, 0, 0);
                }
                (
                    0,
                    (((n + 1) as u128 * yes as u128) / total as u128) as u64,
                    n,
                )
            }
            Self::Urn { n, yes, take } => {
                assert!(n <= MAX && yes <= n && take <= n);
                let mode = (((yes + 1) as u128 * (take + 1) as u128) / (n + 2) as u128) as u64;
                ((yes + take).saturating_sub(n), mode, yes.min(take))
            }
        }
    }
    // numerator and denominator of f(i+1)/f(i)
    fn step(self, i: u64) -> (u128, u128) {
        let pair = match self {
            Self::Bin { n, yes, total } => ((n - i, yes), (i + 1, total - yes)),
            Self::Urn { n, yes, take } => ((yes - i, take - i), (i + 1, n - yes + 1 + i - take)),
        };
        let times = |(a, b): (u64, u64)| a as u128 * b as u128;
        (times(pair.0), times(pair.1))
    }
    fn radius(self, m: u64, max: u64, right: bool) -> u64 {
        // The first falling numerator factor gives R(R-1)<=n.
        // Limiting the search also bounds d*denominator below 2^121.
        let (mut l, mut r) = (0, max.min(1 << 20) + 1);
        while r - l > 1 {
            let d = (l + r) / 2;
            let (a, b) = if right {
                self.step(m + d - 1)
            } else {
                let (x, y) = self.step(m - d);
                (y, x)
            };
            debug_assert!(b >= a && b > 0);
            if d as u128 * (b - a) <= b {
                l = d;
            } else {
                r = d;
            }
        }
        l
    }
    fn norm(self, x: u64) -> i128 {
        match self {
            Self::Bin { n, .. } => fact(x) + fact(n - x),
            Self::Urn { n, yes, take } => {
                fact(x) + fact(yes - x) + fact(take - x) + fact(n - yes + x - take)
            }
        }
    }
    fn log_ratio(self, x: u64, m: u64, base: i128) -> i128 {
        if x == m {
            return 0;
        }
        let mut r = base - self.norm(x);
        if let Self::Bin { yes, total, .. } = self {
            let d = x.abs_diff(m);
            let t = wide(ln(yes), d, BITS - 68) - wide(ln(total - yes), d, BITS - 68);
            r += if x > m { t } else { -t };
        }
        r
    }
    /// Compare consecutive 3-bit prefixes of a uniform number to the
    /// acceptance probability. Never decide against an unresolved prefix
    /// before 60 bits. All i128 comparisons use the same fixed-point scale.
    fn accept(rng: &mut impl Coins, t: i128) -> Option<bool> {
        if t >= 0 {
            return Some(true);
        }
        let mut x = 0;
        for b in (3..=60).step_by(3) {
            x = 8 * x + rng.bits(3)?;
            let v = t + (log_two() >> (BITS - 68)) as i128 * b;
            if scale(x + 1) <= v {
                return Some(true);
            }
            if x > 0 && scale(x) > v {
                return Some(false);
            }
        }
        Some(false)
    }
    fn packed_draw(
        self,
        rng: &mut impl Coins,
        bounds: (u64, u64, u64),
        width: u64,
        base: i128,
    ) -> Option<u64> {
        let (l, m, r) = bounds;
        let size = 2 * width;
        let bits = (size - 1).ilog2() + 6;
        assert!(bits <= 28);
        let limit = 1u64 << bits;
        let cut = limit - limit % size;
        loop {
            let mut g = 0u64;
            while g < 61 && rng.bits(1)? == 0 {
                g += 1;
            }
            if g == 61 {
                continue;
            }
            let v = rng.bits(bits)?;
            if v >= cut {
                continue;
            }
            let d = g * width + (v / 2) % width;
            let x = if v & 1 == 0 {
                if d > r - m {
                    continue;
                }
                m + d
            } else {
                if d >= m - l {
                    continue;
                }
                m - d - 1
            };
            let t = self.log_ratio(x, m, base) + g as i128 * (log_two() >> (BITS - 68)) as i128;
            if Self::accept(rng, t)? {
                return Some(x);
            }
        }
    }
    /// Mode-normalized integer weights. Both walks terminate on the
    /// first zero. The weight sum, each step and both products fit u128.
    fn visit(self, mut f: impl FnMut(u64, u128) -> bool) {
        let (l, m, r) = self.bounds();
        let unit = 1u128 << 90;
        if f(m, unit) {
            return;
        }
        for dir in [false, true] {
            let (mut i, mut w) = (m, unit);
            while if dir { i < r } else { i > l } {
                let (a, b) = if dir {
                    let a = self.step(i);
                    i += 1;
                    a
                } else {
                    i -= 1;
                    let (x, y) = self.step(i);
                    (y, x)
                };
                w = w * a / b;
                if w == 0 {
                    break;
                }
                if f(i, w) {
                    return;
                }
            }
        }
    }
    /// One split reuses the integer ranks remaining after each choice.
    fn tiny(self, rng: &mut impl Coins) -> Option<u64> {
        let Self::Urn { n, .. } = self else {
            unreachable!()
        };
        assert!(n <= 1 << 18);
        // A nontrivial two-token urn has exactly two equiprobable outcomes.
        if n == 2 {
            return rng.bits(1);
        }
        let mut sum = 0u128;
        self.visit(|_, w| {
            sum += w;
            false
        });
        let shift = sum.ilog2() - 63;
        let total = sum >> shift;
        while rng.ranks()?.range < 1 << 62 {
            let n = 60.min(62 - rng.ranks()?.range.ilog2());
            let bits = rng.bits(n)?;
            let r = rng.ranks()?;
            r.v = (r.v << n) + bits as u128;
            r.range <<= n;
        }
        let c = rng.ranks()?;
        let ticket = c.v * total / c.range;
        let mut cur = 0u128;
        let mut chosen = None;
        self.visit(|i, w| {
            let lo = cur >> shift;
            cur += w;
            let hi = cur >> shift;
            if ticket < hi {
                let offset = (lo * c.range).div_ceil(total);
                c.v -= offset;
                c.range = (hi * c.range).div_ceil(total) - offset;
                debug_assert!(c.v < c.range);
                chosen = Some(i);
                return true;
            }
            false
        });
        assert!(chosen.is_some());
        chosen
    }
    /// Raw mode uses a triple per proposal. On cap exhaustion the
    /// mode is feasible and the tape records exhaustion. See error bound.
    pub fn sample(self, rng: &mut impl Coins) -> u64 {
        let (l, m, r) = self.bounds();
        if l == r {
            return m;
        }
        if rng.small() {
            return self.tiny(rng).unwrap_or(m);
        }
        let radius = self
            .radius(m, m - l, false)
            .max(self.radius(m, r - m, true));
        let width = 2 * radius + 1;
        let cut = PRIME - PRIME % (2 * width);
        let base = self.norm(m);
        if rng.packed() {
            return self.packed_draw(rng, (l, m, r), width, base).unwrap_or(m);
        }
        while let Some([u, v, w]) = rng.trial() {
            if u == 0 || v >= cut {
                continue;
            }
            let g = u.trailing_zeros() as u64;
            let d = g * width + (v / 2) % width;
            let x = if v & 1 == 0 {
                if d > r - m {
                    continue;
                }
                m + d
            } else {
                if d + 1 > m - l {
                    continue;
                }
                m - d - 1
            };
            if x == m {
                return x;
            }
            let threshold =
                self.log_ratio(x, m, base) + g as i128 * (log_two() >> (BITS - 68)) as i128;
            if scale(w + 1) - scale(PRIME) <= threshold {
                return x;
            }
        }
        m
    }
}
pub fn bin(r: &mut impl Coins, n: u64, yes: u64, total: u64) -> u64 {
    Law::Bin { n, yes, total }.sample(r)
}
pub fn urn(r: &mut impl Coins, n: u64, yes: u64, take: u64) -> u64 {
    Law::Urn { n, yes, take }.sample(r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::create::tape::TestCoins;
    #[test]
    fn independent_decimal_vectors() {
        // Truncation of 2^68 (log(n!) - log(2π)/2) using 100 decimal
        // digits, direct products to 65 and Bernoulli terms through B16 above.
        for (n, expected) in [
            (0, -271222783063946318665i128),
            (1, -271222783063946318665),
            (2, -66641844740703828108),
            (32, 23800438101110996843070),
            (63, 59056255873717728705520),
            (64, 60283741503657183648860),
            (65, 61515803161774238663783),
            (233, 306900056229153817442236),
            (1234, 2229308522303519351687699),
            (54321, 158768375592644137036833567),
            (12345678, 55855159662292775056738890301),
            (1000000000, 5821280598128442563124649440497),
            (1000000000000, 7860090095157499644919184028444503),
            (1099511627776, 8673046266654857325834327481218545),
        ] {
            let diff = fact(n) - expected;
            assert!(diff.abs() < 128, "n={n} diff={diff}");
        }
    }
    fn audit(law: Law) {
        let (l, m, r) = law.bounds();
        if l == r {
            return;
        }
        let rad = law.radius(m, r - m, true).max(law.radius(m, m - l, false));
        let w = 2 * rad + 1;
        let mut z = 0.;
        for i in l..=r {
            let logp = law.log_ratio(i, m, law.norm(m)) as f64 / ONE as f64;
            let g = if i >= m { (i - m) / w } else { (m - 1 - i) / w };
            assert!(
                logp <= -(g as f64) * std::f64::consts::LN_2 + 1e-14,
                "{law:?} {i} {g}"
            );
            z += logp.exp();
            if i < r {
                let (a, b) = law.step(i);
                let next = law.log_ratio(i + 1, m, law.norm(m)) as f64 / ONE as f64;
                assert!((next - logp - (a as f64 / b as f64).ln()).abs() < 1e-12);
            }
        }
        assert!(z * 4. >= w as f64);
    }
    #[test]
    fn whole_support_audit() {
        for n in 0..=48 {
            for yes in 0..=n {
                if n > 0 {
                    audit(Law::Bin { n, yes, total: n });
                }
                for take in 0..=n {
                    audit(Law::Urn { n, yes, take });
                }
            }
        }
    }
    #[test]
    fn large_and_skewed() {
        let mut rng = TestCoins(43);
        for law in [
            Law::Bin {
                n: MAX,
                yes: (1 << 59) - 123,
                total: 1 << 60,
            },
            Law::Bin {
                n: MAX,
                yes: (1 << 60) - (1 << 26),
                total: 1 << 60,
            },
            Law::Bin {
                n: MAX,
                yes: 1,
                total: 2,
            },
            Law::Bin {
                n: MAX,
                yes: 1,
                total: MAX,
            },
            Law::Bin {
                n: MAX,
                yes: 27,
                total: 64,
            },
            Law::Urn {
                n: MAX,
                yes: MAX - 1,
                take: MAX / 2,
            },
            Law::Urn {
                n: MAX,
                yes: MAX / 4,
                take: MAX / 2,
            },
            Law::Urn {
                n: MAX,
                yes: MAX / 2,
                take: 7,
            },
        ] {
            let (mean, var) = match law {
                Law::Bin { n, yes, total } => {
                    let p = yes as f64 / total as f64;
                    (n as f64 * p, n as f64 * p * (1. - p))
                }
                Law::Urn { n, yes, take } => {
                    let p = yes as f64 / n as f64;
                    (
                        take as f64 * p,
                        take as f64 * p * (1. - p) * (n - take) as f64 / (n - 1) as f64,
                    )
                }
            };
            let trials = 16384;
            let (mut s, mut v) = (0., 0.);
            for _ in 0..trials {
                let z = (law.sample(&mut rng) as f64 - mean) / var.sqrt();
                s += z;
                v += z * z;
            }
            assert!(
                s.abs() < 5. * (trials as f64).sqrt() && (v / trials as f64 - 1.).abs() < 0.08,
                "{law:?}: {s} {v}"
            );
        }
    }
}
