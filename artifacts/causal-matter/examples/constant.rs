//! Integer enclosure of the long-history probability ratio in RISK.md.
//! Dyadic outward arithmetic, enumerating sparse improvements only.
const U: i128 = 1i128 << 57;
#[derive(Clone, Copy, Debug)]
struct Range(i128, i128);
impl Range {
    fn add(self, b: Range) -> Range {
        Range(self.0 + b.0, self.1 + b.1)
    }
    fn sub(self, b: Range) -> Range {
        Range(self.0 - b.1, self.1 - b.0)
    }
    fn scale(self, a: i128) -> Range {
        assert!(a >= 0);
        Range(self.0 * a, self.1 * a)
    }
    fn over(self, d: i128) -> Range {
        assert!(d > 0);
        Range(self.0.div_euclid(d), -(-self.1).div_euclid(d))
    }
    fn mul(self, b: Range) -> Range {
        assert!(self.0 >= 0 && b.0 >= 0);
        Range(self.0 * b.0, self.1 * b.1).over(U)
    }
    fn tail(self) -> Range {
        Range(self.0, self.1 + 1)
    }
}
fn fraction(n: i128, d: i128) -> Range {
    Range(n * U, n * U).over(d)
}
// For 1<=a/b<=2, the atanh argument is <=1/3. All omitted
// terms starting with degree 41 sum to less than 2^-57.
fn logarithm(a: i128, b: i128) -> Range {
    assert!(a >= b && a <= 2 * b);
    let u = fraction(a - b, a + b);
    let z = u.mul(u);
    let mut sum = Range(0, 0);
    let mut p = u;
    for k in 0..20 {
        sum = sum.add(p.scale(2).over(2 * k + 1));
        p = p.mul(z);
    }
    sum.tail()
}
fn ratio(integral: Range) -> Range {
    let a = integral.add(fraction(3, 4));
    assert!(a.1 < 4 * U);
    let mut y = Range(U, U);
    for k in (1..=47).rev() {
        y = Range(U, U).add(y.mul(a).over(k));
    }
    let y = y.tail();
    Range(4 * U * U / y.1, (4 * U * U + y.0 - 1) / y.0)
}
type Frac = (i128, i128);
fn gain(j: i128, v: i128) -> Range {
    // New gain over all shorter backward runs is positive part of
    // the minimum of j lines. Include the zero line for subdivision.
    let mut lines = vec![(0, 0)];
    for k in 0..j {
        lines.push((j - k, v - (v % (1 << k))));
    }
    let mut cuts: Vec<Frac> = vec![(1, 2), (1, 1)];
    for (i, &(a, b)) in lines.iter().enumerate() {
        for &(c, d) in &lines[..i] {
            let den = (b - d).abs();
            let num = (a - c) * (b - d).signum();
            if num < den && den < 2 * num {
                cuts.push((num, den))
            }
        }
    }
    cuts.sort_unstable_by(|&(a, b), &(c, d)| (a * d).cmp(&(b * c)));
    cuts.dedup_by(|&mut (a, b), &mut (c, d)| a * d == b * c);
    let mut value = Range(0, 0);
    for pair in cuts.windows(2) {
        let [(l, s), (h, t)] = [pair[0], pair[1]];
        let inspect = |&(a, b): &(i128, i128)| a * (t + s) - b * (h + l);
        let &(a, b) = lines[1..].iter().min_by_key(|&p| inspect(p)).unwrap();
        if inspect(&(a, b)) > 0 {
            let term = logarithm(h * s, l * t)
                .scale(a)
                .sub(fraction(h * s - l * t, s * t).scale(b));
            value = value.add(term);
        }
    }
    value
}
fn bounds() -> Range {
    let mut sum = Range(0, 0);
    let mut out = Range(0, U);
    println!(
        "backward\tunit\tintegral_lo\tintegral_hi\tratio_lo\tratio_hi\tdecimal_lo\tdecimal_hi"
    );
    for j in 1..=56 {
        let mut amount = Range(0, 0);
        for v in 0..2 * j {
            amount = amount.add(gain(j, v));
        }
        sum = sum.add(amount.over(1 << j));
        if [8, 16, 24, 32, 40, 48, 56].contains(&j) {
            let tail = fraction(2 * (j * j + 4 * j + 6), 1 << j);
            let bracket = Range(sum.0, sum.1 + tail.1);
            out = ratio(bracket);
            let decimal = out.scale(1_000_000_000_000).over(U);
            println!(
                "{j}\t{U}\t{}\t{}\t{}\t{}\t0.{:012}\t0.{:012}",
                bracket.0, bracket.1, out.0, out.1, decimal.0, decimal.1
            );
        }
    }
    out
}
fn main() {
    let c = bounds();
    assert!(c.0 * 1_000_000 > 416_105 * U && c.1 * 1_000_000 < 416_107 * U);
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn enclose() {
        main()
    }
    #[test]
    fn direct_averages() {
        // Compare the envelope calculation to enumeration of all words
        // at a fixed set of uniform t midpoints through j=11.
        for j in 1..12 {
            let mut check = 0.;
            let mut exact = Range(0, 0);
            for v in 0..1i128 << j {
                if v < 2 * j {
                    exact = exact.add(gain(j, v))
                }
                for i in 0..128 {
                    let t = 0.5 + (i as f64 + 0.5) / 256.;
                    let mut best: f64 = 0.;
                    for k in 0..j {
                        best = best.max(k as f64 - t * (v % (1 << k)) as f64)
                    }
                    check += (j as f64 - t * v as f64 - best).max(0.) / t / 256.;
                }
            }
            assert!((check - exact.0 as f64 / U as f64).abs() < 0.002);
        }
    }
}
