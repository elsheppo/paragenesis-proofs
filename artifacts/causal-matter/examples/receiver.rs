//! Independent control for the receiver protocol. No predictor coefficients
//! in this reference. Use compensated pairs and a Riccati series for the line.
use causal_matter::network::exchange::residence::codec::{self, receiver::*};
use std::ops::{Add, Div, Mul, Neg, Sub};
#[derive(Clone, Copy, Debug, Default)]
struct Pair(f64, f64);
fn v(x: f64) -> Pair {
    Pair(x, 0.)
}
fn renorm(a: f64, b: f64) -> Pair {
    let y = a + b;
    let d = y - a;
    Pair(y, (a - (y - d)) + (b - d))
}
impl Add for Pair {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        let z = renorm(self.0, r.0);
        renorm(z.0, z.1 + self.1 + r.1)
    }
}
impl Neg for Pair {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0, -self.1)
    }
}
impl Sub for Pair {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        self + (-r)
    }
}
impl Mul for Pair {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        let p = self.0 * r.0;
        renorm(p, self.0.mul_add(r.0, -p) + self.0 * r.1 + self.1 * r.0)
    }
}
impl Div for Pair {
    type Output = Self;
    fn div(self, r: Self) -> Self {
        let a = self.0 / r.0;
        renorm(a, (self - r * v(a)).0 / r.0)
    }
}
impl Pair {
    fn pos(self) -> Self {
        if self.0 > 0. {
            self
        } else {
            v(0.)
        }
    }
    fn abs(self) -> f64 {
        self.0.abs()
    }
    fn from_fixed(x: i128) -> Self {
        let hi = x as f64;
        Self(hi, (x - hi as i128) as f64) * v(1. / UNIT as f64)
    }
}
struct Source {
    current: Pair,
    m: [Pair; 48],
}
impl Source {
    fn new() -> Self {
        let mut e = v(1.);
        for i in (1..=48).rev() {
            e = v(1.) + e / v(i as f64);
        }
        let mut f = [v(0.); 49];
        f[0] = (e - v(1.)) / (e + v(1.));
        for n in 0..48 {
            let mut a = v(4. * n as f64 - 2.) * f[n];
            a = a + v(match n {
                0 => -1.,
                1 => 1.,
                _ => 0.,
            });
            for j in 0..=n {
                a = a + f[j] * f[n - j]
            }
            f[n + 1] = a / v(4. * (n + 1) as f64);
        }
        Self {
            current: f[0],
            m: std::array::from_fn(|j| -f[j + 1]),
        }
    }
    fn simulate(&self, x: &[f64]) -> Truth {
        let mut y = [v(0.); 5];
        let mut total = v(0.);
        let mut held = self.current;
        for (j, &input) in x.iter().take(43).enumerate() {
            if input != 0. {
                for (i, u) in y.iter_mut().enumerate() {
                    *u = *u + v(input) * self.m[i + j];
                }
                total = total + v(input) * held;
            }
            held = held - self.m[j];
        }
        let mut inventory = total;
        let mut trapped = v(0.);
        let mut deposited = v(0.);
        let mut c = [v(0.); 5];
        let mut q = c;
        let mut h = c;
        let mut drift: f64 = 0.;
        let mut height = v(1.);
        let mut gap = v(0.);
        let mut previous = v(0.);
        for t in 0..5 {
            let external = v(match t {
                3 => 64.375,
                4 => 1.,
                _ => 0.,
            });
            total = total + external;
            let mut history = y[t];
            for (j, &u) in c[..t].iter().enumerate() {
                history = history + u * self.m[t - j - 1];
            }
            c[t] = (external + previous + height * history) / (v(129.) + height * self.current);
            previous = c[t];
            let transfer = self.current * c[t] - history;
            inventory = inventory + transfer;
            q[t] = v(128.) * c[t];
            deposited = deposited + q[t];
            if t == 3 {
                gap = deposited - v(64.);
            }
            h[t] = (height - q[t] / v(64.)).pos();
            trapped = trapped + (height - h[t]) * inventory;
            height = h[t];
            // Balances per end, including half the tube and half its trapped liquid.
            let err = (deposited + trapped + inventory * height + c[t] - total).abs();
            drift = drift.max(err);
        }
        assert!(h[2].0 > 0. && h[4].0 == 0. && trapped.0 > 0.);
        Truth {
            q,
            h,
            clock: if h[3].0 > 0. { Seal::Five } else { Seal::Four },
            gap,
            drift,
        }
    }
}
struct Truth {
    q: [Pair; 5],
    h: [Pair; 5],
    clock: Seal,
    gap: Pair,
    drift: f64,
}
#[derive(Default)]
struct Survey {
    counted: usize,
    early: usize,
    extra: usize,
    refused: usize,
    peak: f64,
    height: f64,
    post: f64,
    drift: f64,
}
impl Survey {
    fn trial(&mut self, reference: &Source, x: &[f64]) {
        let truth = reference.simulate(x);
        let code = encode_complete(x);
        assert_eq!(Some(code), recorded(x, truth.clock));
        match try_encode(x) {
            Ok(u) => assert_eq!(code, u),
            Err(_) => self.refused += 1,
        }
        self.extra += usize::from(
            recorded(
                x,
                if truth.clock == Seal::Five {
                    Seal::Four
                } else {
                    Seal::Five
                },
            )
            .is_some(),
        );
        let f = forecast(code).unwrap();
        assert_eq!(f.clock, truth.clock);
        assert_eq!(code[11] >> 4, 0);
        self.early += usize::from(truth.clock == Seal::Four);
        self.counted += 1;
        self.drift = self.drift.max(truth.drift);
        let mut exact = v(0.);
        for tick in 1..=17 {
            exact = if tick <= 5 {
                truth.q[tick - 1]
            } else {
                exact / v(129.)
            };
            let err = (Pair::from_fixed(f.increment(tick)) - exact).abs();
            self.peak = self.peak.max(err);
            if tick > truth.clock.tick() {
                self.post = self.post.max(err);
            }
            if tick <= 5 {
                self.height = self
                    .height
                    .max((Pair::from_fixed(f.remaining[tick - 1]) - truth.h[tick - 1]).abs());
            }
        }
    }
    fn report(self, name: &str) {
        let eps = TOL as f64 / UNIT as f64;
        println!(
            "{name}\t{}\t{}\t{}\t{}\t{}\t{:.7e}\t{:.7e}\t{:.7e}\t{:.3e}\t{}",
            self.counted,
            self.early,
            self.counted - self.early,
            self.refused,
            self.extra,
            self.peak,
            self.height,
            self.post,
            self.drift,
            COUNT
        );
        assert!(self.peak < eps && self.post < eps && self.height < eps);
        assert!(self.drift < 1e-26);
        assert!(self.early > 0 && self.early < self.counted);
    }
}
fn straddle(s: &Source) -> [f64; 2] {
    let (mut l, mut r) = (0., 1.);
    for _ in 0..64 {
        let x = (l + r) * 0.5;
        if s.simulate(&[x]).gap.0 < 0. {
            l = x
        } else {
            r = x
        }
    }
    assert_eq!(l.next_up(), r);
    [l, r]
}
fn experiment() {
    let spec = check();
    assert!(spec.approximation <= 260);
    let source = Source::new();
    let mut survey = Survey::default();
    println!("group\ttrials\tseal4\tseal5\trefinements\tambiguous_before_refinement\tmax_increment\tmax_height\tmax_post\tmax_drift\tlabels");
    for i in 0..1 << 18 {
        let x: [f64; 18] = std::array::from_fn(|j| ((i >> j) & 1) as f64);
        survey.trial(&source, &x);
    }
    assert_eq!(survey.refused, 0);
    survey.report("binary");
    survey = Survey::default();
    let mut state = 592847u64;
    for _ in 0..16384 {
        let x: [f64; 43] = std::array::from_fn(|_| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 11) as f64 / (1u64 << 53) as f64
        });
        survey.trial(&source, &x);
    }
    survey.report("fractional");
    survey = Survey::default();
    let [l, r] = straddle(&source);
    for j in 0..=256 {
        for x in [
            f64::from_bits(l.to_bits() - j),
            f64::from_bits(r.to_bits() + j),
        ] {
            survey.trial(&source, &[x]);
        }
    }
    assert!(survey.refused >= 2 && survey.refused < survey.counted);
    assert_eq!(codec::encode(&[l]), codec::encode(&[r]));
    assert_ne!(recorded(&[l], Seal::Five), recorded(&[r], Seal::Four));
    eprintln!(
        "straddle {l:.17} {r:.17} gaps {:.9e} {:.9e}",
        source.simulate(&[l]).gap.0,
        source.simulate(&[r]).gap.0
    );
    survey.report("straddle");
}
fn main() {
    experiment()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn feedback() {
        experiment()
    }
    #[test]
    fn impossible_clock_or_padding() {
        assert!(recorded(&[0.; 7], Seal::Four).is_none());
        assert!(recorded(&[1.; 7], Seal::Five).is_none());
        assert!(forecast([255; 12]).is_none());
        assert!(forecast(COUNT.to_le_bytes()[..12].try_into().unwrap()).is_none());
        for n in [0, COUNT - 1] {
            assert!(forecast(n.to_le_bytes()[..12].try_into().unwrap()).is_some())
        }
    }
}
