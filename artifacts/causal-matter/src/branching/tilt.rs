//! Conditional first-moment bounds by two integrations by parts.
//! Direct enclosure without sampling or enumerating surviving configurations.
use super::{ratio, sub, Kernel, Pressure, GAMMA, I};
fn positive_diff(x: I, y: I) -> I {
    let z = sub(x, y);
    assert!(z.hi >= 0.);
    I {
        lo: z.lo.max(0.),
        hi: z.hi,
    }
}
fn dot(a: &[I], b: &[I]) -> I {
    a.iter()
        .zip(b)
        .fold(I::default(), |s, (&u, &v)| s.add(u.times(v)))
}
impl Kernel {
    /// O(k²) enclosure of both the probability and its logarithmic slope.
    /// Bounded here to keep reported pressures normalized in binary64.
    pub fn tilt(&self, shift: f64, sign: i8) -> Pressure {
        let k = self.k();
        assert!(k <= 512 && shift.abs() <= 0.125 && (-1..=1).contains(&sign));
        let s = I::point(GAMMA);
        let mut l = 1f64;
        let mut mean = Vec::with_capacity(k);
        let mut cols = vec![I::default(); k];
        for i in 0..k {
            let b = match sign {
                -1 => sub(self.bias[i], self.error[i]),
                1 => self.bias[i].add(self.error[i]),
                _ => self.bias[i],
            };
            let b = sub(b, I::point(shift));
            l = l.min(b.lo);
            let mut m = b;
            for (v, &w) in cols.iter_mut().zip(&self.a[i]) {
                *v = v.add(w);
                m = m.add(w.scale(0.5));
            }
            mean.push(m);
        }
        assert!(l > 0.);
        let b = ratio(s, I::point(l));
        let corr = I::point(1.).add(ratio(b.times(b), I::point(48.)));
        let mut all = vec![I::default(); k];
        let mut weights = Vec::with_capacity(k);
        for (&m, row) in mean.iter().zip(&self.a) {
            let v = row.iter().zip(&cols).fold(I::default(), |v, (&a, &c)| {
                v.add(a.times(positive_diff(c, a)))
            });
            let max = m.add(ratio(v, I::point(l).scale(12.)));
            // q_j/(2 T_n) after cancellation of T_n in the tilted density.
            let den = I {
                lo: m.lo,
                hi: corr.times(max).hi,
            };
            let w = ratio(I::point(1.), den.scale(12.));
            for (c, &a) in all.iter_mut().zip(row) {
                *c = c.add(a.times(w));
            }
            weights.push(w);
        }
        let mut prefix = vec![I::default(); k];
        let mut p = I::point(1.);
        let mut slope = I::default();
        let mut entrance = I::default();
        for ((&m, &w), row) in mean.iter().zip(&weights).zip(&self.a) {
            p = p.times(m.add(dot(row, &prefix)));
            let mut t = m;
            for ((&a, c), &total) in row.iter().zip(&mut prefix).zip(&all) {
                let own = a.times(w);
                // Subtract the same directed endpoints. These are sums
                // of chosen lower and upper bounds, with the i term absent.
                let others = I {
                    lo: (total.lo - own.lo).next_down().max(0.),
                    hi: (total.hi - own.hi).next_up(),
                };
                t = t.add(a.times(others));
                *c = c.add(own);
            }
            if entrance.hi == 0. {
                entrance = t;
            }
            slope = slope.add(ratio(I::point(1.), t));
        }
        assert!(p.lo.is_normal());
        Pressure {
            p,
            slope: ratio(slope, I::point(k as f64)),
            entrance,
        }
    }
}
