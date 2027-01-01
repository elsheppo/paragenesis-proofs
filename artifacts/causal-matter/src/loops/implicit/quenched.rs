//! One random mobility per open face at birth. No new coin when rounding.
//! See QUENCHED.md for the slicing proof and finite precision budget.
use super::{BoxSolve, Input, Law, Q};

const UNIT: i128 = 1 << 96;
const MASK: i128 = (1 << 48) - 1;

/// Q is the original 48-bit stream width. Two words supply 95 independent
/// fractional bits on [1/2,1). Reuse the same conductance every epoch.
fn mobility(input: &Input, k: usize) -> i128 {
    let hi = input.noise[0][k] | (Q >> 1);
    (i128::from(hi) << 48) | i128::from(input.noise[1][k])
}

// floor(x*c/2^96). Arithmetic right shifts also work for negative x.
// The largest intermediate is below 2^108 over the documented range.
#[inline(always)]
fn weighted(x: i128, c: i128) -> i128 {
    let (a, b) = (x >> 48, x & MASK);
    let (p, q) = (c >> 48, c & MASK);
    a * p + ((a * q + b * p + ((b * q) >> 48)) >> 48)
}

pub(super) fn solve(s: &BoxSolve) -> Vec<[i64; 3]> {
    let law = s.s;
    let z = i128::from(law.z);
    let d = 2 * law.dim;
    let n = s.pores.len();
    let mut u = vec![0i128; n];
    let mut next = vec![0i128; n];
    let mut bonds = vec![[0i128; 6]; n];
    for i in 0..n {
        for k in 0..law.dim {
            let j = s.edges[i][2 * k] as usize;
            if j != i {
                let c = mobility(&s.data[i], k);
                bonds[i][2 * k] = c;
                bonds[j][2 * k + 1] = c;
            }
        }
    }
    for _ in 0..law.depth {
        for i in 0..n {
            let mut v = i128::from(s.pores[i].dissolved) * z * UNIT + (d as i128) * u[i];
            for (k, &j) in s.edges[i][..d].iter().enumerate() {
                v += weighted(u[j as usize] - u[i], bonds[i][k]);
            }
            debug_assert!(v >= 0);
            next[i] = v / (z + d as i128);
        }
        std::mem::swap(&mut u, &mut next);
    }
    let mut out = vec![[0; 3]; n];
    for (i, row) in out.iter_mut().enumerate() {
        for (k, f) in row[..law.dim].iter_mut().enumerate() {
            let j = s.edges[i][2 * k] as usize;
            let v = weighted(u[i] - u[j], bonds[i][2 * k]);
            *f = (v + z * (UNIT / 2)).div_euclid(z * UNIT) as i64;
        }
    }
    out
}

#[derive(Debug)]
pub struct Risk {
    pub margin: f64,
    pub edges: f64,
    pub films: f64,
    pub seed: f64,
    pub tv: f64,
}
impl Law {
    /// Evaluates the sufficient bound in QUENCHED.md (floating diagnostic).
    pub fn quenched_bound(self) -> Risk {
        self.validate();
        assert!(self.epochs >= 2);
        let old = self.bound();
        let dim = self.dim as f64;
        let degree = 2.0 * dim;
        let z = self.z as f64;
        let m = 96.; // Strict per-pulse balance bound, independent of horizon.
        let q = degree / (degree + z);
        let lipschitz = (m / z) * (1. + 2. * degree / z);
        let lambda = 4. * (1. + 2. / z);
        let margin = (m * q.powi(self.depth as i32) + 2. / (UNIT as f64 * (1. - q))) / z
            + lipschitz / UNIT as f64;
        let geometric = (0..self.epochs).fold(0.0, |a, _| 1. + (1. + lambda * lipschitz) * a);
        let edges =
            6. * lambda * margin * dim * self.volume() as f64 * (1. + m / (2. * z)) * geometric;
        let tv = (edges + old.films + old.seed).min(1.);
        Risk {
            margin,
            edges,
            films: old.films,
            seed: old.seed,
            tv,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::create::tape::TestCoins;

    #[test]
    fn later_rounds_have_no_new_mobility_or_rounding_coins() {
        use crate::loops::implicit::Field;
        let law = Law {
            dim: 3,
            n: 5,
            epochs: 8,
            z: 1,
            depth: 8,
            reads: 4,
        };
        let field = Field::stress(law, 321902);
        let mut a = BoxSolve::new(&field, law.port());
        let mut b = BoxSolve::new(&field, law.port());
        for row in &mut b.data {
            for v in row.noise[2..].iter_mut().flatten() {
                *v = Q - 1 - *v;
            }
        }
        for t in 1..=8 {
            a.step(t, 14, true);
            b.step(t, 14, true);
            assert_eq!(a.pores, b.pores);
            assert_eq!(a.edges, b.edges);
        }
    }

    // Independent bit-serial evaluation. The arithmetic shift implements
    // floor division at each step. Boundaries include exact signed ties.
    #[test]
    fn signed_high_product() {
        let mut r = TestCoins(7281);
        for i in 0..20000 {
            let c = match i % 7 {
                0 => 0,
                1 => UNIT / 2,
                2 => UNIT - 1,
                _ => (i128::from(r.word()) << 32) + i128::from(r.word() >> 32),
            };
            let x = match i % 13 {
                0 => -352 * UNIT + 1,
                1 => 352 * UNIT,
                2 => -1,
                3 => -UNIT,
                _ => (i128::from(r.word() as i64) << 41) + i128::from(r.word() >> 23),
            };
            let expected = (0..96).fold(0i128, |v, k| (v + ((c >> k) & 1) * x).div_euclid(2));
            assert_eq!(weighted(x, c), expected);
        }
    }
}
