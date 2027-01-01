//! The missing coordinate-plane statistics, conditional on the coarse sums.
//! Exactly n - 8 numbers per direction and per scalar table.
#[cfg(test)]
use super::coord;
use super::{idx, Answer, Table, Tape, B};
use crate::mineral::{Model, Pulse};

pub(super) fn width(n: usize) -> usize {
    3 * (n - B)
}

impl Table {
    pub(super) fn sliced(n: usize) -> Self {
        let mut t = Self::zero();
        t.1 = vec![0.; width(n)];
        t
    }
    pub(super) fn add_layer(&mut self, n: usize, c: [usize; 3], v: f64) {
        for (axis, x) in c.into_iter().enumerate() {
            let b = x * B / n;
            // The last layer is recovered from the entire band.
            if x + 1 < ((b + 1) * n).div_ceil(B) {
                self.1[axis * (n - B) + x - b] += v;
            }
        }
    }
    pub(super) fn prefixes(&mut self) {
        let n = B + self.1.len() / 3;
        for axis in 0..3 {
            for b in 0..B {
                let a = (b * n).div_ceil(B);
                let end = ((b + 1) * n).div_ceil(B);
                for x in a + 1..end - 1 {
                    let i = axis * (n - B) + x - b;
                    self.1[i] += self.1[i - 1];
                }
            }
        }
    }
    fn through(&self, n: usize, axis: usize, end: usize) -> f64 {
        if end == 0 {
            return 0.;
        }
        let x = end - 1;
        let b = x * B / n;
        let (bands, remainder) = if end == ((b + 1) * n).div_ceil(B) {
            (b + 1, 0.)
        } else {
            (b, self.1[axis * (n - B) + x - b])
        };
        if bands == 0 {
            return remainder;
        }
        let mut corner = [B - 1; 3];
        corner[axis] = bands - 1;
        self.0[idx(corner)] + remainder
    }
    pub(super) fn slab(&self, n: usize, axis: usize, lo: usize, hi: usize) -> f64 {
        self.through(n, axis, hi) - self.through(n, axis, lo)
    }
}
impl Tape {
    pub(super) fn enable(&mut self) {
        assert!(self.windows.is_empty() && self.inverse.1.is_empty());
        self.first = Table::sliced(self.n);
        self.inverse = Table::sliced(self.n);
        // Keep the original zeroing and include replacement arrays.
        self.extra += 2 * (super::L + width(self.n));
    }
    pub(super) fn slab(
        &self,
        p: usize,
        t: usize,
        axis: usize,
        a: usize,
        b: usize,
    ) -> Option<Answer> {
        if axis >= 3 || b <= a || b > self.n || self.inverse.1.is_empty() {
            return None;
        }
        let i = self.locate(p, t)?;
        let w = &self.windows[i];
        let first = if i == 0 {
            &self.first
        } else {
            &self.windows[i - 1].last
        };
        let get = |x: &Table| x.slab(self.n, axis, a, b);
        let u = (t - w.start) as f64 / (w.end - w.start) as f64;
        let c = ((b - a) * self.n * self.n) as f64;
        let value = ((1. - u) * get(first) + u * get(&w.last) + u * (1. - u) * get(&w.bend)) / c;
        let gain = w.radius * ((u - 1.) * w.gain).exp();
        let error = 4. * gain * (self.n.pow(3) as f64 * get(&self.inverse)).sqrt() / c;
        Some(Answer { value, error })
    }
    pub(super) fn layers_report(&self) -> (usize, f64, usize) {
        let n = self.n;
        if self.windows.is_empty() || self.inverse.1.is_empty() {
            return (0, 0., 0);
        }
        let mut factor = 0_f64;
        for axis in 0..3 {
            for x in 0..n {
                let inv = self.inverse.slab(n, axis, x, x + 1);
                assert!(inv > 0.);
                factor = factor.max(4. * (inv / n as f64).sqrt());
            }
        }
        let mut all = 0;
        let mut worst = 0_f64;
        for w in &self.windows {
            let bound = factor * w.radius;
            worst = worst.max(bound);
            if bound < 0.01 {
                all += w.end - w.start
            }
        }
        (all, worst, 3 * n * 16 + 256 * (1 + self.windows.len()))
    }
    pub(super) fn total_price(&self) -> usize {
        self.extra
            + 10 * super::L
            + 256 * (1 + self.windows.len())
            + if self.windows.is_empty() || self.inverse.1.is_empty() {
                0
            } else {
                3 * self.n * 16 + 256 * (1 + self.windows.len())
            }
    }
}

pub(super) fn audit(tape: &Tape, case: usize, seed: u64, ps: &[Pulse], full: usize, base: usize) {
    let n = tape.n;
    let model = Model::new(n, seed);
    let mut grid = model.initial();
    let mut levels = 0;
    let mut checks = 0;
    let mut peak = 0_f64;
    let mut eligible = 0;
    let mut central = 0;
    let mut within = 0;
    for (p, program) in ps.iter().enumerate() {
        model.reference(&mut grid, program, |t, cells| {
            if tape.locate(p, t).is_none() {
                return;
            }
            let mut layer = vec![0.; 3 * n];
            for z in 0..n {
                for y in 0..n {
                    for x in 0..n {
                        let v = 4. * cells[x + n * (y + n * z)].m;
                        layer[x] += v;
                        layer[n + y] += v;
                        layer[n * 2 + z] += v;
                    }
                }
            }
            levels += 1;
            let mut worst = 0_f64;
            for axis in 0..3 {
                for x in 0..n {
                    let q = tape.slab(p, t, axis, x, x + 1).unwrap();
                    let err = (q.value - layer[axis * n + x] / (n * n) as f64).abs();
                    assert!(err <= q.error + 1e-10);
                    peak = peak.max(err);
                    worst = worst.max(q.error);
                    within += usize::from(q.error < 0.01);
                    if axis == 0 && x == n / 2 - 1 {
                        central += usize::from(q.error < 0.01)
                    }
                    checks += 1;
                }
            }
            eligible += usize::from(worst < 0.01);
        });
    }
    let (whole, bound, _) = tape.layers_report();
    assert_eq!(levels, tape.report().0);
    assert!(whole <= eligible && eligible <= levels);
    println!("{n}\t{case}\t{full}\t{base}\t{}\t{}\t{}\t{levels}\t{central}\t{whole}\t{eligible}\t{checks}\t{within}\t{bound:.10e}\t{peak:.10e}",
           tape.total_price(),tape.bytes(),width(n));
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_linear_storage() {
        for n in [8usize, 9, 16, 18, 31, 32, 34, 64] {
            let mut tbl = Table::sliced(n);
            let mut refsum = vec![vec![0.; n]; 3];
            for i in 0..n.pow(3) {
                let x = ((i * 101 + 3) % 257) as f64;
                let xyz = coord(i, n);
                tbl.0[super::super::tile(i, n)] += x;
                tbl.add_layer(n, xyz, x);
                for a in 0..3 {
                    refsum[a][xyz[a]] += x
                }
            }
            tbl.prefix();
            assert_eq!(tbl.1.len(), 3 * (n - B));
            for (a, s) in refsum.iter().enumerate() {
                for l in 0..n {
                    for h in l + 1..=n {
                        assert_eq!(tbl.slab(n, a, l, h), s[l..h].iter().sum::<f64>());
                    }
                }
            }
        }
    }
    #[test]
    fn one_less_scalar() {
        // Unit-sphere extremizers for n=16. The two fields have identical
        // tile means and layer residuals equal up to the omitted direction.
        let n = 16;
        let mut t = Table::sliced(n);
        for i in 0..n.pow(3) {
            let p = coord(i, n);
            let [a, b, c] = p.map(|x| if x % 2 == 0 { 1. } else { -1. });
            let v = 0.5 + (a + b + c - a * b * c) / 4.;
            assert!(v == 0. || v == 1.);
            t.0[super::super::tile(i, n)] += v;
            t.add_layer(n, p, v);
        }
        assert!(t.0.iter().all(|&x| x == 4.));
        t.prefix();
        for a in 0..3 {
            for x in 0..n {
                let v = t.slab(n, a, x, x + 1) / (n * n) as f64;
                assert_eq!(v, if x % 2 == 0 { 0.75 } else { 0.25 });
            }
        }
    }
}
