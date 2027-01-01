//! Exact areas of still-ambiguous inputs for two independent uniform controls.
//! Cell counts use a monotone integer crossing table and no sampled areas.
use causal_matter::network::exchange::residence::codec::receiver::{
    encode_complete, forecast, Seal,
};
use std::collections::HashMap;
fn late(x: u32, y: u32, n: u32) -> bool {
    let a = [x, y].map(|i| i as f64 / n as f64);
    forecast(encode_complete(&a)).unwrap().clock == Seal::Five
}
fn frontier(bits: u32) -> Vec<u32> {
    let n = 1 << bits;
    let mut x = n;
    (0..=n)
        .map(|y| {
            while !late(x, y, n) {
                x -= 1
            }
            assert!(x > 0 && x < n && !late(x + 1, y, n));
            x
        })
        .collect()
}

#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
struct Cell {
    x: u32,
    y: u32,
    w: u32,
    h: u32,
}
struct Risk {
    n: u32,
    f: Vec<u32>,
    memo: HashMap<Cell, u64>,
}
impl Risk {
    fn new(f: &[u32], q: u32) -> Self {
        let n = 1 << q;
        let step = (f.len() - 1) / (n as usize);
        let f = f.iter().step_by(step).map(|&x| x / (step as u32)).collect();
        Self {
            n,
            f,
            memo: HashMap::new(),
        }
    }
    // For each x1 row use all q+1 possible pairs of depths.
    fn fixed_and_hindsight(&self) -> (Vec<u64>, u64) {
        let mut areas = vec![0; self.n.ilog2() as usize + 1];
        let mut offline = 0;
        for y in 0..self.n {
            let (mut left, mut right) = (0, self.n);
            for (d, area) in areas.iter_mut().enumerate() {
                let width = 1 << d;
                let height = self.n >> d;
                let base = y / height * height;
                let a = self.f[(base + height) as usize] / width * width;
                let b = (self.f[base as usize] / width + 1) * width;
                *area += u64::from(b - a);
                left = left.max(a);
                right = right.min(b);
            }
            assert!(left < right);
            offline += u64::from(right - left);
        }
        (areas, offline)
    }
    fn ambiguous(&self, c: Cell) -> bool {
        c.x <= self.f[c.y as usize] && c.x + c.w > self.f[(c.y + c.h) as usize]
    }
    // A sound strategy can stop on a constant rectangle. On a mixed
    // rectangle any deterministic first request buys one of two digits.
    fn best(&mut self, c: Cell) -> u64 {
        if !self.ambiguous(c) {
            return 0;
        }
        if u64::from(c.w) * u64::from(c.h) == u64::from(self.n) {
            return self.n.into();
        }
        if let Some(&v) = self.memo.get(&c) {
            return v;
        }
        let cw = Cell { w: c.w / 2, ..c };
        let ch = Cell { h: c.h / 2, ..c };
        let hor = self.best(cw)
            + self.best(Cell {
                x: c.x + cw.w,
                ..cw
            });
        let ver = self.best(ch)
            + self.best(Cell {
                y: c.y + ch.h,
                ..ch
            });
        let v = hor.min(ver);
        self.memo.insert(c, v);
        v
    }
}
fn experiment() {
    let max = 18;
    let f = frontier(max);
    let r = (1. + std::f64::consts::PI.powi(2)).recip();
    let (mut u, mut v, mut depth) = (1., r, 0);
    println!("q\tdenominator\thindsight\tadaptive\tfixed_best\tgreedy\tgreedy_d1\tmin_width\thindsight_over_width\tgreedy_over_width\tstates");
    for q in 0..=max {
        let mut a = Risk::new(&f, q);
        let (fixed, clair) = a.fixed_and_hindsight();
        let n = a.n;
        let online = a.best(Cell {
            x: 0,
            y: 0,
            w: n,
            h: n,
        });
        let best = *fixed.iter().min().unwrap();
        let greedy = fixed[depth];
        let whole = u64::from(n).pow(2);
        let width = u + v;
        let ratio = |area: u64| area as f64 / whole as f64 / width;
        assert!(
            0 < clair && clair <= online && online <= best && best <= greedy && greedy <= whole
        );
        assert!(ratio(greedy) < 2. * 0.54 / 0.29);
        assert_eq!(online % u64::from(n), 0);
        println!("{q}\t{whole}\t{clair}\t{online}\t{best}\t{greedy}\t{depth}\t{width:.9e}\t{:.8}\t{:.8}\t{}",ratio(clair),ratio(greedy),a.memo.len());
        if u >= v {
            u /= 2.
        } else {
            v /= 2.;
            depth += 1
        }
    }
}
fn main() {
    experiment()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exact_area() {
        experiment()
    }
    #[test]
    fn pixel_and_interval_counts_agree() {
        let f = frontier(8);
        for q in 0..=8 {
            let a = Risk::new(&f, q);
            let n = a.n;
            let (m, k) = a.fixed_and_hindsight();
            let mut hits = vec![0; m.len()];
            let mut intersection = 0;
            for x in 0..n {
                for y in 0..n {
                    let mut all = true;
                    for (d, b) in hits.iter_mut().enumerate() {
                        let w = 1 << d;
                        let h = n >> d;
                        let rect = Cell {
                            x: x / w * w,
                            y: y / h * h,
                            w,
                            h,
                        };
                        let uncertain = a.ambiguous(rect);
                        all &= uncertain;
                        *b += u64::from(uncertain)
                    }
                    intersection += u64::from(all)
                }
            }
            assert_eq!((hits, intersection), (m, k));
        }
    }
}
