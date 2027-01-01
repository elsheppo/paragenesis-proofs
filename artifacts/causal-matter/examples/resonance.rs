//! Aligned binary phases. Exact expectations of the integer gains and
//! extremal optimizing offsets at price 1/8. See RESONANCE.md.
#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
struct Total {
    count: i128, // equal-probability atoms
    cost: i128,  // eighths of baseline mean minus gain
    min: i128,
    max: i128,
}
#[derive(Clone, Copy, Default)]
struct Best {
    gain: i128,
    lo: i128,
    hi: i128,
}
impl Best {
    fn bid(&mut self, offset: i128, gain: i128) {
        if gain > self.gain {
            *self = Self {
                gain,
                lo: offset,
                hi: offset,
            }
        } else if gain == self.gain {
            self.lo = self.lo.min(offset);
            self.hi = self.hi.max(offset)
        }
    }
}
impl Total {
    fn book(&mut self, b: Best, mass: i128) {
        self.count += mass;
        self.cost += mass * (4 - b.gain);
        self.min += mass * b.lo;
        self.max += mass * b.hi
    }
    fn visit(&mut self, limit: i128, j: i128, v: i128, mut best: Best) {
        best.bid(-j, j - 8 * v);
        if j == limit || 8 * v > limit {
            self.book(best, 1 << (limit - j));
            return;
        }
        self.visit(limit, j + 1, v, best);
        self.visit(limit, j + 1, v + (1 << j), best);
    }
}
fn count(j: i128) -> Total {
    assert!((0..=80).contains(&j));
    let mut t = Total::default();
    for forward in 0i128..8 {
        let mut b = Best::default();
        for d in 1..=3 {
            b.bid(d, (forward >> (3 - d) << (3 - d)) - d)
        }
        t.visit(j, 0, 0, b)
    }
    assert_eq!(t.count, 1 << (j + 3));
    t
}
fn experiment() {
    println!("J\twords\tcost_eighths\targmin_sum\targmax_sum\tlower_num\tupper_num\tdenominator\tphase_zero\tphase_half");
    for j in [8i128, 16, 24, 32, 40, 48, 56, 64] {
        let t = count(j);
        let missed = j * j + 4 * j + 6 + 8 * (j + 2);
        let move_bound = j * j + 4 * j + 6 + 11 * (j + 2) + 24;
        // Denominator 64*2^J. Optimizer sums are over 8*2^J words.
        let lower = t.cost - missed;
        let upper = t.cost;
        let den = t.count * 8;
        if j >= 16 {
            assert!(t.min + move_bound < 0 && t.max - move_bound > t.count / 2);
            // phase 0 exceeds .425, phase .5 is below .401
            assert!(2 * lower * 1000 > 425 * den);
            assert!(8 * (upper - den / 16) * 1000 < 401 * 3 * den);
        }
        let middle = (upper + lower) as f64 / (2. * den as f64);
        println!(
            "{j}\t{}\t{}\t{}\t{}\t{lower}\t{upper}\t{den}\t{:.14}\t{:.14}",
            t.count,
            t.cost,
            t.min,
            t.max,
            2. * middle,
            8. * (middle - 0.0625) / 3.
        );
    }
}
fn main() {
    experiment()
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn slopes_and_gains() {
        experiment();
        let t = count(56);
        assert_eq!(
            (t.cost, t.min, t.max),
            (980550635589705176, -20629652680054472, 296852177779457008)
        );
    }
    #[test]
    fn compare_all_offsets_directly() {
        for j in 1..=13i128 {
            let mut result = Total::default();
            for word in 0..(1i128 << (j + 3)) {
                let mut best = Best::default();
                for k in -j..=3 {
                    let base = word % 8;
                    let cost = (word % (1 << (3 - k))) + k;
                    best.bid(k, base - cost);
                }
                result.book(best, 1);
            }
            assert_eq!(count(j), result)
        }
    }
}
