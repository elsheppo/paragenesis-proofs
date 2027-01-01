//! Finite allocation check for the one-sided cost in RISK.md.
//! This samples the limiting independent-digit experiment. It does not
//! estimate tiny event probabilities by waiting for a threshold crossing.
const RATIO: f64 = 0.4161059386075;
fn stream(s: &mut u64) -> u64 {
    *s = s.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *s;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}
struct Variable {
    t: f64,
    f: f64,
    back: u64,
    limit: i32,
}
impl Variable {
    fn new(seed: &mut u64, u: f64) -> Self {
        let d = u.ceil();
        Self {
            t: (u - d).exp2(),
            f: (stream(seed) >> 11) as f64 / ((1u64 << 53) as f64),
            back: stream(seed),
            limit: -(d as i32).min(48),
        }
    }
    fn value(&self, k: i32) -> f64 {
        self.t
            * if k < 0 {
                self.f + (self.back % (1 << (-k))) as f64
            } else {
                let scale = (1u64 << k) as f64;
                (self.f * scale).fract() / scale
            }
    }
    fn choose(&self, price: f64) -> (i32, f64) {
        let (mut best, mut cost) = (0, self.value(0));
        for k in self.limit..=10 {
            let v = self.value(k) + price * k as f64;
            if v < cost {
                best = k;
                cost = v
            }
        }
        (best, cost)
    }
}
// Direct resource DP independent of the dual. Only used on small samples.
fn direct(v: &[Variable]) -> f64 {
    let span = 48 * v.len();
    let mut row = vec![f64::INFINITY; 2 * span + 1];
    row[span] = 0.;
    for x in v {
        let mut r = vec![f64::INFINITY; row.len()];
        for (i, &a) in row.iter().enumerate().filter(|(_, a)| a.is_finite()) {
            for j in x.limit..=10 {
                let index = i.checked_add_signed(j as isize).unwrap();
                r[index] = r[index].min(a + x.value(j))
            }
        }
        row = r;
    }
    row[..=span].iter().copied().fold(f64::INFINITY, f64::min)
}
fn sample(seed: &mut u64, shell: bool, n: usize, check: bool) -> [f64; 3] {
    let a = if shell {
        20f64.log2()
    } else {
        (1. + std::f64::consts::PI.powi(2)).log2()
    };
    let mut v = vec![];
    for j in 0..n {
        let num = if shell { (j + 1).pow(3) - j.pow(3) } else { 1 };
        for _ in 0..num {
            v.push(Variable::new(seed, (n - j) as f64 * a))
        }
    }
    // Merge decreasing marginal savings on each lower convex hull.
    // Replacing the one fractional block by the actual integer cost gives
    // a feasible assignment. Re-evaluate the dual at its crossing price.
    let mut order = vec![];
    let mut chosen = vec![];
    let mut budget = 0;
    let mut base = 0.;
    let mut hull: Vec<i32> = Vec::new();
    for (i, x) in v.iter().enumerate() {
        base += x.value(0);
        chosen.push(x.limit);
        budget -= x.limit;
        let slope = |a, b| (x.value(a) - x.value(b)) / f64::from(b - a);
        hull.clear();
        for d in x.limit..=10 {
            while hull.len() >= 2 {
                let a = hull[hull.len() - 2];
                let b = hull[hull.len() - 1];
                if slope(a, b) > slope(b, d) {
                    break;
                }
                hull.pop();
            }
            hull.push(d)
        }
        for pair in hull.windows(2) {
            order.push((slope(pair[0], pair[1]), i, pair[0], pair[1]));
        }
    }
    order.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    let mut price = 0.;
    for (gain, i, a, b) in order {
        assert_eq!(chosen[i], a);
        price = gain;
        let charged = budget.min(b - a);
        chosen[i] += charged;
        budget -= charged;
        if budget == 0 {
            break;
        }
    }
    assert_eq!(chosen.iter().sum::<i32>(), 0);
    let feasible: f64 = v.iter().zip(&chosen).map(|(x, k)| x.value(*k)).sum();
    let dual: f64 = v.iter().map(|x| x.choose(price).1).sum();
    assert!(dual <= feasible + 1e-8);
    if check {
        let x = direct(&v);
        assert!(dual <= x + 1e-8 && x <= feasible + 1e-8);
    }
    [base, dual, feasible]
}
fn experiment() {
    let mut seed = 0x2c6410699cf247ab;
    println!("law\tlevels\tactive\ttrials\tdual_over_base\tfeasible_over_base\tratio_limit");
    for (name, shell, levels) in [
        ("time", false, [8, 32, 128, 512, 2048, 8192, 32768]),
        ("shell", true, [2, 4, 8, 12, 16, 24, 32]),
    ] {
        for n in levels {
            let m = if shell { n * n * n } else { n };
            let trials = (262144 / m).clamp(32, 1024);
            let mut sum = [0.; 3];
            for j in 0..trials {
                let a = sample(&mut seed, shell, n, j < 8 && m <= 64);
                for k in 0..3 {
                    sum[k] += a[k]
                }
            }
            let [base, lo, hi] = sum;
            let l = lo / base;
            let h = hi / base;
            println!("{name}\t{n}\t{m}\t{trials}\t{l:.8}\t{h:.8}\t{RATIO:.12}");
            if m == 32768 {
                assert!((l - RATIO).abs() < 0.006 && (h - RATIO).abs() < 0.006)
            }
        }
    }
}
fn main() {
    experiment()
}
#[cfg(test)]
mod tests {
    #[test]
    fn empirical_and_direct() {
        super::experiment()
    }
}
