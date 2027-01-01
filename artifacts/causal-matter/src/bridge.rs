//! Random-access conditional allocation for exchangeable binary lanes.
//! Integer sampling throughout. See BRIDGE.md for the law and its limits.

const LIMIT: usize = 65_536;

// Each internal heap index (and 0 for birth) owns a separate counter range.
// A rejected proposal only advances its own counter.
struct Stream {
    key: u64,
    next: u64,
}

fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

fn key(seed: u64, fissure: usize, n: usize) -> u64 {
    mix(mix(mix(seed ^ 0x8ba7cfa3c73c1039) ^ fissure as u64) ^ n as u64)
}

impl Stream {
    fn new(key: u64, node: usize) -> Self {
        debug_assert!(node < LIMIT);
        Self {
            key,
            next: (node as u64) << 48,
        }
    }

    fn word(&mut self) -> u64 {
        // Fail closed on exhaustion rather than entering another node's range.
        assert!((self.next & ((1u64 << 48) - 1)) != (1u64 << 48) - 1);
        let x = self.next;
        self.next += 1;
        mix(self.key ^ x)
    }

    // Multiply-high range reduction with rejection of the unequal residue.
    fn below(&mut self, n: u64) -> u64 {
        loop {
            let product = self.word() as u128 * n as u128;
            let low = product as u64;
            if low >= n || low >= n.wrapping_neg() % n {
                return (product >> 64) as u64;
            }
        }
    }
}

// One adjacent mass ratio, corrected for the proposal tail beyond w.
// Even at LIMIT the products stay below 2^40.
fn coin(k: u64, n: Option<u64>, m: u64, w: u64, right: bool, i: u64) -> (u64, u64) {
    let (mut num, mut den) = if right {
        (k - m + 1 - i, m + i)
    } else {
        (m + 1 - i, k - m + i)
    };
    if let Some(total) = n {
        let l = total / 2;
        let r = total - l;
        if right {
            num *= l - m + 1 - i;
            den *= r - k + m + i;
        } else {
            num *= r - k + m + 1 - i;
            den *= l - m + i;
        }
    }
    if i > w {
        num *= w;
        den *= w - 1;
    }
    (num, den)
}

// Fair Binomial(k) for n=None, otherwise number of the k minority lanes
// in the left floor(n/2) positions of a uniformly shuffled population.
fn sample(rng: &mut Stream, k: usize, n: Option<usize>) -> usize {
    if let Some(total) = n {
        debug_assert!(k <= total / 2);
        if k <= 8 {
            let mut left = 0;
            for i in 0..k {
                if rng.below((total - i) as u64) < (total / 2 - left) as u64 {
                    left += 1;
                }
            }
            return left;
        }
    } else if k <= 64 {
        return (rng.word() & (u64::MAX >> (64 - k))).count_ones() as usize;
    }

    // Rejection about mode m with a uniform core and geometric tails.
    // For outward step i>w, the adjacent probability ratio is <= (w-1)/w.
    let (k, n) = (k as u64, n.map(|total| total as u64));
    let m = k / 2;
    let w = m.isqrt() + 1;
    'proposal: loop {
        let bits = rng.word();
        let right = bits & 1 != 0;
        let max = if right { k - m } else { m };
        let d = if bits & 2 == 0 {
            rng.below(w)
        } else {
            let mut d = w;
            while d <= max && rng.below(w) != 0 {
                d += 1;
            }
            d
        };
        if d > max || (right && d == 0) {
            continue;
        }
        // Evaluate the acceptance product as independent rational coins.
        // Start at the outside to reject far-tail proposals quickly.
        for i in (1..=d).rev() {
            let (num, den) = coin(k, n, m, w, right, i);
            debug_assert!(num <= den);
            if num < den && rng.below(den) >= num {
                continue 'proposal;
            }
        }
        return (if right { m + d } else { m - d }) as usize;
    }
}

/// Sample the number of fast lanes at formation. Empty fissures are allowed.
/// Panics when n exceeds 65,536.
pub fn birth(seed: u64, fissure: usize, n: usize) -> usize {
    assert!(n <= LIMIT);
    if n == 0 {
        return 0;
    }
    sample(&mut Stream::new(key(seed, fissure, n), 0), n, None)
}

/// Resolve one lane given the committed count k. Lane indices start at zero.
/// Panics unless k <= n <= 65,536 and lane < n.
pub fn fast(seed: u64, fissure: usize, n: usize, k: usize, lane: usize) -> bool {
    assert!(k <= n && n <= LIMIT && lane < n);
    let key = key(seed, fissure, n);
    let (mut n, mut k, mut lane, mut node) = (n, k, lane, 1);
    while k > 0 && k < n {
        let left = n / 2;
        let count = split(key, node, n, k);
        if lane < left {
            n = left;
            k = count;
            node *= 2;
        } else {
            n -= left;
            k -= count;
            lane -= left;
            node = 2 * node + 1;
        }
    }
    k > 0
}

fn split(key: u64, node: usize, n: usize, k: usize) -> usize {
    let minority = sample(&mut Stream::new(key, node), k.min(n - k), Some(n));
    if k > n / 2 {
        n / 2 - minority
    } else {
        minority
    }
}

/// Number of fast lanes in [0,end). Exact integer count, no leaf enumeration.
pub fn prefix(seed: u64, fissure: usize, n: usize, k: usize, end: usize) -> usize {
    assert!(k <= n && n <= LIMIT && end <= n);
    let key = key(seed, fissure, n);
    let (mut n, mut k, mut end, mut node, mut total) = (n, k, end, 1, 0);
    while end > 0 && end < n && k > 0 && k < n {
        let count = split(key, node, n, k);
        let left = n / 2;
        if end <= left {
            node *= 2;
            k = count;
            n = left;
        } else {
            total += count;
            end -= left;
            n -= left;
            k -= count;
            node = 2 * node + 1;
        }
    }
    total + end.min(k)
}

/// Bulk reads visit each retained internal witness only once. Exactly
/// the same leaves as arbitrary-order fast(), independent of scheduling.
pub fn reveal(seed: u64, fissure: usize, n: usize, k: usize) -> Vec<bool> {
    assert!(k <= n && n <= LIMIT);
    fn visit(key: u64, node: usize, k: usize, dst: &mut [bool]) {
        let n = dst.len();
        if k == 0 {
            return;
        }
        if k == n {
            dst.fill(true);
            return;
        }
        let count = split(key, node, n, k);
        let (left, right) = dst.split_at_mut(n / 2);
        visit(key, 2 * node, count, left);
        visit(key, 2 * node + 1, k - count, right);
    }
    let mut dst = vec![false; n];
    visit(key(seed, fissure, n), 1, k, &mut dst);
    dst
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mask(seed: u64, n: usize, k: usize) -> u64 {
        (0..n).map(|i| u64::from(fast(seed, 0, n, k, i)) << i).sum()
    }

    fn uniform(hist: &[usize], samples: usize, bins: usize) -> f64 {
        let expected = samples as f64 / bins as f64;
        assert_eq!(hist.iter().filter(|&&count| count > 0).count(), bins);
        hist.iter()
            .filter(|&&v| v > 0)
            .map(|&v| (v as f64 - expected).powi(2) / expected)
            .sum()
    }

    #[test]
    fn small_conditional_and_joint_laws() {
        let count = 65_536;
        let mut fixed = [0; 128];
        let mut joint = [0; 128];
        for seed in 0..count as u64 {
            let subset = mask(seed, 7, 3);
            assert_eq!(subset.count_ones(), 3);
            fixed[subset as usize] += 1;
            joint[mask(seed, 7, birth(seed, 0, 7)) as usize] += 1;
        }
        let conditional = uniform(&fixed, count, 35);
        let iid = uniform(&joint, count, 128);
        eprintln!("n=7 conditional chi2(34)={conditional:.3}, joint chi2(127)={iid:.3}");
        assert!(conditional < 81. && iid < 222.);
    }

    #[test]
    fn hypergeometric_correlations_and_no_cross_fissure_coupling() {
        let (n, k) = (19, 9);
        let count = 65_536;
        let mut hist = [0; 10];
        let mut hits = [0; 4];
        for seed in 0..count as u64 {
            let subset = mask(seed, n, k);
            assert_eq!(subset.count_ones(), k as u32);
            hist[(subset & 511).count_ones() as usize] += 1;
            hits[0] += (subset & 1) as usize;
            hits[1] += usize::from(subset & 3 == 3);
            hits[2] += usize::from(subset & 0x40001 == 0x40001);
            hits[3] += usize::from(subset & 1 == 1 && fast(seed, 1, n, k, 0));
        }
        let p = k as f64 / n as f64;
        let pair = p * (k - 1) as f64 / (n - 1) as f64;
        let probabilities = hits.map(|v| v as f64 / count as f64);
        for (measured, expected) in probabilities.into_iter().zip([p, pair, pair, p * p]) {
            assert!((measured - expected).abs() < 0.011);
        }
        // Left 9 successes from a population of 9 fast and 10 slow slots.
        let choose = |a: usize, b: usize| (0..b).fold(1, |c, i| c * (a - i) / (i + 1));
        let mut tv = 0.;
        for (i, &v) in hist.iter().enumerate() {
            let expected = (choose(9, i) * choose(10, 9 - i)) as f64 / choose(19, 9) as f64;
            tv += 0.5 * (expected - v as f64 / count as f64).abs();
        }
        eprintln!("n=19 k=9 split TV={tv:.6}, marginal/adjacent/distant/other={probabilities:.6?}");
        assert!(tv < 0.012);
    }

    #[test]
    fn birth_matches_binomial_including_rejection_regime() {
        let count = 65_536;
        for n in [8, 65, 257, 65_536] {
            let mut hist = vec![0; n + 1];
            for seed in 0..count as u64 {
                hist[birth(seed, 2, n)] += 1;
            }
            let mut pmf = vec![0.; n + 1];
            pmf[n / 2] = 1.;
            for i in (0..n / 2).rev() {
                pmf[i] = pmf[i + 1] * (i + 1) as f64 / (n - i) as f64;
            }
            for i in n / 2 + 1..=n {
                pmf[i] = pmf[n - i];
            }
            let total: f64 = pmf.iter().sum();
            let mut d: f64 = 0.;
            let mut cdf: f64 = 0.;
            let mut mean = 0.;
            let mut second = 0.;
            for (i, (&v, p)) in hist.iter().zip(pmf).enumerate() {
                let freq = v as f64 / count as f64;
                let z = (2. * i as f64 - n as f64) / (n as f64).sqrt();
                mean += z * freq;
                second += z * z * freq;
                cdf += freq - p / total;
                d = d.max(cdf.abs());
            }
            eprintln!(
                "n={n} birth CDF={d:.6}, standardized mean={mean:.6}, second moment={second:.6}"
            );
            assert!(d < 0.010 && mean.abs() < 0.02 && (second - 1.).abs() < 0.029);
        }
    }

    #[test]
    fn arbitrary_order_and_exact_conservation() {
        for n in 1..=45 {
            for k in 0..=n {
                let seed = (101 * n + k) as u64;
                let original = mask(seed, n, k);
                assert_eq!(original.count_ones(), k as u32);
                for i in (0..n).rev() {
                    let j = i * 47 % n;
                    assert_eq!(fast(seed, 0, n, k, j), original & (1 << j) != 0);
                }
            }
        }
        for (n, k) in [(65_535, 32_774), (65_536, 32_768)] {
            let total = (0..n).filter(|&i| fast(3, 4, n, k, (i * 7) % n)).count();
            assert_eq!(total, k);
        }
        assert_eq!(birth(3, 4, 0), 0);
    }

    #[test]
    fn acceptance_ratios_match_exhaustive_subset_counts() {
        let choose =
            |a: u64, b: u64| (0..b).fold(1u128, |c, i| c * (a - i) as u128 / (i + 1) as u128);
        for k in 9u64..=30 {
            let m = k / 2;
            let w = m.isqrt() + 1;
            for n in std::iter::once(None).chain((2 * k..=60).map(Some)) {
                let mass = |x| match n {
                    Some(total) => choose(total / 2, x) * choose(total - total / 2, k - x),
                    None => choose(k, x),
                };
                for x in 0..=k {
                    if x == m {
                        continue;
                    }
                    let i = x.abs_diff(m);
                    let prev = if x > m { x - 1 } else { x + 1 };
                    let (num, den) = coin(k, n, m, w, x > m, i);
                    let (a, b) = if i > w { (w - 1, w) } else { (1, 1) };
                    assert!(num > 0 && num <= den);
                    assert_eq!(mass(prev) * (num * a) as u128, mass(x) * (den * b) as u128);
                }
            }
        }
    }

    #[test]
    fn replay_vectors() {
        for (seed, f, n, k, signature) in [
            (0, 0, 8, 6, 0x9f9f9f9f9f9f9f9f),
            (42, 1, 19, 9, 0x9e42b3c856790acf),
            (u64::MAX, 5, 97, 43, 0xa5a513f648058390),
            (0xdeadbeef, 2, 65536, 32862, 0x28d6b72efa92ccec),
        ] {
            assert_eq!(birth(seed, f, n), k);
            let actual = (0..64).fold(0u64, |acc, i| {
                acc | (u64::from(fast(seed, f, n, k, (1009 * i + 17) % n)) << i)
            });
            assert_eq!(actual, signature);
        }
    }

    #[test]
    fn bad_addresses_rejected() {
        use std::panic::catch_unwind;
        assert!(catch_unwind(|| birth(0, 0, LIMIT + 1)).is_err());
        for (n, k, i) in [(0, 0, 0), (9, 10, 0), (7, 6, 7), (LIMIT + 1, 0, 0)] {
            assert!(catch_unwind(|| fast(0, 0, n, k, i)).is_err());
        }
    }

    #[test]
    #[ignore = "release timing probe"]
    fn timings() {
        use std::{hint::black_box, time::Instant};
        let draws = 32_768;
        for n in [8, 256, 4096, 65_536] {
            let start = Instant::now();
            for seed in 0..draws {
                black_box(birth(black_box(seed), 0, n));
            }
            let ns_birth = start.elapsed().as_nanos() / draws as u128;
            let start = Instant::now();
            for seed in 0..draws {
                black_box(fast(black_box(seed), 0, n, n / 2, seed as usize % n));
            }
            let ns_lane = start.elapsed().as_nanos() / draws as u128;
            eprintln!("n={n} birth_ns={ns_birth} lane_ns={ns_lane}");
        }
    }
}
