//! Calibrate a bounded-degree multilinear map on the lower Hamming ball.
//! One common table. The online query sees only its 12-bit word and requested patch.
use super::{Reading, PATCHES};
const BITS: u32 = 12;
fn subsets(mut s: usize) -> impl Iterator<Item = usize> {
    let mask = s;
    std::iter::from_fn(move || {
        if s == usize::MAX {
            return None;
        }
        let r = s;
        s = if s == 0 { usize::MAX } else { (s - 1) & mask };
        Some(r)
    })
}
pub(super) struct Table {
    degree: u32,
    weights: Vec<[f64; PATCHES]>,
}
impl Table {
    pub(super) fn fit(degree: u32, train: impl Iterator<Item = (usize, [f64; PATCHES])>) -> Self {
        let mut weights = Vec::new();
        for (i, values) in train {
            assert!(i.count_ones() <= degree);
            assert_eq!(weights.len(), rank(i, degree));
            let mut row = values;
            for s in subsets(i).skip(1) {
                let part: &[f64; PATCHES] = &weights[rank(s, degree)];
                for (r, v) in row.iter_mut().zip(part) {
                    *r -= v;
                }
            }
            weights.push(row);
        }
        assert_eq!(weights.len(), combos(BITS, degree));
        Self { degree, weights }
    }
    pub(super) fn predict(&self, key: usize, patch: usize) -> (f64, usize) {
        assert!(key < 1 << BITS && patch < PATCHES);
        let mut total = 0.;
        let mut used = 0;
        for s in support(key, self.degree) {
            total += self.weights[rank(s, self.degree)][patch];
            used += 1;
        }
        (total, used)
    }
}
fn combos(n: u32, d: u32) -> usize {
    let (mut total, mut choose) = (1, 1);
    for k in 1..=d.min(n) {
        choose = choose * (n + 1 - k) as usize / k as usize;
        total += choose;
    }
    total
}
fn rank(mut i: usize, mut d: u32) -> usize {
    let mut result = 0;
    while i > 0 {
        let b = i.ilog2();
        result += combos(b, d);
        i -= 1 << b;
        d -= 1;
    }
    result
}
pub(super) fn measure(n: usize, rows: &[Reading]) {
    assert_eq!(rows.len(), 4096);
    for degree in 0..=5 {
        let train = rows
            .iter()
            .filter(|r| r.id.count_ones() <= degree)
            .map(|r| (r.id, r.f));
        let t = Table::fit(degree, train);
        let mut worst = 0_f64;
        let mut failed = 0;
        let mut effort = 0;
        for r in rows {
            let mut max = 0_f64;
            for p in 0..PATCHES {
                let (q, k) = t.predict(r.id, p);
                assert!(q.is_finite());
                max = max.max((q - r.f[p]).abs());
                effort = effort.max(k);
            }
            if r.id.count_ones() <= degree {
                assert!(max < 1e-12);
            } else {
                worst = worst.max(max);
                failed += usize::from(max > 0.01);
            }
        }
        let train = t.weights.len();
        println!(
            "{n}\t{degree}\t{train}\t{}\t{}\t{effort}\t{failed}\t{worst:.9}",
            4096 - train,
            train * PATCHES * 8
        );
    }
}
#[test]
fn rank_is_dense() {
    for d in 0..=BITS {
        for (i, m) in (0usize..4096).filter(|s| s.count_ones() <= d).enumerate() {
            assert_eq!(rank(m, d), i);
        }
    }
}

// Visit only terms with at most d set bits; no loop over the full Boolean cube.
fn support(key: usize, d: u32) -> impl Iterator<Item = usize> {
    let mut stack = vec![(key, 0, d)];
    std::iter::from_fn(move || {
        let (mut available, mask, left) = stack.pop()?;
        if left > 0 {
            while available != 0 {
                let bit = available & available.wrapping_neg();
                available ^= bit;
                stack.push((available, mask | bit, left - 1));
            }
        }
        Some(mask)
    })
}
