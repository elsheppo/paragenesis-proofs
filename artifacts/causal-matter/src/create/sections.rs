//! Additional finite tape option. Independence only on unions of at most
//! B queries in the supported geometric class. Charge each whole cut once.
use super::tape::{Plan, Tape};
use super::{Geometry, Spec};
use std::io::{self, Read};

#[derive(Clone, Debug)]
struct Level {
    dims: [usize; 3],
    first: usize,
    entries: usize,
    columns: usize,
    dense: bool,
    small: bool,
    lanes: usize,
}
#[derive(Clone, Debug)]
pub struct Sections {
    pub(super) spec: Spec,
    pub(super) plan: Plan,
    pub(super) key: Option<u64>,
    levels: Vec<Level>,
    axes: usize,
    k: usize,
    words: usize,
    draws: usize,
    cdf_budget: f64,
    used: usize,
}
impl Sections {
    pub fn new(spec: Spec, requests: usize) -> Self {
        let Geometry::Spatial { axes } = spec.geometry else {
            panic!("use a spatial hierarchy")
        };
        assert!((1..=65536).contains(&requests));
        let plan = spec.packed_plan(requests);
        let k = 2 * axes * requests;
        let (mut words, mut draws, mut used) = (3 * plan.birth, spec.draws().0, 3 * plan.birth);
        let mut cdf_budget = 0.0;
        let mut dims = [1usize; 3];
        let mut levels = vec![];
        for depth in 0..spec.levels() {
            let left = spec.levels() - depth;
            let n = 1usize << depth;
            let size = 1usize << left;
            let samples = (size - 1).min(6) * spec.pulses
                + (1..left).map(|i| ((size >> i) - 1).min(30)).sum::<usize>();
            let small = size <= 1 << 18;
            let lanes = if left == 1 && spec.pulses == 1 { 1 } else { 3 };
            let columns = if small {
                let entropy = |h: usize, c: usize| (1usize << h).min((h + 1) * c);
                let log_support = entropy(left, 6) * spec.pulses
                    + (1..left).map(|h| entropy(h, 30)).sum::<usize>();
                (172 + log_support).div_ceil(180)
            } else {
                Plan::packed_columns(samples, 1)
            };
            let projections = (0..axes).map(|j| n / dims[j]).sum::<usize>();
            let entries = n.min(k * projections);
            let hits = n.min(k * (0..axes).map(|j| n / dims[j]).max().unwrap());
            if small {
                cdf_budget += (hits as f64) * (samples as f64) * (size as f64) * 5.0e-19;
            }
            levels.push(Level {
                dims,
                first: words,
                entries,
                columns,
                dense: entries == n,
                small,
                lanes,
            });
            words = words
                .checked_add(
                    lanes
                        .checked_mul(entries)
                        .and_then(|v| v.checked_mul(columns))
                        .unwrap(),
                )
                .unwrap();
            draws = draws
                .checked_add(hits.checked_mul(samples).unwrap())
                .unwrap();
            used = used.checked_add(lanes * hits * columns).unwrap();
            dims[depth % axes] *= 2;
        }
        Self {
            spec,
            plan,
            key: None,
            levels,
            axes,
            k,
            words,
            draws,
            used,
            cdf_budget,
        }
    }
    pub fn bytes(&self) -> usize {
        self.words.checked_mul(8).unwrap()
    }
    pub fn error_budget(&self) -> f64 {
        4.34e-19 * (self.words as f64 + self.used as f64)
            + 2.0e-32 * (self.spec.sites + 1) as f64
            + 4.01e-15 * self.draws as f64
            + self.cdf_budget
    }
    pub fn coded_levels(&self) -> usize {
        self.levels.iter().filter(|s| !s.dense).count()
    }
    pub fn read(&self, input: impl Read) -> io::Result<Tape> {
        Tape::section_read(self.clone(), input)
    }
    pub fn stress(&self, key: u64) -> Tape {
        let mut s = self.clone();
        s.key = Some(key);
        Tape::section_stress(s)
    }
    fn level(&self, heap: u64) -> &Level {
        &self.levels[heap.ilog2() as usize]
    }
    pub(super) fn columns(&self, heap: u64) -> usize {
        self.level(heap).columns
    }
    pub(super) fn small(&self, heap: u64) -> bool {
        self.level(heap).small
    }
    fn position(&self, heap: u64) -> [usize; 3] {
        let d = heap.ilog2() as usize;
        let mut p = [0; 3];
        for i in 0..d {
            let j = i % self.axes;
            p[j] = (p[j] << 1) + ((heap as usize >> (d - i - 1)) & 1);
        }
        p
    }
    /// A vector in the product of the line codes. The variable x is
    /// the position along that line. Each term gets disjoint coefficients.
    fn terms(&self, heap: u64, mut f: impl FnMut(usize, usize, u64)) {
        let row = self.level(heap);
        if row.dense {
            f(heap as usize - (1 << heap.ilog2()), 1, 0);
            return;
        }
        let mut start = 0;
        let p = self.position(heap);
        for j in 0..self.axes {
            let (mut addr, mut len) = (0, 1);
            for (i, &q) in p.iter().enumerate() {
                if i != j {
                    addr = addr * row.dims[i] + q;
                    len *= row.dims[i];
                }
            }
            f(start + addr * self.k, self.k, p[j] as u64);
            start += len * self.k;
        }
        debug_assert_eq!(start, row.entries);
    }
    pub(super) fn values(&self, heap: u64, column: usize, tape: &Tape) -> [u64; 3] {
        let row = self.level(heap);
        let first = row.first + row.lanes * column * row.entries;
        let mut v = [0; 3];
        self.terms(heap, |i, n, x| {
            for (j, sum) in v.iter_mut().rev().take(row.lanes).enumerate() {
                *sum += tape.eval(self.key, first + j * row.entries + i, n, x);
            }
        });
        v.map(|x| x % super::tape::PRIME)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::create::tape::Coins;
    use std::collections::{HashMap, HashSet};
    #[test]
    fn intersecting_planes_have_a_peelable_set_of_addresses() {
        for (axes, l) in [(2, 14), (3, 19)] {
            let spec = Spec {
                sites: 1 << l,
                pulses: 1,
                geometry: Geometry::Spatial { axes },
                after: 3,
            };
            let s = Sections::new(spec, 2);
            let d = l - 1;
            let row = &s.levels[d];
            assert!(!row.dense);
            let mut support = vec![];
            let mut seen = HashSet::new();
            let mut keys = HashMap::new();
            for heap in (1 << d)..(2 << d) {
                let p = s.position(heap);
                assert!(seen.insert(p));
                let [x, y, z] = p.map(|a| a as i64);
                if (3 * x - 2 * y + z - 13).abs() > 3 && (x + 2 * y - 2 * z - 17).abs() > 2 {
                    continue;
                }
                let mut lines = vec![];
                s.terms(heap, |i, n, v| {
                    let axis = lines.len();
                    let mut identity = p;
                    identity[axis] = 0;
                    assert_eq!(v, p[axis] as u64);
                    assert_eq!(n, s.k);
                    assert!(i + n <= row.entries && i % n == 0);
                    let key = (axis, identity);
                    if let Some(old) = keys.insert(i, key) {
                        assert_eq!(old, key);
                    }
                    lines.push(i);
                });
                assert_eq!(lines.len(), axes);
                support.push(lines);
            }
            assert!(support.len() > s.k);
            // Peeling witnesses a Vandermonde block with full column
            // rank at every stage of backward elimination.
            while !support.is_empty() {
                let mut counts = HashMap::new();
                for ids in &support {
                    for j in ids {
                        *counts.entry(*j).or_insert(0usize) += 1;
                    }
                }
                let len = support.len();
                support.retain(|ids| ids.iter().all(|j| counts[j] > s.k));
                assert!(support.len() < len);
            }
        }
    }
    #[test]
    fn independent_integer_weight_check() {
        use crate::create::counts::urn;
        let spec = Spec {
            sites: 1 << 18,
            pulses: 3,
            geometry: Geometry::Spatial { axes: 3 },
            after: 0,
        };
        let p = Sections::new(spec, 2);
        // One run per seed. Every draw uses the residual left by the
        // previous one. Include a sparse distribution and the widest urn.
        let mut means = [0f64; 4];
        let mut corr = 0.;
        for seed in 0..16384 {
            let tape = p.stress(8891 + seed);
            let mut r = tape.at(1, 0);
            assert!(r.small());
            let mut z = [0.; 4];
            for (i, (n, y, s)) in [
                (8, 3, 3),
                (128, 57, 50),
                (1 << 18, 1 << 17, 1 << 17),
                (1 << 18, 3, 1 << 16),
            ]
            .into_iter()
            .enumerate()
            {
                let x = urn(&mut r, n, y, s);
                let p = y as f64 / n as f64;
                let v = p * (1. - p) * s as f64 * (n - s) as f64 / (n - 1) as f64;
                z[i] = (x as f64 - p * s as f64) / v.sqrt();
                means[i] += z[i];
            }
            corr += z[0] * z[1];
            assert!(!r.exhausted);
        }
        assert!(means.iter().all(|x| x.abs() < 5. * 128.));
        assert!(corr.abs() < 5. * 128.);
    }
}
