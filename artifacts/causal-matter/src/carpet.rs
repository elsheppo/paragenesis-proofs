//! Addressable surface kinetics with conserved area and first moment.
//! See CARPET.md for the response enclosure and finite-precision limits.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Carpet {
    key: u64,
    levels: u32,
    // First prescribed heap ID and the replacement split word.
    prescribed: Option<(u64, u64)>,
}

#[derive(Clone, Copy, Debug)]
struct Node {
    id: u64,
    k: f64,
    r: f64,
}

const ROOT: Node = Node {
    id: 1,
    k: 1.,
    r: 0.90,
};

// S[m] = sum_{i=0}^{m-1} (0.35)^2i for m unseen splits.
const S: [f64; 33] = {
    let mut s = [0.; 33];
    let mut i = 1;
    while i <= 32 {
        s[i] = 1. + 0.1225 * s[i - 1];
        i += 1;
    }
    s
};
const A: f64 = 0.28125 * 0.71875 * 0.453125 * 0.453125;
const B: f64 = 0.25 * 0.890625 * 0.890625;

fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

fn response(k: f64) -> f64 {
    k / (1. + k)
}

impl Node {
    fn split(self, bits: u64) -> (f64, Self, Self) {
        // Disjoint 24-bit fields and one sign bit. The weight, complement,
        // and signed contrast factor are all dyadic.
        let w = 0.28125 + 0.4375 * (bits & 0xff_ffff) as f64 / (1u64 << 24) as f64;
        let contrast = 0.453125 + 0.4375 * ((bits >> 24) & 0xff_ffff) as f64 / (1u64 << 24) as f64;
        let delta = if bits >> 63 == 0 { contrast } else { -contrast } * self.r;
        let r = self.r * 0.35;
        let left = Self {
            id: self.id * 2,
            k: self.k + (1. - w) * delta,
            r,
        };
        let right = Self {
            id: self.id * 2 + 1,
            k: self.k - w * delta,
            r,
        };
        (w, left, right)
    }
    fn all(self, word: impl Fn(u64) -> u64 + Copy, depth: u32) -> f64 {
        if depth == 0 {
            return response(self.k);
        }
        let (w, l, r) = self.split(word(self.id));
        w * l.all(word, depth - 1) + (1. - w) * r.all(word, depth - 1)
    }
    fn enclose(
        self,
        word: impl Fn(u64) -> u64 + Copy,
        depth: u32,
        frontier: impl Fn(Self) -> (f64, f64) + Copy,
    ) -> (f64, f64) {
        if depth == 0 {
            return frontier(self);
        }
        let (w, l, r) = self.split(word(self.id));
        let (a, b) = l.enclose(word, depth - 1, frontier);
        let (c, d) = r.enclose(word, depth - 1, frontier);
        (w * a + (1. - w) * c, w * b + (1. - w) * d)
    }
}

impl Carpet {
    pub fn new(seed: u64, site: usize, levels: u32) -> Self {
        assert!(levels <= 32);
        Self {
            key: mix(mix(seed ^ 0xc4a79f7d341b84d1) ^ site as u64),
            levels,
            prescribed: None,
        }
    }

    /// Preserve the first depth split levels, then prescribe an admissible
    /// split at every remaining address. False and true select lower and
    /// higher response witnesses respectively. These are alternative input
    /// streams, not a claim about what another hash seed can generate.
    /// Apply once to an unmodified tree. At or beyond L this is a no-op.
    pub fn continuation(&self, depth: u32, higher: bool) -> Self {
        if depth >= self.levels {
            return *self;
        }
        assert!(self.prescribed.is_none(), "start from the original tree");
        // High response: w=9/32, contrast 29/64. Low response:
        // w=1/2, highest encodable contrast strictly below 57/64.
        let word = if higher { 0 } else { 0xffff_ff80_0000 };
        Self {
            prescribed: Some((1u64 << depth, word)),
            ..*self
        }
    }
    fn word(&self, id: u64) -> u64 {
        if let Some((first, bits)) = self.prescribed {
            if id >= first {
                return bits;
            }
        }
        mix(self.key ^ id)
    }
    /// Bound the area-weighted response K/(1+K) using only the first
    /// depth splits. Deeper requests saturate at full enumeration.
    pub fn bounds(&self, depth: u32) -> (f64, f64) {
        self.partial(depth, |n| {
            (
                (response(n.k - n.r) + response(n.k + n.r)) * 0.5,
                response(n.k),
            )
        })
    }

    /// A tighter alternative to bounds. Uses the law of total variance
    /// and the exact Taylor remainder of k/(1+k). Same node count.
    pub fn variance_bounds(&self, depth: u32) -> (f64, f64) {
        let s = S[self.levels.saturating_sub(depth) as usize];
        self.partial(depth, |n| {
            let t = 1. + n.k;
            let r = n.r;
            let v = r * r * s / (t * t);
            let mean = response(n.k);
            (mean - B * v / (t - r), mean - A * v / (t + r))
        })
    }
    /// Bound each unseen split's exact Jensen deficit, then telescope.
    /// Uses the same observed nodes as variance_bounds. See CARPET.md.
    pub fn split_bounds(&self, depth: u32) -> (f64, f64) {
        let s = S[self.levels.saturating_sub(depth) as usize];
        self.partial(depth, |n| {
            let t = 1. + n.k;
            let rho = n.r / t;
            let rho2 = rho * rho;
            // E[(1+z)^-3] <= 1 + H(max |z|) Var(z).
            let h = |x: f64| {
                let u = 1. - x;
                (6. - 8. * x + 3. * x * x) / (u * u * u)
            };
            let c = |x: f64| 1. / (1. - 0.5625 * 0.890625 * 0.890625 * x * x);
            let first = (s - 1.).min(0.1225);
            let later = s - 1. - first;
            let next = 0.35 * rho / (1. - 0.65 * rho);
            let u1 = 1. + h(0.65 * rho) * B * rho2;
            let tail = 1. + h(rho) * B * s * rho2;
            let upper = B * (c(rho) + c(next) * (first * u1 + later * tail));
            let lower = A * s / (1. + 0.4375 * 0.453125 * rho);
            let scale = rho2 / t;
            let mean = response(n.k);
            (mean - upper * scale, mean - lower * scale)
        })
    }

    fn partial(&self, depth: u32, frontier: impl Fn(Node) -> (f64, f64) + Copy) -> (f64, f64) {
        if depth >= self.levels {
            let x = self.exact();
            return (x, x);
        }
        let (lo, hi) = if self.prescribed.is_none() {
            ROOT.enclose(|id| mix(self.key ^ id), depth, frontier)
        } else {
            ROOT.enclose(|id| self.word(id), depth, frontier)
        };
        // Allow for finite precision in the omitted subtree and the two
        // different evaluations. At full depth use identical arithmetic.
        let pad = 32. * f64::EPSILON * f64::from(self.levels + 1);
        (lo - pad, hi + pad)
    }
    /// Reference, O(2^levels) time and O(levels) stack.
    pub fn exact(&self) -> f64 {
        if self.prescribed.is_none() {
            ROOT.all(|id| mix(self.key ^ id), self.levels)
        } else {
            ROOT.all(|id| self.word(id), self.levels)
        }
    }

    /// Return (area fraction, intrinsic rate) without reading siblings.
    pub fn leaf(&self, index: u64) -> (f64, f64) {
        assert!(index < 1u64 << self.levels);
        let (mut weight, mut node) = (1., ROOT);
        for level in (0..self.levels).rev() {
            let (w, l, r) = node.split(self.word(node.id));
            if (index >> level) & 1 == 0 {
                node = l;
                weight *= w;
            } else {
                node = r;
                weight *= 1. - w;
            }
        }
        (weight, node.k)
    }
    /// Area fraction in the half-open prefix [0,end).
    pub fn prefix_mass(&self, end: u64) -> f64 {
        let size = 1u64 << self.levels;
        assert!(end <= size);
        if end == size {
            return 1.;
        }
        let (mut weight, mut node, mut sum) = (1., ROOT, 0.);
        for level in (0..self.levels).rev() {
            let (w, l, r) = node.split(self.word(node.id));
            if (end >> level) & 1 == 0 {
                node = l;
                weight *= w;
            } else {
                sum += weight * w;
                node = r;
                weight *= 1. - w;
            }
        }
        sum
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn leaves_conserve_area_and_rate_in_any_order() {
        let mut min = 1f64;
        let mut max = 0f64;
        for seed in [0, 20261213, u64::MAX] {
            for levels in 0..=12 {
                let c = Carpet::new(seed, 83, levels);
                let n = 1u64 << levels;
                let (mut area, mut rate, mut flux) = (0., 0., 0.);
                for index in 0..n {
                    let (a, k) = c.leaf(index);
                    assert!(a > 0. && (0.1..1.9).contains(&k));
                    assert!((area - c.prefix_mass(index)).abs() < 5e-14);
                    area += a;
                    rate += a * k;
                    flux += a * response(k);
                }
                assert!((area - 1.).abs() < 5e-14);
                assert!((rate - 1.).abs() < 5e-14);
                assert!((flux - c.exact()).abs() < 5e-14);
                assert_eq!(c.prefix_mass(n), 1.);
                if levels == 12 {
                    min = min.min(flux);
                    max = max.max(flux);
                }
                let copy = Carpet::new(seed, 83, levels);
                for index in (0..n).rev() {
                    assert_eq!(copy.leaf(index), c.leaf(index));
                }
            }
        }
        assert!(max - min > 1e-3);
    }

    #[test]
    fn intervals_nest_and_cover_exhaustive_response() {
        let mut min = 1f64;
        let mut max = 0f64;
        let mut widest = [0f64; 13];
        for site in 0..256 {
            let c = Carpet::new(3911, site, 12);
            let exact = c.exact();
            min = min.min(exact);
            max = max.max(exact);
            let (mut a, mut b) = (0., 1.);
            for depth in 0..=12 {
                let (lo, hi) = c.bounds(depth);
                assert!(a - 1e-15 <= lo && hi <= b + 1e-15);
                assert!(lo <= exact && exact <= hi);
                widest[depth as usize] = widest[depth as usize].max(hi - lo);
                let r = 0.9 * 0.35f64.powi(depth as i32);
                // t = 1+k >= 1.1+r, so t*(t²-r²) >= 1.1³.
                assert!(hi - lo <= r * r / 1.1f64.powi(3) + 2e-13);
                (a, b) = (lo, hi);
            }
            assert_eq!(c.bounds(20), (exact, exact));
        }
        eprintln!("256 sites, L=12, response [{min},{max}], max widths {widest:?}");
        assert!(max - min > 0.01);
        assert!(widest[6] < 1e-6);
    }

    #[test]
    fn variance_enclosures_improve_on_jensen_without_extra_splits() {
        let mut widest = [0f64; 13];
        for site in 0..256 {
            let c = Carpet::new(3911, site, 12);
            let x = c.exact();
            let mut previous = (0., 1.);
            for d in 0..=12 {
                let (a, b) = c.bounds(d);
                let (lo, hi) = c.variance_bounds(d);
                assert!(a <= lo && lo <= x && x <= hi && hi <= b);
                assert!(previous.0 <= lo && hi <= previous.1);
                assert!(hi - lo <= 0.35 * (b - a));
                widest[d as usize] = widest[d as usize].max(hi - lo);
                previous = (lo, hi);
            }
            assert_eq!(c.variance_bounds(u32::MAX), (x, x));
        }
        eprintln!("256 sites, L=12, max variance widths {widest:?}");
    }

    #[test]
    fn split_deficit_encloses_ordinary_and_contrast_extremes() {
        let mut widest = [0f64; 13];
        for site in 0..128 {
            let c = Carpet::new(9271, site, 12);
            let f = c.exact();
            for d in 0..=12 {
                let (a, b) = c.variance_bounds(d);
                let (lo, hi) = c.split_bounds(d);
                assert!(a - 1e-15 <= lo && lo <= f && f <= hi && hi <= b + 1e-15);
                widest[d as usize] = widest[d as usize].max(hi - lo);
                for higher in [false, true] {
                    let alt = c.continuation(d, higher);
                    let x = alt.exact();
                    assert!(lo <= x && x <= hi);
                }
            }
        }
        eprintln!("128 sites, max split widths {widest:?}");
    }

    #[test]
    fn split_bounds_survive_adversarial_endpoint_words() {
        let n = 8;
        let tree = Carpet::new(0, 0, n);
        let (lo, hi) = tree.split_bounds(0);
        for i in 0u64..=64 {
            for j in [0u64, 1, 0x80_0000, 0xff_fffe, 0xff_ffff] {
                for sign in [0u64, 1] {
                    let word = (sign << 63) | (j << 24) | (i * 0xff_ffff / 64);
                    let x = ROOT.all(|_| word, n);
                    let y = ROOT.all(|id| if id & 1 == 0 { word } else { !word }, n);
                    assert!(lo <= x && x <= hi && lo <= y && y <= hi);
                }
            }
        }
    }

    #[test]
    fn children_keep_the_parent_realization_at_deeper_levels() {
        for levels in 0..32 {
            let c = Carpet::new(933, 1213, levels);
            let d = Carpet::new(933, 1213, levels + 1);
            for i in 0..256 {
                let index = mix(i + 2134) & ((1u64 << levels) - 1);
                let (a, k) = c.leaf(index);
                let (l, p) = d.leaf(2 * index);
                let (r, q) = d.leaf(2 * index + 1);
                assert!((l + r - a).abs() < 1e-15 * a);
                assert!((l * p + r * q - a * k).abs() < 1e-15 * a);
                let radius = 0.9 * 0.35f64.powi(levels as i32);
                assert!((p - k).abs().max((q - k).abs()) + 0.35 * radius <= radius + 3e-16);
                assert_eq!(c.prefix_mass(index), d.prefix_mass(2 * index));
            }
        }
    }

    #[test]
    fn addresses_share_structure_and_ignore_read_order() {
        use rayon::prelude::*;
        let c = Carpet::new(4291, 39, 18);
        let ids = (0..1024)
            .map(|i| mix(i + 129) % (1u64 << 18))
            .collect::<Vec<_>>();
        let mut reads = ids
            .par_iter()
            .rev()
            .map(|&id| c.leaf(id))
            .collect::<Vec<_>>();
        reads.reverse();
        let mut distant = 0.;
        for (&id, &(a, k)) in ids.iter().zip(&reads) {
            assert_eq!(c.leaf(id), (a, k));
            let sibling = c.leaf(id ^ 1).1;
            let unrelated = c.leaf(id ^ (1 << 17)).1;
            assert!((k - sibling).abs() <= 0.9 * 0.35f64.powi(17) + 1e-15);
            distant += (k - unrelated).abs();
        }
        assert!(distant / ids.len() as f64 > 0.1);
    }

    #[test]
    fn continuations_keep_observed_splits_and_change_true_response() {
        let levels = 10;
        for site in 0..16 {
            let c = Carpet::new(3221, site, levels);
            for depth in 0..levels {
                let lo = c.continuation(depth, false);
                let hi = c.continuation(depth, true);
                let (a, b) = c.variance_bounds(depth);
                let (x, y) = (lo.exact(), hi.exact());
                assert!(a <= x && x < y && y <= b);
                for alt in [lo, hi] {
                    assert_eq!(alt.bounds(depth), c.bounds(depth));
                    assert_eq!(alt.variance_bounds(depth), c.variance_bounds(depth));
                    let parent = Carpet::new(3221, site, depth);
                    let size = 1u64 << (levels - depth);
                    let mut f = 0.;
                    for i in 0..1u64 << depth {
                        let (area, mean) = parent.leaf(i);
                        assert_eq!(alt.prefix_mass(i * size), c.prefix_mass(i * size));
                        let (mut sum, mut rate) = (0., 0.);
                        for j in i * size..(i + 1) * size {
                            let (w, k) = alt.leaf(j);
                            sum += w;
                            rate += w * k;
                            f += w * response(k);
                        }
                        assert!((sum - area).abs() < 1e-13 * area);
                        assert!((rate - mean * area).abs() < 1e-13 * area);
                    }
                    assert!((alt.exact() - f).abs() < 1e-13);
                    let (l, u) = alt.variance_bounds(depth + 1);
                    assert!(l <= alt.exact() && alt.exact() <= u);
                }
            }
            assert_eq!(c.continuation(levels, true), c);
            assert_eq!(c.continuation(u32::MAX, false), c);
        }
    }

    #[test]
    fn partial_work_at_level_32_does_not_require_enumeration() {
        let c = Carpet::new(71, 417, 32);
        let mut outer = c.bounds(0);
        for depth in 1..=14 {
            let (lo, hi) = c.bounds(depth);
            assert!(outer.0 <= lo && lo <= hi && hi <= outer.1);
            outer = (lo, hi);
        }
        assert!(outer.1 - outer.0 < 1e-12);
        let end = 1u64 << 32;
        assert!(c.leaf(end - 1).0 > 0.);
        assert_eq!(c.prefix_mass(end), 1.);
        assert_eq!(c.prefix_mass(0), 0.);
    }

    #[test]
    #[should_panic]
    fn no_overflowing_address() {
        Carpet::new(0, 0, 33);
    }

    #[test]
    #[should_panic]
    fn no_aliasing_past_last_leaf() {
        Carpet::new(0, 0, 32).leaf(1u64 << 32);
    }

    #[test]
    #[ignore = "L=18 scalar timings and coverage"]
    fn throughput() {
        use std::hint::black_box;
        use std::time::Instant;
        let sites = (0..32)
            .map(|i| Carpet::new(20261213, i, 18))
            .collect::<Vec<_>>();
        let start = Instant::now();
        let reference = sites.iter().map(Carpet::exact).collect::<Vec<_>>();
        eprintln!(
            "full enumeration {:.2} ns/site",
            start.elapsed().as_nanos() as f64 / sites.len() as f64
        );
        for depth in [0, 1, 2, 4, 6, 8, 10, 12, 14, 16, 18] {
            let mut widest = 0f64;
            let mut widest_variance = 0f64;
            for (c, &x) in sites.iter().zip(&reference) {
                let (lo, hi) = c.bounds(depth);
                assert!(lo <= x && x <= hi);
                widest = widest.max(hi - lo);
                let (lo, hi) = c.variance_bounds(depth);
                assert!(lo <= x && x <= hi);
                widest_variance = widest_variance.max(hi - lo);
            }
            let reps = (1usize << 20 >> depth).max(32);
            let start = Instant::now();
            for i in 0..reps {
                black_box(black_box(&sites[i % sites.len()]).bounds(black_box(depth)));
            }
            let elapsed = start.elapsed().as_nanos() as f64 / reps as f64;
            let start = Instant::now();
            for i in 0..reps {
                black_box(black_box(&sites[i % sites.len()]).variance_bounds(black_box(depth)));
            }
            let var_elapsed = start.elapsed().as_nanos() as f64 / reps as f64;
            eprintln!("depth {depth:2}, {reps:7} samples, {elapsed:12.2}/{var_elapsed:12.2} ns/site, max width {widest:e}/{widest_variance:e}");
        }
    }
}
