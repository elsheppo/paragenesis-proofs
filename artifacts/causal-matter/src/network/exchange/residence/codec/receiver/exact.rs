//! Positive dyadic interval arithmetic for the one exceptional comparison.
//! Each value has n fractional 32-bit limbs and one integer limb. No global
//! precision, platform transcendental call or approximate comparison.
use super::Seal;
use std::cmp::Ordering;
#[derive(Clone, Debug)]
struct Nat(Vec<u32>);
impl Nat {
    fn value(n: usize, i: u32) -> Self {
        let mut digits = vec![0; n + 1];
        digits[n] = i;
        Self(digits)
    }
    fn add(&self, b: &Self) -> Self {
        let mut v = 0;
        let mut d = self.0.clone();
        for (x, &y) in d.iter_mut().zip(&b.0) {
            v += *x as u64 + y as u64;
            *x = v as u32;
            v >>= 32;
        }
        assert_eq!(v, 0);
        Self(d)
    }
    fn up(mut self, sticky: bool) -> Self {
        if sticky {
            for a in &mut self.0 {
                let (b, carry) = a.overflowing_add(1);
                *a = b;
                if !carry {
                    return self;
                }
            }
            panic!("roundoff overflow")
        }
        self
    }
    fn sub(&self, b: &Self) -> Self {
        let mut v = 0;
        let mut d = self.0.clone();
        for (x, &y) in d.iter_mut().zip(&b.0) {
            v += *x as i64 - y as i64;
            *x = v as u32;
            v >>= 32;
        }
        if v != 0 {
            d.fill(0);
        }
        Self(d)
    }
    fn mul(&self, b: &Self, upper: bool) -> Self {
        let n = self.0.len() - 1;
        let mut d = vec![0; 2 * n + 2];
        for (i, &x) in self.0.iter().enumerate() {
            let mut carry = 0;
            for (j, &y) in b.0.iter().enumerate() {
                let s = x as u64 * y as u64 + d[i + j] as u64 + carry;
                d[i + j] = s as u32;
                carry = s >> 32;
            }
            d[i + n + 1] = carry as u32;
        }
        assert_eq!(d[2 * n + 1], 0);
        Self(d[n..=2 * n].to_vec()).up(upper && d[..n].iter().any(|&x| x != 0))
    }
    fn small_div(&self, b: u32, upper: bool) -> Self {
        let mut rem = 0u64;
        let mut d = self.0.clone();
        for x in d.iter_mut().rev() {
            let a = (rem << 32) + *x as u64;
            *x = (a / b as u64) as u32;
            rem = a % b as u64;
        }
        Self(d).up(upper && rem != 0)
    }
    fn div(&self, b: &Self, upper: bool) -> Self {
        let n = self.0.len() - 1;
        assert!(b.0[n] > 0 && b.0[n] < 1000);
        let mut rem = Self::value(n, 0);
        let mut y = Self::value(n, 0);
        for k in (0..(2 * n + 1) * 32).rev() {
            let mut bit = if k >= 32 * n {
                (self.0[k / 32 - n] >> (k % 32)) & 1
            } else {
                0
            };
            for x in &mut rem.0 {
                let next = *x >> 31;
                *x = (*x << 1) + bit;
                bit = next;
            }
            assert_eq!(bit, 0);
            if rem.cmp(b) != Ordering::Less {
                rem = rem.sub(b);
                y.0[k / 32] |= 1 << (k % 32);
            }
        }
        y.up(upper && rem.0.iter().any(|&x| x != 0))
    }
}
#[derive(Clone, Debug)]
struct I(Nat, Nat);
impl I {
    fn int(n: usize, i: u32) -> Self {
        let v = Nat::value(n, i);
        Self(v.clone(), v)
    }
    fn from_float(n: usize, x: f64) -> Self {
        assert!((0.0..=1.).contains(&x));
        let mut a = Nat::value(n, x as u32);
        let mut f = x.fract();
        for i in (0..n).rev() {
            f *= 4294967296.;
            a.0[i] = f as u32;
            f -= a.0[i] as f64;
        }
        Self(a.clone(), a.up(f > 0.))
    }
    fn add(&self, b: &Self) -> Self {
        Self(self.0.add(&b.0), self.1.add(&b.1))
    }
    fn excess(&self, b: &Self) -> Self {
        Self(self.0.sub(&b.1), self.1.sub(&b.0))
    }
    fn mul(&self, b: &Self) -> Self {
        Self(self.0.mul(&b.0, false), self.1.mul(&b.1, true))
    }
    fn divide(&self, b: &Self) -> Self {
        Self(self.0.div(&b.1, false), self.1.div(&b.0, true))
    }
    fn over(&self, b: u32) -> Self {
        Self(self.0.small_div(b, false), self.1.small_div(b, true))
    }
}
struct Clock {
    limbs: usize,
    lambda: I,
    m: Vec<I>,
    limit: I,
}
impl Clock {
    fn new(length: usize, limbs: usize) -> Self {
        let int = |i| I::int(limbs, i);
        let mut e = I(Nat::value(limbs, 1), Nat::value(limbs, 2));
        for j in (1..=u32::try_from(limbs * 32).unwrap()).rev() {
            e = int(1).add(&e.over(j));
        }
        let lambda = e.excess(&int(1)).divide(&e.add(&int(1)));
        // Riccati recursion for the lag magnitudes. Intersect with the
        // analytic bound m_j <= (1/2) 10^-j, including a geometric tail.
        let last = (length + 3).min(10 * limbs);
        let mut m: Vec<I> = vec![];
        let mut limit = int(1).over(2);
        for j in 0..last {
            let mut value = if j == 0 {
                int(1)
                    .add(&lambda.mul(&int(2)))
                    .excess(&lambda.mul(&lambda))
                    .over(4)
            } else {
                let n = u32::try_from(j).unwrap();
                let mut b = int(u32::from(n == 1));
                for k in 0..j - 1 {
                    b = b.add(&m[k].mul(&m[j - 2 - k]));
                }
                int(4 * n - 2)
                    .add(&lambda.mul(&int(2)))
                    .mul(&m[j - 1])
                    .excess(&b)
                    .over(4 * (n + 1))
            };
            if value.1.cmp(&limit.1) == Ordering::Greater {
                value.1 = limit.1.clone();
            }
            assert!(value.0.cmp(&value.1) != Ordering::Greater);
            m.push(value);
            limit = limit.over(10);
        }

        Self {
            limbs,
            lambda,
            m,
            limit,
        }
    }
    fn evaluate(&self, y: &[I; 4]) -> I {
        let int = |v| I::int(self.limbs, v);
        let m = &self.m;
        let lambda = &self.lambda;
        let mut q: Vec<I> = vec![];
        let mut sum = int(0);
        for t in 0..4 {
            let h = int(1).excess(&sum.over(64));
            let mut response = int(128).mul(&y[t]);
            for j in 0..t {
                response = response.add(&m[t - 1 - j].mul(&q[j]));
            }
            let mut load = h.mul(&response);
            if t > 0 {
                load = load.add(&q[t - 1]);
            }
            if t == 3 {
                load = load.add(&int(8240));
            }
            let cur = load.divide(&int(129).add(&lambda.mul(&h)));
            sum = sum.add(&cur);
            q.push(cur);
        }
        sum
    }
    fn solve(&self, y: &[I; 4]) -> Option<Seal> {
        let sum = self.evaluate(y);
        let int = |v| I::int(self.limbs, v);
        if sum.0.cmp(&int(64).0) != Ordering::Less {
            Some(Seal::Four)
        } else if sum.1.cmp(&int(64).1) == Ordering::Less {
            Some(Seal::Five)
        } else {
            None
        }
    }

    fn response(&self, past: &[I]) -> [I; 4] {
        std::array::from_fn(|t| {
            let mut v = I::int(self.limbs, 0);
            for (u, weight) in past.iter().zip(&self.m[t..]) {
                v = v.add(&u.mul(weight));
            }
            if past.len() + t > self.m.len() {
                v.1 = v.1.add(&self.limit.1);
            }
            v
        })
    }
    fn test(&self, past: &[I]) -> Option<Seal> {
        self.solve(&self.response(past))
    }
}
impl Clock {
    fn history(&self, past: &[f64]) -> [I; 4] {
        // Preserve one element beyond the computed horizon so that
        // response() also books the missing tail on the first return.
        let input: Vec<_> = past
            .iter()
            .take(self.m.len() + 1)
            .map(|&x| I::from_float(self.limbs, x))
            .collect();
        self.response(&input)
    }
}
fn attempt(past: &[f64], limbs: usize) -> Option<Seal> {
    let world = Clock::new(past.len(), limbs);
    world.solve(&world.history(past))
}
pub(super) fn decide(past: &[f64]) -> Seal {
    let mut n = 3;
    loop {
        if let Some(clock) = attempt(past, n) {
            return clock;
        }
        n = n.checked_mul(2).expect("precision exhausted");
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn product_and_division_are_outward() {
        let mut seed = 1u64;
        for _ in 0..12000 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(7);
            let a = (seed >> 12) as u128;
            let b = (1u128 << 32) + ((seed >> 27) % 100000000000) as u128;
            let u = |x: u128| Nat(vec![x as u32, (x >> 32) as u32]);
            let x = u(a);
            let y = u(b);
            for up in [false, true] {
                let ratio = |a: u128, b: u128| if up { a.div_ceil(b) } else { a / b };
                assert_eq!(x.div(&y, up).cmp(&u(ratio(a << 32, b))), Ordering::Equal);
                assert_eq!(
                    x.mul(&y, up).cmp(&u(ratio(a * b, 1 << 32))),
                    Ordering::Equal
                );
            }
        }
    }
    #[test]
    fn oldest_omitted_impulse_has_an_upper_allowance() {
        let clock = Clock::new(31, 3);
        assert_eq!(clock.m.len(), 30);
        let mut past = [0.; 31];
        past[30] = 1.;
        let a = clock.history(&past);
        let b = clock.history(&past[..30]);
        assert_eq!(b[0].1, Nat::value(3, 0));
        for v in a {
            assert_eq!(v.1, clock.limit.1);
            assert!(v.1 > v.0);
        }
    }
    #[test]
    fn refinement_changes_an_unresolved_decision() {
        let x = 0.759451702631877f64;
        for (a, y) in [(x, Seal::Five), (x.next_up(), Seal::Four)] {
            assert!(attempt(&[a], 1).is_none());
            assert_eq!(attempt(&[a], 3), Some(y));
            assert_eq!(attempt(&[a], 6), Some(y));
        }
        assert_eq!(decide(&[1.; 256]), Seal::Four);
        assert_eq!(decide(&[0.; 256]), Seal::Five);
    }
}

/// Adversarial history. Newest first. A checked grid transition at
/// each stage keeps every older control capable of changing the seal.
pub fn adversary(n: usize) -> Vec<u8> {
    assert!((1..=512).contains(&n));
    let mut words = Vec::with_capacity(n);
    let mut l = 4 + n.div_ceil(8);
    while words.len() < n {
        let world = Clock::new(n, l);
        let mut y: [I; 4] = std::array::from_fn(|_| I::int(l, 0));
        let add = |y: &[I; 4], i: usize, w: u8| {
            let x = I::int(l, w as u32).over(128);
            std::array::from_fn(|j| y[j].add(&x.mul(&world.m[i + j])))
        };
        for (i, &w) in words.iter().enumerate() {
            y = add(&y, i, w);
        }
        'stage: while words.len() < n {
            let i = words.len();
            let (mut a, mut b) = (0u8, 128u8);
            while b - a > 1 {
                let k = a + (b - a) / 2;
                match world.solve(&add(&y, i, k)) {
                    Some(Seal::Four) => b = k,
                    Some(Seal::Five) => a = k,
                    None => break 'stage,
                }
            }
            assert!((2..=112).contains(&b));
            let w = b - 2;
            y = add(&y, i, w);
            assert_eq!(world.solve(&y), Some(Seal::Five));
            words.push(w);
        }
        l *= 2;
    }
    words
}
/// Verify individual counterfactuals with the original entire word
/// vector. Reuse spatial coefficients, recompute each changed forcing.
pub fn flips(words: &[u8]) -> usize {
    let n = words.len();
    assert!((1..=512).contains(&n) && words.iter().all(|&v| v <= 128));
    let l = 4 + n.div_ceil(8);
    let w = Clock::new(n, l);
    let mut past: Vec<_> = words
        .iter()
        .map(|&v| I::int(l, v as u32).over(128))
        .collect();
    assert_eq!(w.test(&past), Some(Seal::Five));
    (0..n)
        .filter(|&j| {
            let old = past[j].clone();
            past[j] = I::int(l, 1);
            let status = w.test(&past);
            past[j] = old;
            status == Some(Seal::Four)
        })
        .count()
}

#[derive(Debug)]
pub struct Query {
    pub clock: Option<Seal>,
    pub reads: usize,
    pub max_depth: usize,
    pub fractional_bits: usize,
}
impl I {
    fn digit(l: usize, d: usize) -> Self {
        let bit = 32 * l - d;
        let mut v = Nat::value(l, 0);
        v.0[bit / 32] = 1 << (bit % 32);
        Self(v.clone(), v)
    }
}
/// No promise of grid-valued inputs. Query arbitrary binary prefixes,
/// keep both possible suffix extremes, decide by interval arithmetic.
/// The slope constant 3.45 is used only as a finite schedule proposal.
pub fn observe(n: usize, mut digit: impl FnMut(usize, usize) -> bool) -> Query {
    assert!((1..=512).contains(&n));
    let l = 4 + n.div_ceil(8);
    let world = Clock::new(n, l);
    let mut past = Vec::with_capacity(n);
    let mut reads = 0;
    let mut max_depth = 0;
    for j in 0..n {
        let age = n - 1 - j;
        let depth = (345 * age).div_ceil(100) + n.next_power_of_two().ilog2() as usize + 8;
        let mut x = I::int(l, 0);
        for d in 1..=depth {
            if digit(j, d) {
                x = x.add(&I::digit(l, d))
            }
            reads += 1;
        }
        x.1 = x.1.add(&I::digit(l, depth).1);
        max_depth = max_depth.max(depth);
        past.push(x);
    }
    Query {
        clock: world.test(&past),
        reads,
        max_depth,
        fractional_bits: 32 * l,
    }
}

impl Clock {
    /// Enclose the slope of S4 at every point that could still seal late
    /// above this anchor. The box uses the global .88 slope lower bound.
    fn slopes(&self, y: &[I; 4], gap: &I) -> Vec<Nat> {
        let int = |k| I::int(self.limbs, k);
        let mut q: Vec<I> = vec![];
        let mut sum = int(0);
        let mut dq: Vec<[I; 4]> = vec![];
        let slack = gap.mul(&int(25)).over(22);
        for t in 0..4 {
            let h = int(1).excess(&sum.over(64));
            let mut z = y[t].clone();
            z.1 = z.1.add(&slack.1);
            let mut r = z.mul(&int(128));
            for (i, v) in q.iter().enumerate() {
                r = r.add(&v.mul(&self.m[t - 1 - i]))
            }
            let den = int(129).add(&self.lambda.mul(&h));
            let mut load = h.mul(&r);
            if t > 0 {
                load = load.add(&q[t - 1])
            }
            if t == 3 {
                load = load.add(&int(8240))
            }
            let u = load.divide(&den);
            sum = sum.add(&u);
            // The coefficients before clipping are nonnegative throughout
            // the physical input cube. See OLDEST.md for this sign check.
            let factors: Vec<_> = (0..t)
                .map(|j| {
                    int(u32::from(j + 1 == t))
                        .add(&h.mul(&self.m[t - 1 - j]))
                        .add(&self.lambda.mul(&u).over(64))
                        .excess(&r.over(64))
                })
                .collect();
            let row = std::array::from_fn(|i| {
                let mut a = if i == t { h.mul(&int(128)) } else { int(0) };
                for j in 0..t {
                    a = a.add(&factors[j].mul(&dq[j][i]))
                }
                a.divide(&den)
            });
            q.push(u);
            dq.push(row);
        }
        let v: [I; 4] = std::array::from_fn(|t| dq.iter().fold(int(0), |a, b| a.add(&b[t])));
        (0..self.m.len() - 3)
            .map(|j| {
                v.iter()
                    .enumerate()
                    .fold(int(0), |a, (t, b)| a.add(&self.m[j + t].mul(b)))
                    .0
            })
            .collect()
    }
}

impl PartialEq for Nat {
    fn eq(&self, b: &Self) -> bool {
        self.0 == b.0
    }
}
impl Eq for Nat {}
impl Ord for Nat {
    fn cmp(&self, b: &Self) -> Ordering {
        assert_eq!(self.0.len(), b.0.len());
        self.0.iter().rev().cmp(b.0.iter().rev())
    }
}
impl PartialOrd for Nat {
    fn partial_cmp(&self, b: &Self) -> Option<Ordering> {
        Some(self.cmp(b))
    }
}
fn plan(slopes: &[Nat], gap: &Nat, last: u8) -> Option<Vec<usize>> {
    // All costs are lower bounds in units of 2^-p. The next halving
    // saves ceil(z/2), so choosing the largest z is optimal.
    let n = slopes.len();
    let p = (gap.0.len() - 1) * 32;
    let mut heap = std::collections::BinaryHeap::new();
    let mut total = Nat::value(p / 32, 0);
    for (i, v) in slopes[..n - 1].iter().enumerate() {
        let z = v.small_div(128, false);
        if z.cmp(gap) != Ordering::Greater {
            return None;
        }
        total = total.add(&z);
        heap.push((z, i))
    }
    let mut depths = vec![7; n];
    let mut base = 7 * (n - 1);
    let mut best = usize::MAX;
    let mut result = None;
    let mut charges = vec![slopes[n - 1].clone()];
    for d in 1..=p {
        charges.push(charges[d - 1].small_div(2, false))
    }
    for (d, charge) in charges.iter_mut().enumerate().take(7) {
        let span = 128 >> d;
        let room = span - last % span;
        *charge = slopes[n - 1].mul(&I::int(p / 32, room as u32).over(128).0, false);
    }
    for (d, z) in charges.iter().enumerate().rev() {
        if z.cmp(gap) == Ordering::Greater {
            break;
        }
        let budget = gap.sub(z);
        while total.cmp(&budget) == Ordering::Greater {
            let Some((v, i)) = heap.pop() else {
                return result;
            };
            let half = v.small_div(2, false);
            total = total.sub(&v).add(&half);
            heap.push((half, i));
            depths[i] += 1;
            base += 1;
        }
        if base + d < best {
            depths[n - 1] = d;
            best = base + d;
            result = Some(depths.clone())
        }
    }
    result
}
#[derive(Debug)]
pub struct Audit {
    /// Applies to the terminating seven-bit anchor, even when alternative
    /// names are arbitrary reals. No grid promise is given to the observer.
    pub anchor: Vec<u8>,
    pub anchor_lower: usize,
    pub query: Query,
    pub depths: Vec<usize>,
}
/// A charged observer specialized to hard late seals. Unresolved cases
/// return None in the clock field. Reading seven digits gives a proposal
/// only. Every decision is made on the resulting box, without assuming
/// the remaining digits are zero.
pub fn allocate(n: usize, mut digit: impl FnMut(usize, usize) -> bool) -> Audit {
    assert!((1..=512).contains(&n));
    let l = 4 + n.div_ceil(8);
    let w = Clock::new(n, l);
    let mut words = vec![0u8; n];
    for (i, word) in words[..n - 1].iter_mut().enumerate() {
        for d in 1..=7 {
            *word = *word * 2 + u8::from(digit(i, d))
        }
    }
    let mut past: Vec<_> = words
        .iter()
        .map(|&v| I::int(l, v as u32).over(128))
        .collect();
    let mut depths = vec![7; n];
    let mut lower = 0;
    let mut prefix = 0u8;
    let mut pilot = 0;
    // The last age need not even be queried to depth seven. Try the
    // closest seven-bit word under the upper endpoint of its prefix.
    for d in 0..=7 {
        if d != 0 {
            prefix = prefix * 2 + u8::from(digit(n - 1, d))
        }
        pilot = d;
        words[n - 1] = ((prefix + 1) << (7 - d)) - 1;
        past[n - 1] = I::int(l, words[n - 1] as u32).over(128);
        let y = w.response(&past);
        if w.solve(&y) == Some(Seal::Five) {
            let gap = I::int(l, 64).excess(&w.evaluate(&y));
            if let Some(mut a) = plan(&w.slopes(&y, &gap), &gap.1, words[n - 1]) {
                if d == 7 || a[n - 1] <= d {
                    lower = a.iter().sum();
                    a[n - 1] = a[n - 1].max(d);
                    depths = a;
                    break;
                }
            }
        }
    }
    // Restore the actual lower corner before making any decision.
    past[n - 1] = I::int(l, prefix as u32).over(1 << pilot);
    let mut hi = Vec::new();
    for (i, &d) in depths.iter().enumerate() {
        let paid = if i + 1 == n { pilot } else { 7 };
        for k in paid + 1..=d {
            if digit(i, k) {
                past[i] = past[i].add(&I::digit(l, k))
            }
        }
        hi.push(past[i].add(&I::digit(l, d)));
    }
    let clock = if w.test(&past) == Some(Seal::Four) {
        Some(Seal::Four)
    } else if w.test(&hi) == Some(Seal::Five) {
        Some(Seal::Five)
    } else {
        None
    };
    let query = Query {
        clock,
        reads: depths.iter().sum(),
        max_depth: *depths.iter().max().unwrap(),
        fractional_bits: l * 32,
    };
    Audit {
        anchor: words,
        anchor_lower: lower,
        query,
        depths,
    }
}

#[cfg(test)]
mod certificate_tests {
    use super::*;
    #[test]
    fn literal_completions_rule_out_shorter_prefixes() {
        // No derivatives or pricing routine. For one and two words,
        // exhaust the boundary of the lower budget simplex. Inward
        // dyadic points avoid relying on endpoint naming conventions.
        for (words, k) in [(vec![96u8], 7usize), (vec![96u8, 15], 16usize)] {
            let w = Clock::new(words.len(), 4);
            let mut matched = false;
            for budget in [k - 1, k] {
                for a in 0..=budget {
                    if words.len() == 1 && a != budget {
                        continue;
                    }
                    let mut upper = vec![];
                    for (&word, d) in words.iter().zip([a, budget - a]) {
                        let width = 1u64 << (32 - d);
                        let x = (u64::from(word) << 25) / width;
                        upper.push(I::from_float(4, ((x + 1) * width - 1) as f64 / 4294967296.));
                    }
                    let s = w.test(&upper).unwrap();
                    if budget < k {
                        assert_eq!(s, Seal::Four)
                    } else if s == Seal::Five {
                        matched = true
                    }
                }
            }
            assert!(matched)
        }
    }
    #[test]
    fn relaxed_prices_match_exhaustive_integer_search() {
        // Three weights, every possible oldest word and different caps.
        for v in [
            [710351u32, 134997, 19301],
            [998347, 8703, 391],
            [1859, 2011, 223],
        ] {
            let p = v.map(|a| Nat(vec![a, 0]));
            for bound in [0, 1, 3, 6, 12] {
                for last in 0..128 {
                    let ans = plan(&p, &Nat(vec![bound, 0]), last).unwrap();
                    let mut best = usize::MAX;
                    for a in 7..=21 {
                        for b in 7..=21 {
                            let base = (v[0] >> a) + (v[1] >> b);
                            if base > bound {
                                continue;
                            }
                            for d in 0..=21 {
                                let cost = if d >= 7 {
                                    v[2] >> d
                                } else {
                                    let span = 128 >> d;
                                    v[2] * u32::from(span - last % span) / 128
                                };
                                if base + cost <= bound {
                                    best = best.min(a + b + d);
                                    break;
                                }
                            }
                        }
                    }
                    assert_eq!(ans.iter().sum::<usize>(), best)
                }
            }
        }
    }
}
