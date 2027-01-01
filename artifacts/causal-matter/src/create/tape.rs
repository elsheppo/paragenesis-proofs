//! A finite tape for adaptive reads. Every descent uses fresh columns
//! after the parent's last consumed column. A single root-to-node path
//! touches each column at most once. The polynomial degree budgets paths.
use super::sections::Sections;
use std::io::{self, Read};
pub const PRIME: u64 = (1 << 61) - 1;

pub trait Coins {
    fn trial(&mut self) -> Option<[u64; 3]>;
    fn ranks(&mut self) -> Option<&mut Ranks> {
        None
    }
    fn small(&self) -> bool {
        false
    }
    fn packed(&self) -> bool {
        false
    }
    fn bits(&mut self, _n: u32) -> Option<u64> {
        unreachable!()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Plan {
    pub paths: usize,
    pub birth: usize,
    pub descent: usize,
}
impl Plan {
    pub fn trials(samples: usize) -> usize {
        if samples == 0 {
            0
        } else {
            samples
                .checked_add(40)
                .and_then(|v| v.checked_mul(32))
                .expect("trial cap too large")
        }
    }
    /// Three 60-bit chunks in one column plus room for discarded tails.
    pub fn packed_columns(samples: usize, segments: usize) -> usize {
        if samples == 0 {
            return 0;
        }
        samples
            .checked_mul(16)
            .and_then(|n| n.checked_add(4608))
            .and_then(|n| n.checked_mul(35))
            .and_then(|n| n.div_ceil(180).checked_add(segments))
            .expect("packed cap too large")
    }
    pub fn words(self) -> usize {
        self.paths
            .checked_mul(self.descent)
            .and_then(|v| v.checked_add(self.birth))
            .and_then(|v| v.checked_mul(3))
            .expect("tape too large")
    }
    pub fn bytes(self) -> usize {
        self.words().checked_mul(8).expect("seed too large")
    }
}

#[derive(Clone)]
enum Source {
    Raw,
    Test(u64),
    Packed,
    TestPacked(u64),
    Sections(Box<Sections>),
}
#[derive(Clone)]
pub struct Tape {
    plan: Plan,
    coeff: Vec<u64>,
    source: Source,
}
impl Tape {
    /// Uniform independent input bytes give the statistical theorem.
    /// Exactly the bytes consumed can be saved and replayed as the seed.
    pub fn read(plan: Plan, mut input: impl Read) -> io::Result<Self> {
        assert!(plan.paths > 0);
        let coeff = Self::read_values(plan.words(), &mut input)?;
        Ok(Self {
            plan,
            coeff,
            source: Source::Raw,
        })
    }
    fn read_values(words: usize, mut input: impl Read) -> io::Result<Vec<u64>> {
        let mut coeff = vec![0; words];
        let mut buf = [0u8; 8192];
        for page in coeff.chunks_mut(buf.len() / 8) {
            input.read_exact(&mut buf[..page.len() * 8])?;
            for (v, b) in page.iter_mut().zip(buf.chunks_exact(8)) {
                *v = u64::from_le_bytes(b.try_into().unwrap()) % PRIME;
            }
        }
        Ok(coeff)
    }
    pub(super) fn section_read(s: Sections, input: impl Read) -> io::Result<Self> {
        let coeff = Self::read_values(s.bytes() / 8, input)?;
        Ok(Self {
            plan: s.plan,
            coeff,
            source: Source::Sections(Box::new(s)),
        })
    }
    pub(super) fn section_stress(s: Sections) -> Self {
        Self {
            plan: s.plan,
            coeff: vec![],
            source: Source::Sections(Box::new(s)),
        }
    }
    pub(super) fn sections(&self) -> Option<&Sections> {
        if let Source::Sections(s) = &self.source {
            Some(s)
        } else {
            None
        }
    }
    pub(super) fn eval(&self, key: Option<u64>, a: usize, b: usize, x: u64) -> u64 {
        if let Some(key) = key {
            let mut g = TestCoins(key.wrapping_add((a as u64).wrapping_mul(0x9e3779b97f4a7c15)));
            horner((0..b).map(|_| g.word()), x)
        } else {
            horner(self.coeff[a..a + b].iter().copied(), x)
        }
    }
    /// A *test* distribution with only 64 bits of entropy.
    pub fn test_seed(plan: Plan, key: u64) -> Self {
        assert!(plan.paths > 0);
        let mut gen = TestCoins(key);
        Self {
            plan,
            coeff: (0..plan.words()).map(|_| gen.word()).collect(),
            source: Source::Raw,
        }
    }
    /// Jump-ahead evaluation of exactly the same test_seed bytes.
    /// This is a convenience for repeated statistical experiments only.
    pub fn stress(plan: Plan, key: u64) -> Self {
        assert!(plan.paths > 0);
        let _ = plan.words();
        Self {
            plan,
            coeff: vec![],
            source: Source::Test(key),
        }
    }
    pub fn with_packing(mut self) -> Self {
        self.source = match self.source {
            Source::Test(x) | Source::TestPacked(x) => Source::TestPacked(x),
            Source::Sections(s) => Source::Sections(s),
            _ => Source::Packed,
        };
        self
    }
    pub fn packed(&self) -> bool {
        matches!(
            self.source,
            Source::Packed | Source::TestPacked(_) | Source::Sections(_)
        )
    }
    pub fn plan(&self) -> Plan {
        self.plan
    }
    pub fn birth(&self) -> Stream<'_> {
        Stream {
            tape: self,
            label: 0,
            column: 0,
            pool: [0; 3],
            ranks: Ranks::new(),
            available: 0,
            exhausted: false,
        }
    }
    pub fn at(&self, heap: u64, first: usize) -> Stream<'_> {
        assert!(heap > 0 && heap < PRIME && first <= self.plan.descent);
        Stream {
            tape: self,
            label: heap,
            column: first,
            pool: [0; 3],
            ranks: Ranks::new(),
            available: 0,
            exhausted: false,
        }
    }
}
pub struct Stream<'a> {
    tape: &'a Tape,
    label: u64,
    column: usize,
    pool: [u64; 3],
    ranks: Ranks,
    available: u32,
    pub exhausted: bool,
}
fn horner(a: impl Iterator<Item = u64>, x: u64) -> u64 {
    let mut s = 0;
    for v in a {
        let p = s as u128 * x as u128 + v as u128;
        s = (p as u64 & PRIME) + (p >> 61) as u64;
        if s >= PRIME {
            s -= PRIME;
        }
    }
    s
}
impl Stream<'_> {
    pub fn column(&self) -> usize {
        self.column
    }
}
/// Private residual uniform integer after an inverse-CDF decision.
pub struct Ranks {
    pub(super) v: u128,
    pub(super) range: u128,
}
impl Ranks {
    fn new() -> Self {
        Self { v: 0, range: 1 }
    }
}
impl Coins for Stream<'_> {
    fn ranks(&mut self) -> Option<&mut Ranks> {
        Some(&mut self.ranks)
    }
    fn small(&self) -> bool {
        self.label > 0 && self.tape.sections().is_some_and(|s| s.small(self.label))
    }
    fn packed(&self) -> bool {
        self.tape.packed()
    }
    fn bits(&mut self, mut n: u32) -> Option<u64> {
        assert!(n <= 60);
        let mut x = 0;
        while n != 0 {
            if self.available == 0 {
                self.pool = self.trial()?;
                self.available = 180;
            }
            let k = (self.available - 1) / 60;
            let take = n.min(self.available - 60 * k);
            self.available -= take;
            let shift = self.available - 60 * k;
            x = (x << take) | ((self.pool[k as usize] >> shift) & ((1 << take) - 1));
            n -= take;
        }
        Some(x)
    }
    fn trial(&mut self) -> Option<[u64; 3]> {
        if self.label > 0 {
            if let Some(s) = self.tape.sections() {
                if self.column >= s.columns(self.label) {
                    self.exhausted = true;
                    return None;
                }
                self.column += 1;
                return Some(s.values(self.label, self.column - 1, self.tape));
            }
        }
        let plan = self.tape.plan;
        let (b, e, limit) = if self.label == 0 {
            (1, 0, plan.birth)
        } else {
            (plan.paths, plan.birth, plan.descent)
        };
        if self.column >= limit {
            self.exhausted = true;
            return None;
        }
        let start = 3 * (e + self.column * b);
        self.column += 1;
        Some(std::array::from_fn(|j| {
            let a = start + j * b;
            let key = match &self.tape.source {
                Source::Test(key) | Source::TestPacked(key) => Some(*key),
                Source::Sections(s) => s.key,
                _ => None,
            };
            self.tape.eval(key, a, b, self.label)
        }))
    }
}

/// Deterministic SplitMix64 stress stream. Never counted as independent entropy.
pub struct TestCoins(pub u64);
impl TestCoins {
    pub fn word(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        (z ^ (z >> 31)) % PRIME
    }
}
impl Coins for TestCoins {
    fn trial(&mut self) -> Option<[u64; 3]> {
        Some([self.word(), self.word(), self.word()])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn prime_and_horner() {
        let mut a = 4u128;
        for _ in 0..59 {
            a = (a * a - 2) % PRIME as u128;
        }
        assert_eq!(a, 0);
        let mut g = TestCoins(19);
        for n in 1..=128 {
            let c: Vec<_> = (0..n).map(|_| g.word()).collect();
            let x = g.word();
            let y = c
                .iter()
                .fold(0u128, |t, &w| (t * x as u128 + w as u128) % PRIME as u128);
            assert_eq!(horner(c.iter().copied(), x) as u128, y);
        }
    }
    #[test]
    fn stream_edges() {
        let p = Plan {
            paths: 3,
            birth: 1,
            descent: 2,
        };
        let v: Vec<_> = (1..=p.words() as u64).flat_map(u64::to_le_bytes).collect();
        assert!(Tape::read(p, &v[1..]).is_err());
        let t = Tape::read(p, &v[..]).unwrap();
        assert_eq!(t.birth().trial(), Some([1, 2, 3]));
        let mut x = t.at(2, 1);
        assert_eq!(x.trial(), Some([95, 116, 137]));
        assert_eq!(x.trial(), None);
        assert!(x.exhausted);
    }
}
