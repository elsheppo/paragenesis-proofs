//! Fresh contact model. The stochastic boundary law is only available
//! through samples. Supplying its probability bypasses the contact bound.
//! No pre-existing realization is queried. See FEEDBACK.md.
use super::counts::{bin, urn};
use super::tape::{Plan, Tape};
use super::{Sections, Spec, World};

const UNIT: u128 = 1 << 104;
const HALF: u128 = 1 << 52;
pub const DEN: u64 = 1 << 60;
fn product(x: u128, y: u128) -> u128 {
    let (a, b, c, d) = (x / HALF, x % HALF, y / HALF, y % HALF);
    a * c + (a * d + b * c + b * d / HALF) / HALF
}
#[derive(Clone, Copy, Debug)]
pub struct Preparation {
    pub spec: Spec,
    /// lambda = 2^-dilution
    pub dilution: u32,
    /// Number of majority-of-three turnovers.
    pub turns: u32,
}
impl Preparation {
    fn validate(self) {
        let m = self.spec.sites;
        self.spec.levels();
        assert!(m.is_power_of_two() && m >= 4096 && m.ilog2().is_multiple_of(2));
        assert!(self.dilution <= m.ilog2() / 2 && self.turns <= 40);
    }
    /// Round q to the nearest multiple of 2^-60 after 104-bit iterations.
    pub fn wet_numerator(self, marked: u64) -> u64 {
        self.validate();
        let n = self.spec.sites;
        assert!(marked <= n);
        let mut u = (marked as u128) << (104 - n.ilog2());
        for _ in 0..self.turns {
            u = product(product(u, u), 3 * UNIT - 2 * u);
            assert!(u <= UNIT);
        }
        let centered = UNIT / 2 - ((UNIT / 2) >> self.dilution) + (u >> self.dilution);
        ((centered + (1 << 43)) >> 44) as u64
    }
    /// B private catalyst labels plus the public transport reads. The
    /// tolerance for replacing the unknown rate is 2^-accuracy.
    pub fn contacts(self, labels: usize, accuracy: u32) -> u64 {
        self.validate();
        assert!(accuracy <= 32 && (1..=65536).contains(&labels));
        let m = self.spec.sites;
        let a = (3u128.pow(self.turns) << (m.ilog2() / 2 - self.dilution))
            .div_ceil(1u128 << self.turns);
        let b = labels.isqrt();
        let ceil = b + usize::from(b * b != labels);
        let r = ((2 * a + 3 * ceil as u128) << accuracy).div_ceil(2);
        if r >= 1u128 << (m.ilog2() / 2) {
            m
        } else {
            ((r * r) as u64).next_multiple_of(8).min(m)
        }
    }
    pub fn mark_plan(self, labels: usize) -> Plan {
        self.validate();
        assert!((1..=65536).contains(&labels));
        let d = self.spec.levels();
        Plan {
            paths: labels,
            birth: Plan::packed_columns(1, 1),
            descent: Plan::packed_columns(d, d),
        }
    }
    /// Includes the hydrating binomial's rounding term for t<=40.
    pub fn numerical_tv(self, paths: usize, labels: usize) -> f64 {
        self.spec.packed_error_budget(paths) + self.chemistry_tv(labels)
    }
    pub fn sections_tv(self, sections: &Sections, labels: usize) -> f64 {
        assert_eq!(self.spec, sections.spec);
        sections.error_budget() + self.chemistry_tv(labels)
    }
    fn chemistry_tv(self, labels: usize) -> f64 {
        let plan = self.mark_plan(labels);
        let draws = 1 + self.spec.levels() * labels;
        // Coupling m Bernoulli gates by common uniforms, uniform even at 0/1.
        let rounding = if self.dilution == 0 {
            self.spec.sites as f64 * 4.34e-19
        } else {
            (self.spec.sites as f64).sqrt() * 8.68e-19
        };
        let mark_tv = 8.68e-19 * plan.words() as f64
            + 2.0e-32 * (self.spec.sites + 1) as f64
            + 4.01e-15 * draws as f64;
        mark_tv + rounding
    }
    /// Supply independent private tapes already in packed mode.
    pub fn form(
        self,
        accuracy: u32,
        mut contact: impl FnMut() -> bool,
        marks: Tape,
        transport: Tape,
    ) -> Reactor {
        let n = self.contacts(marks.plan().paths, accuracy);
        let k = (0..n).filter(|_| contact()).count() as u64;
        self.resume(accuracy, k, marks, transport)
    }
    /// Replay a stochastic birth from the realized contact sum. The sum
    /// is private. This method must not call the contact apparatus.
    pub fn resume(self, accuracy: u32, k: u64, marks: Tape, transport: Tape) -> Reactor {
        let n = self.contacts(marks.plan().paths, accuracy);
        assert!(k <= n);
        if n == self.spec.sites {
            self.finish(k, marks, transport, false)
        } else {
            self.rate(k.clamp(n / 8, 7 * n / 8), n, marks, transport)
        }
    }
    /// Numerical-rate counterexample. No reservoir contact calls.
    pub fn rate(self, yes: u64, total: u64, marks: Tape, transport: Tape) -> Reactor {
        self.validate();
        let mut stream = marks.birth();
        let k = bin(&mut stream, self.spec.sites, yes, total);
        let capped = stream.exhausted;
        self.finish(k, marks, transport, capped)
    }
    fn finish(self, marked: u64, marks: Tape, transport: Tape, capped: bool) -> Reactor {
        let p = self.mark_plan(marks.plan().paths);
        assert!(marks.packed() && transport.packed());
        assert!(marks.sections().is_none());
        assert_eq!(
            (marks.plan().birth, marks.plan().descent),
            (p.birth, p.descent)
        );
        let world = World::hydrate(self.spec, transport, self.wet_numerator(marked), DEN);
        Reactor {
            world,
            marked,
            marks,
            capped,
        }
    }
}
pub struct Reactor {
    pub world: World,
    marked: u64,
    marks: Tape,
    capped: bool,
}
impl Reactor {
    /// Labels have canonical leaf numbers in tree order. The aggregate
    /// count of *marks* is private. All geological histories remain public.
    pub fn mark(&self, j: u64) -> bool {
        self.mark_checked(j).0
    }
    /// Second field is a private diagnostic, excluded from the policy.
    pub fn mark_checked(&self, mut j: u64) -> (bool, bool) {
        let mut capped = self.capped;
        let mut size = self.world.spec().sites;
        assert!(j < size);
        let mut ones = self.marked;
        let (mut h, mut start) = (1, 0);
        while size > 1 {
            let mut stream = self.marks.at(h, start);
            let left = urn(&mut stream, size, ones, size / 2);
            capped |= stream.exhausted;
            start = stream.column();
            size /= 2;
            h *= 2;
            if j < size {
                ones = left;
            } else {
                ones -= left;
                j -= size;
                h += 1;
            }
        }
        (ones == 1, capped)
    }
}
