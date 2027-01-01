//! Conservative pulse transport on a reflecting square or cubic lattice.
//! See LOOPS.md. The search, every query and the two pumps access one world.
use crate::create::tape::{Coins, Plan, Tape};
use crate::network::exchange::residence::codec::{CURRENT, M};
use std::io::{self, Read};
pub mod film;
pub mod sections;
pub mod wash;

pub type Point = [usize; 3];
pub const MAX_T: usize = 16;
pub const MAX_H: usize = 120;
#[derive(Debug, Clone, Copy)]
pub struct Spec {
    pub dim: usize,
    /// Rechargeable film with a persistent phase, larger pump reserve.
    pub recurring: bool,
    pub n: usize,
    pub pulses: usize,
    /// Total movement budget across all pulses, including the first step of each.
    pub hops: usize,
    /// Independent capillary bonds at probability wide / 256.
    pub wide: u16,
    /// Detect the first contact with this shell, disabling the wash on overflow.
    /// Use n to run an uncapped wash (including the wired outer faces).
    pub shell: usize,
    /// Number of point histories. The two pump histories are additional.
    pub reads: usize,
}
impl Spec {
    pub fn validate(self) {
        assert!((2..=3).contains(&self.dim) && (4..=1_000_000).contains(&self.n));
        assert!(self.volume() <= 1_usize << 44);
        assert!((1..=MAX_T).contains(&self.pulses) && (self.pulses..=MAX_H).contains(&self.hops));
        assert!(
            self.wide <= 256
                && (1..=self.n).contains(&self.shell)
                && (1..=1usize << 44).contains(&self.reads)
        );
    }
    pub fn volume(self) -> usize {
        self.n.pow(self.dim as u32)
    }
    pub fn center(self) -> Point {
        [
            self.n / 2,
            self.n / 2,
            if self.dim == 3 { self.n / 2 } else { 0 },
        ]
    }
    pub fn ports(self) -> [Point; 2] {
        let mut a = self.center();
        a[0] = self.n / 4;
        let mut b = a;
        b[0] = self.n - 1 - a[0];
        [a, b]
    }
    pub fn contains(self, x: Point) -> bool {
        x[0] < self.n && x[1] < self.n && x[2] < if self.dim == 3 { self.n } else { 1 }
    }
    pub fn neighbor(self, mut x: Point, d: usize) -> Option<Point> {
        let axis = d / 2;
        if axis >= self.dim {
            return None;
        }
        if d & 1 == 0 {
            if x[axis] + 1 == self.n {
                return None;
            }
            x[axis] += 1;
        } else {
            x[axis] = x[axis].checked_sub(1)?;
        }
        Some(x)
    }
    fn width(self, h: usize) -> usize {
        let w = self.shell.max(h);
        self.n.min(2 * w + 1)
    }
    fn columns(self, h: usize) -> usize {
        (4 + 128 * self.dim + 3 * h).div_ceil(180)
    }
    /// For each residue, one point per query cone, one per pump, one per wash.
    pub fn plan(self, h: usize) -> Plan {
        self.validate();
        assert!((self.pulses..=self.hops).contains(&h));
        let w = self.width(h);
        Plan {
            paths: (self.reads + 3).min(self.n.div_ceil(w).pow(self.dim as u32)),
            birth: 0,
            descent: w.pow(self.dim as u32) * self.columns(h),
        }
    }
    fn address(self, h: usize, x: Point) -> (u64, usize) {
        let w = self.width(h);
        let b = self.n.div_ceil(w);
        let tile = (0..self.dim).rev().fold(0, |i, j| i * b + x[j] / w);
        let offset = (0..self.dim).rev().fold(0, |i, j| i * w + x[j] % w);
        (tile as u64 + 1, offset * self.columns(h))
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Clock {
    pub steps: [u8; MAX_T],
    pub total: usize,
    pub clipped: bool,
}
impl Clock {
    /// One global random pump clock. On overflow, one step in each pulse.
    pub fn decode(s: Spec, mut bits: u128) -> Self {
        s.validate();
        let mut steps = [0; MAX_T];
        let mut total = 0;
        for k in steps.iter_mut().take(s.pulses) {
            loop {
                if total == s.hops {
                    steps[..s.pulses].fill(1);
                    return Self {
                        steps,
                        total: s.pulses,
                        clipped: true,
                    };
                }
                total += 1;
                *k += 1;
                let stop = bits & 1 == 0;
                bits >>= 1;
                if stop {
                    break;
                }
            }
        }
        Self {
            steps,
            total,
            clipped: false,
        }
    }
}
/// Rounded normalized common-mode diffusion impulse. All residual mass at lag 19.
pub fn delay(word: u64) -> u8 {
    debug_assert!(word < 1 << 60);
    let q = word as i128 * CURRENT;
    let mut sum = 0;
    for (i, &v) in M.iter().enumerate() {
        sum += v;
        if q < sum << 60 {
            return (i + 1) as u8;
        }
    }
    19
}
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Site {
    pub threshold: u8,
    pub wide: [bool; 3],
    pub delay: [u8; 6],
    pub hold: [u16; 6],
    pub arrows: [u8; MAX_H],
}
impl Site {
    pub fn draw(s: Spec, h: usize, mut word: impl FnMut(u32) -> u64) -> Self {
        let mut a = Self {
            threshold: 3 + word(4) as u8,
            wide: [false; 3],
            delay: [0; 6],
            hold: [0; 6],
            arrows: [0; MAX_H],
        };
        for j in 0..s.dim {
            a.wide[j] = word(8) < s.wide as u64;
            for i in 2 * j..2 * j + 2 {
                if s.recurring {
                    a.hold[i] = film::schedule(word(60), s.pulses);
                } else {
                    a.delay[i] = delay(word(60));
                }
            }
        }
        for d in &mut a.arrows[..h] {
            *d = word(3) as u8 % if s.dim == 2 { 4 } else { 8 };
        }
        a
    }
}
pub struct Field {
    spec: Spec,
    clock: Clock,
    tape: Tape,
    layout: sections::Layout,
}
impl Field {
    pub fn spec(&self) -> Spec {
        self.spec
    }
    pub fn clock(&self) -> Clock {
        self.clock
    }
    pub fn read(s: Spec, mut source: impl Read) -> io::Result<Self> {
        let mut head = [0; 16];
        source.read_exact(&mut head)?;
        let clock = Clock::decode(s, u128::from_le_bytes(head));
        Ok(Self {
            spec: s,
            clock,
            tape: Tape::read(s.plan(clock.total), source)?,
            layout: sections::Layout::Point,
        })
    }
    /// For reproducible diagnostics only. The statistical theorem uses read.
    pub fn stress(s: Spec, key: u64) -> Self {
        use crate::create::tape::TestCoins;
        let mut r = TestCoins(key);
        let clock = Clock::decode(s, r.word() as u128 | (r.word() as u128) << 64);
        Self {
            spec: s,
            clock,
            tape: Tape::stress(s.plan(clock.total), r.word()),
            layout: sections::Layout::Point,
        }
    }
    pub fn site(&self, x: Point) -> Site {
        assert!(self.spec.contains(x));
        if self.layout == sections::Layout::Lines {
            return self.section_site(x);
        }
        let (id, c) = self.spec.address(self.clock.total, x);
        let mut rng = self.tape.at(id, c);
        let a = Site::draw(self.spec, self.clock.total, |n| rng.bits(n).unwrap());
        debug_assert!(rng.column() <= c + self.spec.columns(self.clock.total));
        a
    }
    pub fn bytes(&self) -> usize {
        16 + self.tape.plan().bytes()
    }
}

mod pulse;
pub use pulse::{Balance, Cell, Epoch, Ledger, Patch, World};
pub mod reference;

#[derive(Default, Debug)]
pub struct Estimate {
    pub max_bytes: usize,
    pub clock: f64,
    pub pressure: f64,
    pub field: f64,
    pub tv: f64,
}

impl Spec {
    /// Numerical evaluation of the analytic envelope in LOOPS.md. Charges
    /// the largest plan over *all* attainable clock lengths and all contacts.
    pub fn estimate(self, planes: bool) -> Estimate {
        self.validate();
        let mut out = Estimate::default();
        let mut coeff = 1.;
        for j in 0..self.pulses {
            out.clock += coeff;
            coeff *= (self.hops - j) as f64 / (j + 1) as f64;
        }
        out.clock *= 2f64.powi(-(self.hops as i32));
        if self.shell <= self.n / 2 {
            let q = f64::from(self.wide) / 256.;
            let radius = self.shell.min((self.n - 1) / 2);
            out.pressure = (2.
                * self.dim as f64
                * q
                * ((2 * self.dim - 1) as f64 * q).powi(radius as i32 - 1))
            .min(1.);
        }
        let face = if self.recurring {
            film::bound(self.pulses)
        } else {
            1.10e-16
        };
        let d = self.dim;
        let m = self.volume();
        for h in self.pulses..=self.hops {
            let plan = if planes {
                self.plane_plan(h)
            } else {
                self.plan(h)
            };
            let cube = (2 * h + 1).min(self.n).pow(d as u32);
            let footprint = if planes {
                (d * (2 * h + 1) + 1) * (m / self.n)
            } else {
                cube
            };
            let used = m.min(2 * cube + self.reads.saturating_mul(footprint).min(m));
            let all = m.min(used + (2 * self.shell + 1).min(self.n).pow(d as u32));
            let words = plan.words();
            let outputs = 3 * self.columns(h) * all;
            let risk = 4.34e-19 * (words + outputs) as f64 + (2 * d * used) as f64 * face;
            out.field = out.field.max(risk);
            out.max_bytes = out.max_bytes.max(16 + plan.bytes());
        }
        out.tv = 1f64.min(out.clock + out.pressure + out.field);
        out
    }
}
pub mod implicit;
pub mod length;
