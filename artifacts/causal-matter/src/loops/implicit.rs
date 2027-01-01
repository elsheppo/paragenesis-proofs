//! Globally supported implicit transport. The measured variables are
//! conserved integer transfers, *not* exact internal real concentrations.
//! See IMPLICIT.md, including positivity and the adaptive margin argument.
use super::{film, Cell, Coins, Patch, Plan, Point, Tape};
use std::io::{self, Read};
pub mod oracle;
pub mod quenched;
pub const Q: i64 = 1 << 48;
pub const MAX: usize = 8;

#[derive(Clone, Copy, Debug)]
pub struct Law {
    pub dim: usize,
    pub n: usize,
    pub epochs: usize,
    /// Conductance 1/z per live face, scaled by the fixed mobility in quenched mode.
    pub z: i64,
    pub depth: usize,
    pub reads: usize,
}
impl Law {
    pub fn validate(self) {
        assert!((2..=3).contains(&self.dim) && (4..=1_000_000).contains(&self.n));
        assert!(self.volume() <= 1 << 44 && (1..=MAX).contains(&self.epochs));
        assert!((1..=(6 * self.dim) as i64).contains(&self.z) && (1..=1024).contains(&self.depth));
        assert!((1..=1usize << 44).contains(&self.reads));
        assert!(
            self.width().pow(self.dim as u32) <= u32::MAX as usize,
            "window exceeds local index range"
        );
    }
    pub fn volume(self) -> usize {
        self.n.pow(self.dim as u32)
    }
    pub fn port(self) -> Point {
        [
            self.n / 2,
            self.n / 2,
            if self.dim == 3 { self.n / 2 } else { 0 },
        ]
    }
    pub fn width(self) -> usize {
        (2 * self.depth * self.epochs + 1).min(self.n)
    }
    fn columns(self) -> usize {
        (12 + 120 * self.dim + self.dim * 48 * self.epochs).div_ceil(180)
    }
    pub fn plan(self) -> Plan {
        self.validate();
        let w = self.width();
        Plan {
            paths: (self.reads + 1).min(self.n.div_ceil(w).pow(self.dim as u32)),
            birth: 0,
            descent: w.pow(self.dim as u32) * self.columns(),
        }
    }
    /// Stochastic rounding only. For permanent mobilities see quenched_bound.
    pub fn bound(self) -> Bound {
        let plan = self.plan();
        let sites = self
            .volume()
            .min(plan.paths * self.width().pow(self.dim as u32));
        let d = self.dim as f64;
        let q = (2. * d) / (2. * d + self.z as f64);
        let max = 64. + (24. + 4. * d) * self.epochs as f64;
        let margin = (max * q.powi(self.depth as i32) + 2. / (Q as f64 * (1. - q))) / self.z as f64;
        let flux = (2. * margin + 2. / Q as f64) * sites as f64 * d * self.epochs as f64;
        let films = 2. * d * sites as f64 * film::bound(self.epochs);
        let seed = 4.34e-19 * (plan.words() + sites * 3 * self.columns()) as f64;
        Bound {
            sites,
            flux,
            films,
            seed,
            tv: (flux + films + seed).min(1.),
        }
    }
}
#[derive(Debug)]
pub struct Bound {
    pub sites: usize,
    pub flux: f64,
    pub films: f64,
    pub seed: f64,
    pub tv: f64,
}

#[derive(Clone, Copy)]
pub struct Input {
    pub load: u64,
    pub limit: u64,
    pub hold: [u16; 6],
    pub noise: [[i64; 3]; MAX],
}
impl Input {
    pub fn draw(s: Law, mut take: impl FnMut(u32) -> u64) -> Self {
        let mut g = Self {
            load: take(6),
            limit: 8 + take(6),
            hold: [0; 6],
            noise: [[0; 3]; MAX],
        };
        for h in &mut g.hold[..2 * s.dim] {
            *h = film::schedule(take(60), s.epochs);
        }
        for e in &mut g.noise[..s.epochs] {
            for v in &mut e[..s.dim] {
                *v = take(48) as i64;
            }
        }
        g
    }
}
pub struct Field {
    law: Law,
    tape: Tape,
}
impl Field {
    pub fn read(s: Law, r: impl Read) -> io::Result<Self> {
        Ok(Self {
            law: s,
            tape: Tape::read(s.plan(), r)?,
        })
    }
    pub fn stress(s: Law, key: u64) -> Self {
        Self {
            law: s,
            tape: Tape::stress(s.plan(), key),
        }
    }
    pub fn law(&self) -> Law {
        self.law
    }
    pub fn input(&self, x: Point) -> Input {
        let s = self.law;
        assert!(x[0] < s.n && x[1] < s.n && x[2] < if s.dim == 3 { s.n } else { 1 });
        let w = s.width();
        let mut label = 0;
        let mut offset = 0;
        for &a in x[..s.dim].iter().rev() {
            label = label * s.n.div_ceil(w) + a / w;
            offset = offset * w + a % w;
        }
        let mut coins = self.tape.at(1 + label as u64, s.columns() * offset);
        Input::draw(s, |k| coins.bits(k).unwrap())
    }
}

#[derive(Debug, Clone, Copy, Default, Eq, PartialEq)]
pub struct Pore {
    pub local: Cell,
    pub dissolved: u64,
}
impl Pore {
    pub fn balance(&self, supply: u64) -> bool {
        self.local.mass()
            + self.local.returned
            + self.dissolved
            + self.local.sent.iter().sum::<u64>()
            == 64 + supply + self.local.received.iter().sum::<u64>()
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Receipt {
    pub grant: u64,
    pub returned: u64,
    pub remaining: u64,
}
struct BoxSolve {
    s: Law,
    data: Vec<Input>,
    pores: Vec<Pore>,
    // Neighbor indices. Closed bonds and external faces are self loops.
    edges: Vec<[u32; 6]>,
    center: usize,
}
impl BoxSolve {
    fn new(f: &Field, x: Point) -> Self {
        let s = f.law;
        assert!(x[0] < s.n && x[1] < s.n && x[2] < if s.dim == 3 { s.n } else { 1 });
        let h = s.epochs * s.depth;
        let p = Patch {
            lo: x.map(|u| u.saturating_sub(h)),
            hi: std::array::from_fn(|i| {
                if i < s.dim {
                    (x[i] + h + 1).min(s.n)
                } else {
                    1
                }
            }),
        };
        assert!(p.size() <= u32::MAX as usize && p.has(x));
        let data: Vec<_> = p.points().map(|y| f.input(y)).collect();
        let pores = data
            .iter()
            .map(|a| Pore {
                dissolved: a.load,
                local: Cell {
                    precursor: 64 - a.load,
                    ..Cell::default()
                },
            })
            .collect();
        let stride = [
            1,
            p.hi[0] - p.lo[0],
            (p.hi[0] - p.lo[0]) * (p.hi[1] - p.lo[1]),
        ];
        let index = |a: Point| (0..3).map(|j| (a[j] - p.lo[j]) * stride[j]).sum::<usize>();
        let edges = p
            .points()
            .map(|a| {
                let i = index(a);
                let mut adj = [i as u32; 6];
                for j in 0..s.dim {
                    if a[j] + 1 < p.hi[j] {
                        adj[2 * j] = (i + stride[j]) as u32;
                    }
                    if a[j] > p.lo[j] {
                        adj[2 * j + 1] = (i - stride[j]) as u32;
                    }
                }
                adj
            })
            .collect();
        // Reserve a tag for the permanent outlet.
        let mut b = Self {
            s,
            data,
            pores,
            edges,
            center: index(x),
        };
        if p.has(s.port()) {
            b.data[index(s.port())].limit = 0;
        }
        b
    }
    fn uniform(&self, t: usize) -> Vec<[i64; 3]> {
        let d = self.s.dim * 2;
        let z = self.s.z;
        let count = self.pores.len();
        let source: Vec<_> = self
            .pores
            .iter()
            .map(|a| a.dissolved as i64 * z * Q)
            .collect();
        let mut u = vec![0i64; count];
        let mut next = vec![0i64; count];
        for _ in 0..self.s.depth {
            for i in 0..count {
                let mut a = source[i];
                for &j in &self.edges[i][..d] {
                    a += u[j as usize];
                }
                next[i] = a / (z + d as i64);
            }
            std::mem::swap(&mut u, &mut next);
        }
        let mut flux = vec![[0; 3]; count];
        for (i, row) in flux.iter_mut().enumerate() {
            for (k, v) in row[..self.s.dim].iter_mut().enumerate() {
                let j = self.edges[i][2 * k] as usize;
                *v = (u[i] - u[j] + z * self.data[i].noise[t - 1][k]).div_euclid(z * Q);
            }
        }
        flux
    }
    fn step(&mut self, t: usize, grant: u64, fixed: bool) {
        let d = self.s.dim * 2;
        let count = self.pores.len();
        for a in &mut self.pores {
            let mut load = grant;
            for h in &mut a.local.due[..d] {
                if usize::from(*h) == t {
                    load += 1;
                    *h = u8::MAX;
                }
            }
            if a.local.closed {
                a.local.trapped += load;
            } else {
                a.dissolved += load;
            }
        }
        let flux = if fixed {
            quenched::solve(self)
        } else {
            self.uniform(t)
        };
        // Accumulate *signed* corrections. An intermediate outgoing sum
        // may exceed the pre-step content. Only the simultaneous update is valid.
        let mut delta = vec![0i64; count];
        for (i, row) in flux.iter().enumerate() {
            for (k, &f) in row[..self.s.dim].iter().enumerate() {
                let j = self.edges[i][2 * k] as usize;
                if j == i {
                    continue;
                }
                if f == 0 {
                    continue;
                }
                let (a, b, face) = if f > 0 {
                    (i, j, 2 * k)
                } else {
                    (j, i, 2 * k + 1)
                };
                let v = f.unsigned_abs();
                self.pores[a].local.sent[face] += v;
                let r = &mut self.pores[b].local;
                r.received[face ^ 1] += v;
                delta[a] -= v as i64;
                delta[b] += v as i64;
                let date = &mut r.due[face ^ 1];
                if *date == 0 || *date == u8::MAX {
                    *date = t as u8
                        + 1
                        + ((self.data[b].hold[face ^ 1] as u32) >> t).trailing_ones() as u8;
                    delta[b] -= 1;
                }
            }
        }
        for (i, a) in self.pores.iter_mut().enumerate() {
            if a.local.closed {
                continue;
            }
            a.dissolved = a.dissolved.checked_add_signed(delta[i]).unwrap();
            assert!(a.dissolved > 0);
            if self.data[i].limit == 0 {
                a.local.returned += a.dissolved / 2;
                a.dissolved = a.dissolved.div_ceil(2);
            } else {
                let deposit = a.dissolved.div_ceil(3);
                a.local.solid += deposit;
                a.dissolved -= deposit;
                if a.local.solid >= self.data[i].limit {
                    a.local.trapped += a.dissolved;
                    a.dissolved = 0;
                    a.local.closed = true;
                    for k in 0..d {
                        let j = self.edges[i][k] as usize;
                        if j != i {
                            self.edges[j][k ^ 1] = j as u32;
                            self.edges[i][k] = i as u32;
                        }
                    }
                }
            }
        }
    }
}
pub struct World {
    f: Field,
    log: Vec<Receipt>,
    fixed: bool,
}
impl World {
    pub fn form(f: Field) -> Self {
        Self::build(f, false)
    }
    /// Static independent mobility on each undirected edge. Round the
    /// resulting transfer to the nearest integer with ties toward +infinity.
    pub fn form_quenched(f: Field) -> Self {
        assert!(f.law.epochs >= 2);
        Self::build(f, true)
    }
    fn build(f: Field, fixed: bool) -> Self {
        let s = f.law;
        let mut w = BoxSolve::new(&f, s.port());
        let m = s.volume() as u64;
        let base = 4 * s.dim as u64 + 2;
        let mut stock = (base * s.epochs as u64 + 10 * s.epochs.div_ceil(2) as u64) * m;
        let mut last = 0;
        let mut log = Vec::new();
        for t in 1..=s.epochs {
            let enough = stock >= (base * (s.epochs + 1 - t) as u64 + 10) * m;
            let grant = base + if last >= 20 && enough { 10 } else { 0 };
            let before = w.pores[w.center].local.returned;
            w.step(t, grant, fixed);
            last = w.pores[w.center].local.returned - before;
            stock += last;
            stock -= grant * m;
            log.push(Receipt {
                grant,
                returned: last,
                remaining: stock,
            });
        }
        Self { f, log, fixed }
    }
    pub fn ledger(&self) -> &[Receipt] {
        &self.log
    }
    pub fn history(&self, x: Point) -> Vec<Pore> {
        let mut w = BoxSolve::new(&self.f, x);
        let mut v = vec![w.pores[w.center]];
        for (t, r) in self.log.iter().enumerate() {
            w.step(t + 1, r.grant, self.fixed);
            v.push(w.pores[w.center]);
        }
        v
    }
}
