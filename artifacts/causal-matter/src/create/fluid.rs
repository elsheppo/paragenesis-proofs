//! Finite packet transport. A physical layer has either one inlet per
//! evolving site or two ordered inlets at a common parent throat.
use super::counts::{bin, urn, MAX};
use super::tape::{Coins, Plan, Tape};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Geometry {
    Parallel,
    Spatial { axes: usize },
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Spec {
    pub sites: u64,
    /// Steps at the original resolution, before any spatial aggregation.
    pub pulses: usize,
    pub geometry: Geometry,
    /// Chemistry after the graph is latched. No new mineral supply.
    pub after: usize,
}
impl Spec {
    pub fn levels(self) -> usize {
        assert!(
            (1..=MAX).contains(&self.sites)
                && (1..=128).contains(&self.pulses)
                && self.after <= 128
        );
        if let Geometry::Spatial { axes } = self.geometry {
            assert!((2..=3).contains(&axes) && self.sites.is_power_of_two());
        }
        self.sites.next_power_of_two().ilog2() as usize
    }
    pub fn joins(self) -> usize {
        if matches!(self.geometry, Geometry::Parallel) {
            0
        } else {
            self.levels()
        }
    }
    pub fn steps(self) -> usize {
        self.pulses + self.joins()
    }
    /// Conservative maximum numbers of nontrivial scalar draws.
    pub fn draws(self) -> (usize, usize) {
        let d = self.levels();
        let h = self.joins();
        // A, B use <=3 chunks each. Unary has 2 active types, binary 8.
        // Pairing needs <=2 draws for left and <=4 for its right matches.
        let birth = 1 + 12 * self.pulses + 36 * h + 6 * self.after;
        let path = if h == 0 {
            d * (2 + 6 * self.pulses)
        } else {
            d * 6 * self.pulses + 15 * d * d.saturating_sub(1)
        };
        (birth, path)
    }
    pub fn plan(self, paths: usize) -> Plan {
        assert!((1..=65536).contains(&paths));
        let (birth, descent) = self.draws();
        Plan {
            paths,
            birth: Plan::trials(birth),
            descent: Plan::trials(descent),
        }
    }
    pub fn packed_plan(self, paths: usize) -> Plan {
        assert!((1..=65536).contains(&paths));
        let (birth, descent) = self.draws();
        Plan {
            paths,
            birth: Plan::packed_columns(birth, 1),
            descent: Plan::packed_columns(descent, self.levels()),
        }
    }
    pub fn packed_error_budget(self, paths: usize) -> f64 {
        let (n, t) = self.draws();
        let p = self.packed_plan(paths);
        4.34e-19 * 2.0 * p.words() as f64
            + 2.0e-32 * (self.sites + 1) as f64
            + 4.01e-15 * (n + paths * t) as f64
    }
    /// Rounded upward with slack. The theorem requires independent seed bytes.
    pub fn error_budget(self, paths: usize) -> f64 {
        let (n, t) = self.draws();
        let words = self.plan(paths).words();
        4.34e-19 * words as f64
            + 2.0e-32 * (self.sites + 1) as f64
            + 4.01e-15 * (n + paths * t) as f64
    }
}

/// Closed, open with one packet, or open with two. Slots are counts.
pub type State = [u64; 3];
pub fn mass(c: State) -> u64 {
    c[1] + 2 * c[2]
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Event {
    pub left: usize,
    pub right: usize,
    pub grant: usize,
    pub plug: bool,
}
impl Event {
    pub fn code(self) -> usize {
        ((self.left * 3 + self.right) * 2 + self.grant) * 2 + self.plug as usize
    }
    pub fn decode(i: usize) -> Self {
        Self {
            left: i / 12,
            right: i / 4 % 3,
            grant: i / 2 % 2,
            plug: i % 2 == 1,
        }
    }
    pub fn active(self) -> bool {
        self.left + self.right != 0
    }
    pub fn output(self) -> usize {
        if self.plug || !self.active() {
            0
        } else {
            1 + self.grant
        }
    }
    pub fn seal_numerator(self, rich: bool) -> u64 {
        (5 + self.left
            + self.right
            + 2 * self.grant
            + usize::from(self.left == 0 && self.right > 0)
            + usize::from(self.left > 0 && self.right > 0)
            + usize::from(rich)) as u64
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Batch {
    pub inlets: State,
    pub outlets: State,
    pub granted: u64,
    pub solid: u64,
    pub trapped: u64,
    pub discharged: u64,
    pub applicants: u64,
    /// Merges where a still-live sibling bypasses an already closed branch.
    pub bypass: u64,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Layer {
    pub join: bool,
    pub counts: [u64; 36],
}
impl Layer {
    pub fn new(join: bool) -> Self {
        Self {
            join,
            counts: [0; 36],
        }
    }
    pub fn events(&self) -> impl Iterator<Item = (Event, u64)> + '_ {
        self.counts
            .iter()
            .enumerate()
            .filter(|&(_, &n)| n > 0)
            .map(|(i, &n)| (Event::decode(i), n))
    }
    pub fn receipt(&self) -> Batch {
        let mut s = Batch::default();
        for (e, n) in self.events() {
            assert!(self.join || e.right == 0);
            s.inlets[e.left] += n;
            if self.join {
                s.inlets[e.right] += n;
            }
            s.outlets[e.output()] += n;
            if e.active() {
                s.applicants += n;
                s.granted += n * e.grant as u64;
                if self.join && (e.left == 0 || e.right == 0) {
                    s.bypass += n;
                }
                let previous = (e.left + e.right) as u64;
                if e.plug {
                    s.solid += n;
                    s.trapped += (previous + e.grant as u64 - 1) * n;
                } else {
                    s.discharged += (previous - 1) * n;
                }
            } else {
                assert!(!e.plug && e.grant == 0);
            }
        }
        assert_eq!(
            mass(s.inlets) + s.granted,
            mass(s.outlets) + s.solid + s.trapped + s.discharged
        );
        s
    }
    pub fn add(&mut self, other: &Self) {
        assert_eq!(self.join, other.join);
        for (v, w) in self.counts.iter_mut().zip(other.counts) {
            *v += w;
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Reservoirs {
    pub a: u64,
    pub b: u64,
    pub a_solid: u64,
    pub b_solid: u64,
    pub plugs: u64,
    pub trapped: u64,
    pub mobile: u64,
    pub open: u64,
}
impl Reservoirs {
    pub fn mass(self) -> u64 {
        self.a + self.b + self.a_solid + self.b_solid + self.plugs + self.trapped + self.mobile
    }
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Region {
    pub initial: State,
    pub layers: Vec<Layer>,
}
impl Region {
    pub fn len(&self) -> u64 {
        self.initial.iter().sum()
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    pub fn end(&self) -> State {
        self.layers
            .last()
            .map_or(self.initial, |f| f.receipt().outlets)
    }
    pub fn validate(&self) -> State {
        let mut c = self.initial;
        for layer in &self.layers {
            let r = layer.receipt();
            assert_eq!(c, r.inlets);
            c = r.outlets;
        }
        c
    }
    pub fn open_at(&self, t: usize) -> u64 {
        let [_, a, b] = if t == 0 {
            self.initial
        } else {
            self.layers[t - 1].receipt().outlets
        };
        a + b
    }
}
/// Sample per-color allocations without replacement. Works also on empty pools.
pub(super) fn partition(c: State, k: u64, r: &mut impl Coins) -> State {
    let a = urn(r, c[0] + c[1] + c[2], c[0], k);
    let b = urn(r, c[1] + c[2], c[1], k - a);
    [a, b, k - a - b]
}
pub(super) fn subtract(a: State, b: State) -> State {
    std::array::from_fn(|i| a[i] - b[i])
}
fn pairs(c: State, join: bool, r: &mut impl Coins) -> [State; 3] {
    if !join {
        return c.map(|n| [n, 0, 0]);
    }
    let n = c.iter().sum::<u64>();
    assert_eq!(n % 2, 0);
    let left = partition(c, n / 2, r);
    let mut pool = subtract(c, left);
    std::array::from_fn(|i| {
        let row = if i == 2 {
            pool
        } else {
            partition(pool, left[i], r)
        };
        pool = subtract(pool, row);
        row
    })
}
fn packets(r: &mut impl Coins, mut n: u64, num: u64, den: u64) -> u64 {
    let mut s = 0;
    while n > 0 {
        let m = n.min(MAX);
        s += bin(r, m, num, den);
        n -= m;
    }
    s
}
fn advance(c: State, join: bool, mut bath: Reservoirs, r: &mut impl Coins) -> (Layer, Reservoirs) {
    let mut layer = Layer::new(join);
    let pairs = pairs(c, join, r);
    layer.counts[0] = pairs[0][0];
    let mut d = c.iter().sum::<u64>() / (if join { 2 } else { 1 }) - pairs[0][0];
    let rich = bath.b * 4 >= d;
    let mut g = if d == 0 {
        0
    } else {
        packets(r, bath.a, d, 2 * bath.a + d).min(d)
    };
    for (l, row) in pairs.iter().enumerate() {
        for (j, &size) in row.iter().enumerate() {
            if l + j == 0 || size == 0 {
                continue;
            }
            let fed = urn(r, d, g, size);
            g -= fed;
            d -= size;
            for (grant, n) in [size - fed, fed].into_iter().enumerate() {
                if n == 0 {
                    continue;
                }
                let e = Event {
                    left: l,
                    right: j,
                    grant,
                    plug: false,
                };
                let k = bin(r, n, e.seal_numerator(rich), 16);
                layer.counts[e.code()] = n - k;
                layer.counts[e.code() + 1] = k;
            }
        }
    }
    assert_eq!((d, g), (0, 0));
    let x = layer.receipt();
    bath.a -= x.granted;
    bath.b += x.discharged;
    bath.plugs += x.solid;
    bath.trapped += x.trapped;
    bath.mobile = mass(x.outlets);
    bath.open = x.outlets[1] + x.outlets[2];
    deposit(&mut bath, r, false);
    (layer, bath)
}
fn deposit(b: &mut Reservoirs, r: &mut impl Coins, latched: bool) {
    if latched {
        let a = packets(r, b.a, 1, 4);
        b.a -= a;
        b.a_solid += a;
    }
    let x = packets(r, b.b, 1, 2);
    b.b -= x;
    b.b_solid += x;
}

pub struct World {
    pub(super) spec: Spec,
    pub(super) region: Region,
    pub(super) history: Vec<Reservoirs>,
    pub(super) tape: Tape,
    pub birth_trials: usize,
    pub capped: bool,
}
impl World {
    pub fn create(spec: Spec, tape: Tape) -> Self {
        Self::hydrate(spec, tape, 1, 2)
    }
    /// Any spatially homogeneous probability, including the output of
    /// the finite catalytic preparation. Each site still gets one packet.
    pub fn hydrate(spec: Spec, tape: Tape, yes: u64, total: u64) -> Self {
        if let Some(s) = tape.sections() {
            assert_eq!(spec, s.spec);
        }
        let p = tape.plan();
        let want = if tape.packed() {
            spec.packed_plan(p.paths)
        } else {
            spec.plan(p.paths)
        };
        assert!(p.birth >= want.birth && p.descent >= want.descent);
        let mut r = tape.birth();
        let m = spec.sites;
        let wet = bin(&mut r, m, yes, total);
        let mut c = [0, m - wet, wet];
        let mut bath = Reservoirs {
            a: 2 * m - wet,
            mobile: m + wet,
            open: m,
            ..Reservoirs::default()
        };
        let mut history = vec![bath];
        let mut region = Region {
            initial: c,
            layers: Vec::with_capacity(spec.steps()),
        };
        for i in 0..spec.steps() {
            let (f, b) = advance(c, i >= spec.pulses, bath, &mut r);
            bath = b;
            c = f.receipt().outlets;
            assert_eq!(bath.mass(), 3 * m);
            region.layers.push(f);
            history.push(bath);
        }
        for _ in 0..spec.after {
            deposit(&mut bath, &mut r, true);
            assert_eq!(bath.mass(), 3 * m);
            history.push(bath);
        }
        let (birth_trials, capped) = (r.column(), r.exhausted);
        Self {
            spec,
            region,
            history,
            tape,
            birth_trials,
            capped,
        }
    }
    pub fn spec(&self) -> Spec {
        self.spec
    }
    pub fn global(&self) -> &Region {
        &self.region
    }
    pub fn history(&self) -> &[Reservoirs] {
        &self.history
    }
    pub fn ledger_bytes(&self) -> usize {
        std::mem::size_of::<Self>()
            + self.region.layers.capacity() * std::mem::size_of::<Layer>()
            + self.history.capacity() * std::mem::size_of::<Reservoirs>()
    }
}
