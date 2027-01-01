use super::{wash::Wash, Field, Point, Site, Spec};

/// At the end of an epoch. Slot 2j is the +j face. Incoming material
/// belongs to the recipient immediately, even when held in the wall film.
#[derive(Debug, Clone, Copy, Default, Eq, PartialEq)]
pub struct Cell {
    pub solid: u64,
    pub trapped: u64,
    pub precursor: u64,
    pub closed: bool,
    /// 0 = unfilled, positive = due epoch, u8::MAX = already released.
    pub due: [u8; 6],
    pub sent: [u64; 6],
    pub received: [u64; 6],
    pub returned: u64,
}
impl Cell {
    pub fn held(&self) -> u64 {
        self.due.iter().filter(|&&v| v != 0 && v != u8::MAX).count() as u64
    }
    pub fn mass(&self) -> u64 {
        self.solid + self.trapped + self.precursor + self.held()
    }
    pub fn inward(&self, d: usize) -> i64 {
        self.received[d] as i64 - self.sent[d] as i64
    }
    pub fn balance(&self, delivered: u64) -> bool {
        (self.mass() + self.returned + self.sent.iter().sum::<u64>())
            == 1 + delivered + self.received.iter().sum::<u64>()
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct Epoch {
    pub grant: u64,
    pub received: [u64; 2],
    pub stock: u64,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Ledger {
    pub wash: Wash,
    pub initial: u64,
    pub epochs: Vec<Epoch>,
}
impl Ledger {
    pub fn supplied(&self, t: usize) -> u64 {
        self.epochs[..t].iter().map(|e| e.grant).sum()
    }
}

/// Half-open rectangular region.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Patch {
    pub lo: Point,
    pub hi: Point,
}
impl Patch {
    pub fn point(x: Point) -> Self {
        Self {
            lo: x,
            hi: x.map(|u| u + 1),
        }
    }
    pub fn size(self) -> usize {
        (0..3).map(|j| self.hi[j] - self.lo[j]).product()
    }
    pub fn has(self, x: Point) -> bool {
        (0..3).all(|j| x[j] >= self.lo[j] && x[j] < self.hi[j])
    }
    pub fn validate(self, s: Spec) {
        assert!(
            s.contains(self.lo)
                && (0..3)
                    .all(|j| self.hi[j] > self.lo[j]
                        && self.hi[j] <= if j < s.dim { s.n } else { 1 })
        );
    }
    fn pad(self, s: Spec, h: usize) -> Self {
        self.validate(s);
        Self {
            lo: self.lo.map(|x| x.saturating_sub(h)),
            hi: std::array::from_fn(|j| {
                if j < s.dim {
                    s.n.min(self.hi[j] + h)
                } else {
                    1
                }
            }),
        }
    }
    pub fn points(self) -> impl Iterator<Item = Point> {
        let [a, b, c] = self.lo;
        let [x, y, z] = self.hi;
        (c..z).flat_map(move |k| (b..y).flat_map(move |j| (a..x).map(move |i| [i, j, k])))
    }
    fn stride(self) -> Point {
        let a = self.hi[0] - self.lo[0];
        [1, a, a * (self.hi[1] - self.lo[1])]
    }
    fn index(self, x: Point) -> usize {
        debug_assert!(self.has(x));
        let stride = self.stride();
        (0..3).map(|j| (x[j] - self.lo[j]) * stride[j]).sum()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Balance {
    pub initial_and_input: u64,
    pub through: [i64; 6],
    pub returned: u64,
    pub retained: u64,
}

struct Node {
    state: Cell,
    site: Site,
    port: bool,
    margin: u8,
    moving: u64,
    next: u64,
}
struct Window {
    bounds: Patch,
    nodes: Vec<Node>,
    step: usize,
    dim: usize,
}
impl Window {
    fn new(f: &Field, wash: &Wash, patch: Patch) -> Self {
        let s = f.spec;
        let bounds = patch.pad(s, f.clock.total);
        let nodes = bounds
            .points()
            .map(|x| {
                let mut state = Cell::default();
                match wash.marked.get(&x) {
                    Some(true) => state.solid = 1,
                    Some(false) => state.trapped = 1,
                    None => state.precursor = 1,
                }
                let mut margin = 0;
                for (j, &u) in x.iter().enumerate().take(s.dim) {
                    margin |= u8::from(u + 1 == bounds.hi[j]) << (j * 2);
                    margin |= u8::from(u == bounds.lo[j]) << (j * 2 + 1);
                }
                Node {
                    state,
                    site: f.site(x),
                    port: s.ports().contains(&x),
                    margin,
                    moving: 0,
                    next: 0,
                }
            })
            .collect();
        Self {
            bounds,
            nodes,
            step: 0,
            dim: s.dim,
        }
    }
    fn get(&self, x: Point) -> Cell {
        self.nodes[self.bounds.index(x)].state
    }
    fn advance(&mut self, epoch: usize, hops: u8, grant: u64) {
        let stride = self.bounds.stride();
        for a in &mut self.nodes {
            let mut mass = grant;
            for due in &mut a.state.due[..2 * self.dim] {
                if *due == epoch as u8 {
                    *due = u8::MAX;
                    mass += 1;
                }
            }
            if a.state.closed {
                a.state.trapped += mass;
            } else {
                a.moving = mass;
            }
        }
        for _ in 0..hops {
            for i in 0..self.nodes.len() {
                let a = &mut self.nodes[i];
                let mut flow = a.moving;
                if flow == 0 {
                    continue;
                }
                let d = a.site.arrows[self.step] as usize;
                if d >= 2 * self.dim || a.margin & (1 << d) != 0 {
                    a.next += flow;
                    continue;
                }
                let j = if d & 1 == 0 {
                    i + stride[d / 2]
                } else {
                    i - stride[d / 2]
                };
                if self.nodes[j].state.closed {
                    self.nodes[i].next += flow;
                    continue;
                }
                self.nodes[i].state.sent[d] += flow;
                let b = &mut self.nodes[j];
                b.state.received[d ^ 1] += flow;
                let slot = &mut b.state.due[d ^ 1];
                let lag = b.site.delay[d ^ 1];
                if *slot == 0 || (lag == 0 && *slot == u8::MAX) {
                    *slot = if lag == 0 {
                        epoch as u8
                            + 1
                            + ((b.site.hold[d ^ 1] as u32) >> epoch).trailing_ones() as u8
                    } else {
                        epoch as u8 + lag
                    };
                    flow -= 1;
                }
                b.next += flow;
            }
            for a in &mut self.nodes {
                a.moving = std::mem::take(&mut a.next);
            }
            self.step += 1;
        }
        for a in &mut self.nodes {
            let v = std::mem::take(&mut a.moving);
            if a.port {
                a.state.returned += v;
            } else {
                a.state.solid += v;
                let limit = a.site.threshold + a.site.wide.iter().filter(|&&x| x).count() as u8;
                a.state.closed |= a.state.solid >= limit as u64;
            }
        }
    }
}

pub struct World {
    field: Field,
    ledger: Ledger,
}
impl World {
    /// Birth requires a replayable prefix of contacts. With a known fair
    /// reagent, pass one independent fresh bit per contacted site.
    pub fn form(field: Field, contact: impl FnMut() -> bool) -> Self {
        let s = field.spec;
        let wash = Wash::grow(s, |x, j| field.site(x).wide[j], contact);
        let ports = s.ports();
        let mut windows = ports.map(|x| Window::new(&field, &wash, Patch::point(x)));
        let m = s.volume() as u64;
        let initial = (2 * s.pulses as u64
            + if s.recurring {
                s.pulses.div_ceil(2) as u64
            } else {
                1
            })
            * m
            - 1;
        let mut stock = initial;
        let mut epochs = Vec::new();
        let mut previous = 0;
        for i in 0..s.pulses {
            let need = if wash.high() { 2 } else { 5 };
            let reserve = 2 * (s.pulses - i) as u64 * m;
            let grant = 2 + u64::from(previous >= need && stock >= reserve + m);
            stock -= grant * m;
            let received = std::array::from_fn(|j| {
                let w = &mut windows[j];
                let old = w.get(ports[j]).returned;
                w.advance(i + 1, field.clock.steps[i], grant);
                w.get(ports[j]).returned - old
            });
            previous = received.iter().sum();
            stock += previous;
            epochs.push(Epoch {
                grant,
                received,
                stock,
            });
        }
        Self {
            field,
            ledger: Ledger {
                wash,
                initial,
                epochs,
            },
        }
    }
    pub fn field(&self) -> &Field {
        &self.field
    }
    pub fn ledger(&self) -> &Ledger {
        &self.ledger
    }
    pub fn point(&self, x: Point, t: usize) -> Cell {
        self.region(Patch::point(x), t)[0]
    }
    /// Replays on one halo around the union. Count each requested site
    /// against the point budget unless a sectional seed has been reserved.
    pub fn region(&self, patch: Patch, t: usize) -> Vec<Cell> {
        let mut w = Window::new(&self.field, &self.ledger.wash, patch);
        for (j, epoch) in self.ledger.epochs[..t].iter().enumerate() {
            w.advance(j + 1, self.field.clock.steps[j], epoch.grant);
        }
        patch.points().map(|x| w.get(x)).collect()
    }
    /// Only the faces (and previously committed port withdrawals) enter
    /// this exact scalar mass balance. Never resolve the box interior.
    pub fn balance(&self, patch: Patch, t: usize) -> Balance {
        let s = self.field.spec;
        patch.validate(s);
        let initial_and_input = patch.size() as u64 * (1 + self.ledger.supplied(t));
        let mut through = [0_i64; 6];
        for (d, v) in through.iter_mut().enumerate().take(2 * s.dim) {
            let mut face = patch;
            let j = d / 2;
            if d % 2 == 0 {
                if patch.hi[j] == s.n {
                    continue;
                }
                face.lo[j] = face.hi[j] - 1;
            } else {
                if patch.lo[j] == 0 {
                    continue;
                }
                face.hi[j] = face.lo[j] + 1;
            }
            *v = self.region(face, t).iter().map(|a| a.inward(d)).sum();
        }
        let mut returned = 0;
        for (j, p) in s.ports().into_iter().enumerate() {
            if patch.has(p) {
                returned += self.ledger.epochs[..t]
                    .iter()
                    .map(|e| e.received[j])
                    .sum::<u64>();
            }
        }
        let retained = (initial_and_input as i64 + through.iter().sum::<i64>() - returned as i64)
            .try_into()
            .unwrap();
        Balance {
            initial_and_input,
            through,
            returned,
            retained,
        }
    }
}
