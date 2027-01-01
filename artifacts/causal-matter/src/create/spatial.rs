//! Conditional inverse of the count evolution. Each dyadic split runs
//! *backwards* through all earlier layers. A merged outlet has one owner.
use super::counts::urn;
use super::fluid::{mass, partition, subtract, Event, Geometry, Layer, Region, State, World};
use super::tape::Coins;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Block {
    pub lo: [u64; 3],
    pub hi: [u64; 3],
}
impl Block {
    pub fn point(x: [u64; 3]) -> Self {
        Self {
            lo: x,
            hi: x.map(|v| v.checked_add(1).unwrap()),
        }
    }
    fn valid(self) -> bool {
        (0..3).all(|i| self.lo[i] < self.hi[i])
    }
    pub fn contains(self, x: [u64; 3]) -> bool {
        (0..3).all(|i| self.lo[i] <= x[i] && x[i] < self.hi[i])
    }
    fn encloses(self, x: Self) -> bool {
        (0..3).all(|i| self.lo[i] <= x.lo[i] && x.hi[i] <= self.hi[i])
    }
    fn intersects(self, x: Self) -> bool {
        (0..3).all(|i| self.lo[i] < x.hi[i] && x.lo[i] < self.hi[i])
    }
    pub fn size(self) -> u64 {
        (0..3).map(|i| self.hi[i] - self.lo[i]).product()
    }
    pub fn anchor(self) -> [u64; 3] {
        std::array::from_fn(|i| (self.hi[i] + self.lo[i] - 1) / 2)
    }
    pub fn halves(self, axis: usize) -> [Self; 2] {
        let mid = (self.lo[axis] + self.hi[axis]) / 2;
        assert!(self.lo[axis] < mid);
        let mut a = self;
        let mut b = self;
        a.hi[axis] = mid;
        b.lo[axis] = mid;
        [a, b]
    }
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Cost {
    pub blocks: usize,
    pub paths: usize,
    pub trials: usize,
    pub longest: usize,
    pub capped: bool,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Location {
    pub xyz: [u64; 3],
    pub initial: usize,
    /// Each record gives the containing throat and the oriented event.
    pub path: Vec<(Block, Event)>,
    pub cost: Cost,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Balance {
    pub initial: u64,
    pub granted: u64,
    pub solid: u64,
    pub trapped: u64,
    pub mobile: u64,
    pub discharged: u64,
    pub open: u64,
    /// Signed influx due to relocation at parent junctions.
    pub across: i64,
}
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Cut {
    pub initial: State,
    pub owned: Vec<Layer>,
    pub cost: Cost,
}
impl Cut {
    /// Inventory of this box at a step, excluding external reservoir stores.
    pub fn balance(&self, t: usize) -> Balance {
        let mut s = Balance {
            initial: mass(self.initial),
            mobile: mass(self.initial),
            open: self.initial[1] + self.initial[2],
            ..Balance::default()
        };
        for layer in self.owned.iter().take(t) {
            let b = layer.receipt();
            if layer.join {
                s.across += mass(b.inlets) as i64 - s.mobile as i64;
            } else {
                assert_eq!(mass(b.inlets), s.mobile);
            }
            s.granted += b.granted;
            s.solid += b.solid;
            s.trapped += b.trapped;
            s.discharged += b.discharged;
            s.mobile = mass(b.outlets);
            s.open = b.outlets[1] + b.outlets[2];
        }
        assert_eq!(
            (s.initial + s.granted) as i64 + s.across,
            (s.solid + s.trapped + s.discharged + s.mobile) as i64
        );
        s
    }
    fn accumulate(&mut self, q: Self) {
        for (x, y) in self.initial.iter_mut().zip(q.initial) {
            *x += y;
        }
        for (s, l) in self.owned.iter_mut().zip(q.owned) {
            s.add(&l);
        }
        self.cost.blocks += q.cost.blocks;
        self.cost.paths += q.cost.paths;
        self.cost.trials += q.cost.trials;
        self.cost.longest = self.cost.longest.max(q.cost.longest);
        self.cost.capped |= q.cost.capped;
    }
    fn absorb(&mut self, r: &Region) {
        for (x, y) in self.initial.iter_mut().zip(r.initial) {
            *x += y;
        }
        for (s, l) in self.owned.iter_mut().zip(&r.layers) {
            s.add(l);
        }
    }
}
fn only(layer: &Layer) -> Event {
    let mut events = layer.events();
    let (e, n) = events.next().unwrap();
    assert!(n == 1 && events.next().is_none());
    e
}
fn split(region: &Region, r: &mut impl Coins) -> [Region; 2] {
    let mut end = region.layers.len();
    let mut wanted = if region.layers[end - 1].join {
        end -= 1;
        let top = only(&region.layers[end]);
        let mut c = [0; 3];
        c[top.left] = 1;
        c
    } else {
        partition(region.end(), region.len() / 2, r)
    };
    let mut left = Vec::with_capacity(end);
    let mut right = Vec::with_capacity(end);
    for table in region.layers[..end].iter().rev() {
        let mut avail = table.receipt().outlets;
        let mut a = Layer::new(table.join);
        let mut b = Layer::new(table.join);
        for (e, n) in table.events() {
            let s = e.output();
            let j = urn(r, avail[s], n, wanted[s]);
            avail[s] -= n;
            wanted[s] -= j;
            a.counts[e.code()] = j;
            b.counts[e.code()] = n - j;
        }
        assert_eq!(wanted, [0; 3]);
        wanted = a.receipt().inlets;
        left.push(a);
        right.push(b);
    }
    left.reverse();
    right.reverse();
    let other = subtract(region.initial, wanted);
    [
        Region {
            initial: wanted,
            layers: left,
        },
        Region {
            initial: other,
            layers: right,
        },
    ]
}
#[derive(Clone, Copy)]
enum Shape {
    Box(Block),
    Slab {
        normal: [i64; 3],
        lo: i128,
        hi: i128,
    },
}
impl Shape {
    fn classify(self, b: Block) -> (bool, bool) {
        match self {
            Shape::Box(q) => (q.intersects(b), q.encloses(b)),
            Shape::Slab { normal, lo, hi } => {
                let mut l = 0;
                let mut r = 0;
                for (i, n) in normal.into_iter().enumerate() {
                    let a = n as i128 * b.lo[i] as i128;
                    let z = n as i128 * (b.hi[i] - 1) as i128;
                    l += a.min(z);
                    r += a.max(z);
                }
                (l <= hi && r >= lo, l >= lo && r <= hi)
            }
        }
    }
}
#[derive(Clone, Copy)]
struct Cursor {
    heap: u64,
    column: usize,
    area: Block,
}
impl World {
    pub fn dimensions(&self) -> Block {
        let mut hi = [1; 3];
        match self.spec.geometry {
            Geometry::Parallel => hi[0] = self.spec.sites,
            Geometry::Spatial { axes } => {
                for d in 0..self.spec.levels() {
                    hi[d % axes] *= 2;
                }
            }
        }
        Block { lo: [0; 3], hi }
    }
    fn root(&self) -> Cursor {
        Cursor {
            heap: 1,
            column: 0,
            area: self.dimensions(),
        }
    }
    fn branch(&self, node: &Region, cur: Cursor, cost: &mut Cost) -> [(Cursor, Region); 2] {
        let axis = match self.spec.geometry {
            Geometry::Parallel => 0,
            Geometry::Spatial { axes } => cur.heap.ilog2() as usize % axes,
        };
        let [l, r] = cur.area.halves(axis);
        let separate = self.tape.sections().is_some();
        let first = if separate { 0 } else { cur.column };
        let mut stream = self.tape.at(cur.heap, first);
        let [a, b] = split(node, &mut stream);
        let column = cur.column + (stream.column() - first);
        cost.blocks += 1;
        cost.trials += column - cur.column;
        cost.longest = cost.longest.max(column);
        cost.capped |= stream.exhausted;
        assert_eq!((a.len(), b.len()), (l.size(), r.size()));
        [
            (
                Cursor {
                    heap: 2 * cur.heap,
                    column,
                    area: l,
                },
                a,
            ),
            (
                Cursor {
                    heap: 2 * cur.heap + 1,
                    column,
                    area: r,
                },
                b,
            ),
        ]
    }
    pub fn cut(&self, area: Block) -> Cut {
        assert!(area.valid() && self.dimensions().encloses(area));
        self.section(Shape::Box(area))
    }
    /// Closed integer slab. A half space uses i128::MIN or MAX on
    /// its unbounded side. Normals are signed and no floats are used.
    pub fn slab(&self, normal: [i64; 3], lo: i128, hi: i128) -> Cut {
        assert!(lo <= hi);
        self.section(Shape::Slab { normal, lo, hi })
    }
    fn empty(&self) -> Cut {
        Cut {
            initial: [0; 3],
            owned: self
                .region
                .layers
                .iter()
                .map(|q| Layer::new(q.join))
                .collect(),
            cost: Cost::default(),
        }
    }
    fn section(&self, area: Shape) -> Cut {
        let mut out = self.empty();
        self.visit(&self.region, self.root(), area, &mut out);
        out
    }
    fn visit(&self, node: &Region, cur: Cursor, area: Shape, out: &mut Cut) {
        let (hit, full) = area.classify(cur.area);
        if !hit {
            return;
        }
        if full {
            out.cost.paths += 1;
            out.absorb(node);
            return;
        }
        let end = node.layers.len() - 1;
        if node.layers[end].join && area.classify(Block::point(cur.area.anchor())).0 {
            out.owned[end].add(&node.layers[end]);
        }
        let [(l, left), (r, right)] = self.branch(node, cur, &mut out.cost);
        if node.len() >= 1 << 15
            && area.classify(l.area) == (true, false)
            && area.classify(r.area) == (true, false)
        {
            let mut other = self.empty();
            rayon::join(
                || self.visit(&left, l, area, out),
                || self.visit(&right, r, area, &mut other),
            );
            out.accumulate(other);
        } else {
            self.visit(&left, l, area, out);
            self.visit(&right, r, area, out);
        }
    }
    /// Stream every microscopic lineage on an integer plane, in tree
    /// order. Nonzero normal required. One Sections request even for
    /// many pixels. The callback does not control which pixels are read.
    pub fn plane(
        &self,
        normal: [i64; 3],
        at: i128,
        mut emit: impl FnMut([u64; 3], usize, &[(Block, Event)]),
    ) -> Cost {
        let axes = match self.spec.geometry {
            Geometry::Spatial { axes } => axes,
            Geometry::Parallel => 1,
        };
        assert!(
            normal[..axes].iter().any(|&x| x != 0),
            "plane must have a nonconstant spatial normal"
        );
        let area = Shape::Slab {
            normal,
            lo: at,
            hi: at,
        };
        let mut path = vec![(self.dimensions(), Event::decode(0)); self.spec.steps()];
        let mut cost = Cost::default();
        self.pixels(
            &self.region,
            self.root(),
            area,
            &mut path,
            &mut cost,
            &mut emit,
        );
        cost
    }
    #[allow(clippy::too_many_arguments)]
    fn pixels(
        &self,
        node: &Region,
        cur: Cursor,
        area: Shape,
        path: &mut [(Block, Event)],
        cost: &mut Cost,
        emit: &mut impl FnMut([u64; 3], usize, &[(Block, Event)]),
    ) {
        if !area.classify(cur.area).0 {
            return;
        }
        if node.len() == 1 {
            for (slot, l) in path.iter_mut().zip(&node.layers) {
                *slot = (cur.area, only(l));
            }
            cost.paths += 1;
            emit(cur.area.lo, mass(node.initial) as usize, path);
            return;
        }
        let i = node.layers.len() - 1;
        if node.layers[i].join {
            path[i] = (cur.area, only(&node.layers[i]));
        }
        for (c, sub) in self.branch(node, cur, cost) {
            self.pixels(&sub, c, area, path, cost, emit);
        }
    }
    pub fn point(&self, x: [u64; 3]) -> Location {
        assert!(self.dimensions().contains(x));
        self.trace(|area, _| !area.contains(x))
    }
    /// Locate a surviving inlet by rank without reading its predecessors.
    pub fn select(&self, t: usize, mut rank: u64) -> Option<Location> {
        assert!(t <= self.spec.steps() + self.spec.after);
        let t = t.min(self.spec.steps());
        if rank >= self.region.open_at(t) {
            return None;
        }
        Some(self.trace(|_, r| {
            let n = r.open_at(t.min(r.layers.len()));
            if rank < n {
                false
            } else {
                rank -= n;
                true
            }
        }))
    }
    fn trace(&self, mut right: impl FnMut(Block, &Region) -> bool) -> Location {
        let mut cur = self.root();
        let mut region = self.region.clone();
        let mut cost = Cost {
            paths: 1,
            ..Cost::default()
        };
        let mut path = Vec::new();
        while region.len() > 1 {
            let top = region.layers.last().unwrap();
            if top.join {
                path.push((cur.area, only(top)));
            }
            let [(a, l), (b, r)] = self.branch(&region, cur, &mut cost);
            (cur, region) = if right(a.area, &l) { (b, r) } else { (a, l) };
        }
        for layer in region.layers.iter().rev() {
            path.push((cur.area, only(layer)));
        }
        path.reverse();
        Location {
            xyz: cur.area.lo,
            initial: mass(region.initial) as usize,
            path,
            cost,
        }
    }
}
