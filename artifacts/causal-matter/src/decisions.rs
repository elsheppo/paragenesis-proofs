//! Exact finite decision bounds from a partition of independent binary
//! worlds. Simulating both possibilities is computation, not a probe.
//! Every cell brackets the full vector and first cut for all its worlds.
use crate::certificate::Range;
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct Outcome {
    pub cut: [usize; 2],
    pub mass: Vec<Range>,
}
impl Outcome {
    pub fn width(&self) -> f64 {
        self.mass.iter().map(|r| r.width()).fold(0., f64::max)
    }
    pub fn decided(&self, eps: f64) -> bool {
        self.cut[0] == self.cut[1] && self.width() <= eps
    }
    fn validate(&self, n: usize) {
        assert_eq!(self.mass.len(), n);
        assert!(self.cut[0] <= self.cut[1]);
        assert!(self
            .mass
            .iter()
            .all(|r| r.lo.is_finite() && r.lo <= r.hi && r.hi.is_finite()));
    }
    fn include(&mut self, other: &Self) {
        self.cut[0] = self.cut[0].min(other.cut[0]);
        self.cut[1] = self.cut[1].max(other.cut[1]);
        for (x, y) in self.mass.iter_mut().zip(&other.mass) {
            x.lo = x.lo.min(y.lo);
            x.hi = x.hi.max(y.hi);
        }
    }
}
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq, Hash)]
pub struct Cube {
    pub read: usize,
    pub ones: usize,
}
impl Cube {
    pub fn set(self, i: usize, v: bool) -> Self {
        let b = 1usize << i;
        assert_eq!(self.read & b, 0);
        Self {
            read: self.read | b,
            ones: self.ones | (b * usize::from(v)),
        }
    }
    fn meets(self, other: Self) -> bool {
        (self.ones ^ other.ones) & self.read & other.read == 0
    }
}
pub struct Cover {
    pub cells: Vec<(Cube, Outcome)>,
    pub solves: usize,
    pub bits: usize,
}
impl Cover {
    /// Fixed public split order. A full cell may refuse for numerical reasons.
    /// Stop on certified boxes even when many internal histories disagree.
    pub fn build(bits: usize, eps: f64, mut solve: impl FnMut(Cube) -> Outcome) -> Self {
        assert!(bits < usize::BITS as usize && eps >= 0.);
        let mut c = Self {
            cells: vec![],
            solves: 0,
            bits,
        };
        let mut stack = vec![Cube::default()];
        while let Some(q) = stack.pop() {
            let r = solve(q);
            c.solves += 1;
            r.validate(c.cells.first().map_or(r.mass.len(), |x| x.1.mass.len()));
            let depth = q.read.count_ones() as usize;
            if r.decided(eps) || depth == bits {
                c.cells.push((q, r));
            } else {
                stack.push(q.set(depth, true));
                stack.push(q.set(depth, false));
            }
        }
        c
    }
    fn bounds(&self, q: Cube, eps: f64) -> (Outcome, bool) {
        let mut it = self.cells.iter().filter(|(p, _)| p.meets(q)).map(|x| &x.1);
        let mut union = it.next().expect("partition covers all inputs").clone();
        let mut intersection = union.clone();
        for x in it {
            union.include(x);
            intersection.cut[0] = intersection.cut[0].max(x.cut[0]);
            intersection.cut[1] = intersection.cut[1].min(x.cut[1]);
            for (a, b) in intersection.mass.iter_mut().zip(&x.mass) {
                a.lo = a.lo.max(b.lo);
                a.hi = a.hi.min(b.hi);
            }
        }
        // A negative intersection gives a *lower* bound on a realized
        // separation, even if the physical output within each cell is unknown.
        let conflict = intersection.cut[0] > intersection.cut[1]
            || intersection
                .mass
                .iter()
                .any(|x| (x.lo - x.hi).next_down() > eps);
        (union, conflict)
    }
    /// Guaranteed lower and upper worst-case costs. None means this finite
    /// cover has insufficient precision for a guaranteed policy.
    pub fn solve(&self, eps: f64) -> Policy {
        assert!(eps >= 0.);
        let mut plan = Policy {
            eps,
            nodes: HashMap::new(),
        };
        plan.visit(self, Cube::default());
        plan
    }
}
#[derive(Clone, Copy)]
struct Node {
    lower: usize,
    upper: Option<usize>,
    choice: Option<usize>,
}
pub struct Policy {
    eps: f64,
    nodes: HashMap<Cube, Node>,
}
impl Policy {
    fn visit(&mut self, cover: &Cover, q: Cube) -> Node {
        if let Some(n) = self.nodes.get(&q) {
            return *n;
        }
        let (hull, witness) = cover.bounds(q, self.eps);
        let mut n = Node {
            lower: 0,
            upper: Some(0),
            choice: None,
        };
        if !hull.decided(self.eps) {
            n.upper = None;
            if witness {
                n.lower = usize::MAX;
            }
            for i in 0..cover.bits {
                if q.read >> i & 1 == 1 {
                    continue;
                }
                let a = self.visit(cover, q.set(i, false));
                let b = self.visit(cover, q.set(i, true));
                n.lower = n.lower.min(1 + a.lower.max(b.lower));
                if let (Some(x), Some(y)) = (a.upper, b.upper) {
                    let cost = 1 + x.max(y);
                    if n.upper.is_none_or(|z| cost < z) {
                        n.upper = Some(cost);
                        n.choice = Some(i);
                    }
                }
            }
        }
        assert!(n.lower != usize::MAX && n.upper.is_none_or(|up| up >= n.lower));
        self.nodes.insert(q, n);
        n
    }
    pub fn gap(&self) -> (usize, Option<usize>) {
        let n = self.nodes[&Cube::default()];
        (n.lower, n.upper)
    }
    pub fn states(&self) -> usize {
        self.nodes.len()
    }
    pub fn run(
        &self,
        cover: &Cover,
        mut read: impl FnMut(usize) -> bool,
    ) -> Option<(Cube, Outcome)> {
        let mut q = Cube::default();
        loop {
            let n = self.nodes.get(&q)?;
            n.upper?;
            match n.choice {
                Some(i) => q = q.set(i, read(i)),
                None => {
                    let out = cover.bounds(q, self.eps).0;
                    assert!(out.decided(self.eps));
                    return Some((q, out));
                }
            }
        }
    }
}
