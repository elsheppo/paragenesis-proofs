//! Rectangular ray-footprint integrals on a cut. Each sample is a projected
//! area fraction of fluid, four age intervals and exterior, in that order.
use crate::{
    bridge,
    history::{Engine, Tape, BREAKS},
};
pub const FLUID: usize = 0;
pub const OUTSIDE: usize = 5;
pub type Mix = [f64; 6];
pub type Point = [f64; 3];

pub struct Section<'a> {
    tape: &'a Tape,
    f: usize,
    n: usize,
    half: [[f64; 2]; 5],
    depth: f64,
    length: f64,
}
impl<'a> Section<'a> {
    pub fn new(engine: &Engine, tape: &'a Tape, f: usize, time: f64) -> Self {
        assert!(f < 2 && tape.case.counts[f] > 0 && time.is_finite() && time >= 0.);
        let mut half = [[0.5 * tape.case.gap; 2]; 5];
        for (i, t) in BREAKS.into_iter().chain([time]).enumerate() {
            let w = engine.frame(tape, t.min(time)).widths;
            for kind in 0..2 {
                half[i + 1][kind] = 0.5 * w[2 * f + kind];
            }
        }
        Self {
            tape,
            f,
            n: tape.case.counts[f],
            half,
            depth: tape.case.depths[f],
            length: tape.case.lengths[f],
        }
    }
    fn kind(&self, j: usize) -> usize {
        usize::from(!bridge::fast(
            self.tape.seed,
            self.f,
            self.n,
            self.tape.fast[self.f],
            j,
        ))
    }
    /// Point sample. Local x runs from port to port, y is centred on the
    /// gap, z in [0,depth) enumerates lanes with half-open ownership.
    pub fn matter(&self, [x, y, z]: Point) -> usize {
        if !(0.0..self.length).contains(&x)
            || !(0.0..self.depth).contains(&z)
            || y.abs() >= self.half[0][0]
        {
            return OUTSIDE;
        }
        let k = self.kind(self.lane(z));
        for i in 1..=4 {
            if y.abs() >= self.half[i][k] {
                return i;
            }
        }
        FLUID
    }
    fn bound(&self, j: usize) -> f64 {
        j as f64 / self.n as f64 * self.depth
    }
    // All readers must assign a coplanar point to the same right-hand
    // lane. Multiplication by n alone can round down across this boundary.
    fn lane(&self, z: f64) -> usize {
        let mut j = ((z / self.depth * self.n as f64) as usize).min(self.n);
        while j > 0 && z < self.bound(j) {
            j -= 1;
        }
        while j < self.n && z >= self.bound(j + 1) {
            j += 1;
        }
        j
    }
    // Physical lengths preserve the area of adjacent floating-point endpoints.
    fn weights(&self, lo: f64, hi: f64) -> [f64; 2] {
        let a = self.lane(lo);
        let b = self.lane(hi);
        let mut w = [0.; 2];
        if a == b {
            w[self.kind(a)] = hi - lo;
            return w;
        }
        let start = if lo == self.bound(a) {
            a
        } else {
            w[self.kind(a)] += self.bound(a + 1) - lo;
            a + 1
        };
        if hi > self.bound(b) {
            w[self.kind(b)] += hi - self.bound(b);
        }
        if b > start {
            let prefix =
                |j| bridge::prefix(self.tape.seed, self.f, self.n, self.tape.fast[self.f], j);
            let count = prefix(b) - prefix(start);
            let span = self.bound(b) - self.bound(start);
            let fast = span * (count as f64 / (b - start) as f64);
            w[0] += fast;
            w[1] += span - fast;
        }
        w
    }
    /// Exact box filter for an axial cut with y and z support in micrometres.
    /// Project a square ray cone onto the cut and pass its finite footprint.
    pub fn pixel(&self, x: f64, ys: [f64; 2], zs: [f64; 2]) -> Mix {
        let [y0, y1] = ys;
        let [z0, z1] = zs;
        assert!(y1 > y0 && z1 > z0);
        let mut out = [0.; 6];
        out[OUTSIDE] = 1.;
        let (lo, hi) = (z0.max(0.), z1.min(self.depth));
        if hi <= lo || !(0.0..self.length).contains(&x) {
            return out;
        }
        let overlap = |h: f64| (y1.min(h) - y0.max(-h)).max(0.) / (y1 - y0);
        for (kind, weight) in self.weights(lo, hi).into_iter().enumerate() {
            if weight == 0. {
                continue;
            }
            let fraction = weight / (z1 - z0);
            let mut prev = overlap(self.half[0][kind]);
            out[OUTSIDE] -= fraction * prev;
            for (i, value) in out.iter_mut().enumerate().take(5).skip(1) {
                let current = overlap(self.half[i][kind]);
                *value += fraction * (prev - current);
                prev = current;
            }
            out[FLUID] += fraction * prev;
        }
        out[OUTSIDE] = out[OUTSIDE].max(0.);
        out
    }
    /// Uniform footprint on an arbitrary planar saw cut. Origin is one
    /// corner. u and v span the pixel parallelogram. Clip in pixel space.
    pub fn oblique(&self, p: Point, u: Point, v: Point) -> Mix {
        let mut out = [0.; 6];
        let mut square = vec![[0., 0.], [1., 0.], [1., 1.], [0., 1.]];
        let at = |q: [f64; 2], i: usize| p[i] + q[0] * u[i] + q[1] * v[i];
        let trim = |poly: &mut Vec<[f64; 2]>, axis: usize, a: f64, b: f64| {
            clip(poly, |q| at(q, axis) - a, true);
            clip(poly, |q| b - at(q, axis), false);
        };
        trim(&mut square, 0, 0., self.length);
        let mut lo = self.depth;
        let mut hi = 0_f64;
        for &q in &square {
            lo = lo.min(at(q, 2));
            hi = hi.max(at(q, 2));
        }
        let map = |z: f64| self.lane(z);
        let bound = |j: usize| self.bound(j);
        for j in map(lo)..(map(hi) + 1).min(self.n) {
            let mut strip = square.clone();
            trim(&mut strip, 2, bound(j), bound(j + 1));
            if strip.len() < 3 {
                continue;
            }
            let kind = self.kind(j);
            let inside = |h: f64| {
                let mut poly = strip.clone();
                clip(&mut poly, |q| at(q, 1) + h, false);
                clip(&mut poly, |q| h - at(q, 1), false);
                area(&poly)
            };
            let mut prev = inside(self.half[0][kind]);
            for (i, value) in out.iter_mut().enumerate().take(5).skip(1) {
                let now = inside(self.half[i][kind]);
                *value += (prev - now).max(0.);
                prev = now;
            }
            out[FLUID] += prev;
        }
        out[OUTSIDE] = (1. - out.iter().sum::<f64>()).max(0.);
        out
    }
}
fn clip(poly: &mut Vec<[f64; 2]>, d: impl Fn([f64; 2]) -> f64, inclusive: bool) {
    let Some(mut a) = poly.last().copied() else {
        return;
    };
    let inside = |s: f64| s > 0. || (inclusive && s == 0.);
    let mut da = d(a);
    for b in std::mem::take(poly) {
        let db = d(b);
        if inside(da) != inside(db) {
            let t = da / (da - db);
            poly.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
        if inside(db) {
            poly.push(b)
        }
        a = b;
        da = db;
    }
}
fn area(poly: &[[f64; 2]]) -> f64 {
    poly.iter()
        .zip(poly.iter().cycle().skip(1))
        .map(|(a, b)| a[0] * b[1] - a[1] * b[0])
        .sum::<f64>()
        .abs()
        * 0.5
}
