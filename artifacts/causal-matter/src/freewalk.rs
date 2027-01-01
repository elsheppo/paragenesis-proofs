//! Independent three-dimensional Dirichlet walks on closed, triangulated
//! boundaries. No fluid tessellation is used. See FREEWALK.md for the
//! terminal-shell error certificate and what a comparison can establish.
use rayon::prelude::*;

type V = [f64; 3];

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn add_scaled(p: V, a: V, t: f64) -> V {
    [p[0] + a[0] * t, p[1] + a[1] * t, p[2] + a[2] * t]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: V) -> V {
    let len = dot(a, a).sqrt();
    if len == 0. {
        [0.; 3]
    } else {
        a.map(|x| x / len)
    }
}

#[derive(Clone, Copy)]
struct Triangle {
    v: [V; 3],
    normal: V,
    inward: [V; 3],
    label: usize,
}
impl Triangle {
    fn new(v: [V; 3], label: usize) -> Self {
        let normal = unit(cross(sub(v[1], v[0]), sub(v[2], v[0])));
        let inward = std::array::from_fn(|i| unit(cross(normal, sub(v[(i + 1) % 3], v[i]))));
        Self {
            v,
            normal,
            inward,
            label,
        }
    }
    fn center(&self, k: usize) -> f64 {
        self.v[0][k] + self.v[1][k] + self.v[2][k]
    }
    // If a projected point lies strictly inside all three edge half-planes
    // its nearest point is the plane projection. Otherwise test all edges,
    // also handling zero-area slivers and duplicated vertices.
    fn distance2(&self, p: V) -> f64 {
        let pa = sub(p, self.v[0]);
        if dot(pa, self.inward[0]) > 0.
            && dot(sub(p, self.v[1]), self.inward[1]) > 0.
            && dot(sub(p, self.v[2]), self.inward[2]) > 0.
        {
            let d = dot(pa, self.normal);
            return d * d;
        }
        let mut best = f64::INFINITY;
        for i in 0..3 {
            let e = sub(self.v[(i + 1) % 3], self.v[i]);
            let q = sub(p, self.v[i]);
            let denom = dot(e, e);
            let projection = dot(q, e);
            let r = if projection <= 0. {
                q
            } else if projection >= denom {
                sub(p, self.v[(i + 1) % 3])
            } else {
                add_scaled(q, e, -projection / denom)
            };
            best = best.min(dot(r, r));
        }
        best
    }
}

#[derive(Clone, Copy)]
struct Bounds {
    lo: V,
    hi: V,
}
impl Bounds {
    fn enclosing(tris: &[Triangle]) -> Self {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for t in tris {
            for v in t.v {
                for i in 0..3 {
                    lo[i] = lo[i].min(v[i]);
                    hi[i] = hi[i].max(v[i]);
                }
            }
        }
        Self { lo, hi }
    }
    fn distance2(self, p: V) -> f64 {
        let mut d = 0.;
        for (i, &q) in p.iter().enumerate() {
            let a = (self.lo[i] - q).max(q - self.hi[i]).max(0.);
            d += a * a;
        }
        d
    }
}

#[derive(Clone, Copy)]
enum Kind {
    Leaf(usize, usize),
    Branch(usize, usize),
}
struct Node {
    bounds: Bounds,
    kind: Kind,
}

fn build(tris: &mut [Triangle], start: usize, nodes: &mut Vec<Node>) -> usize {
    let bounds = Bounds::enclosing(tris);
    let kind = if tris.len() <= 4 {
        Kind::Leaf(start, start + tris.len())
    } else {
        let size = sub(bounds.hi, bounds.lo);
        let axis = (0..3).max_by(|&i, &j| size[i].total_cmp(&size[j])).unwrap();
        let mid = tris.len() / 2;
        tris.select_nth_unstable_by(mid, |a, b| a.center(axis).total_cmp(&b.center(axis)));
        let (left, right) = tris.split_at_mut(mid);
        Kind::Branch(build(left, start, nodes), build(right, start + mid, nodes))
    };
    nodes.push(Node { bounds, kind });
    nodes.len() - 1
}

#[derive(Clone, Copy)]
struct Nearest {
    d2: f64,
    other2: f64, // lower bound on distance squared to all other triangles
    index: usize,
}

/// Frozen boundary with outward or inward orientation. The caller supplies
/// all faces separating fluid from the outside, including ports and walls.
/// Initial probes must be in the fluid. No inside/outside repair is performed.
pub struct Scene {
    tris: Vec<Triangle>,
    nodes: Vec<Node>,
    min_labels: usize,
    roundoff: f64,
}

/// A multinomial sample of the finite-shell walk. Shell allowances are
/// trajectory averages. They are not deterministic bounds on their means.
#[derive(Debug, Clone, PartialEq)]
pub struct Estimate {
    pub probabilities: Vec<f64>,
    pub walks: usize,
    pub mean_steps: f64,
    pub shell_bound: f64,
    terminal: Vec<f64>,
}

// Invert the one-sided Chernoff bound for a sample of [0,1] scores.
// Bernoulli variables maximize the moment generating function at fixed
// mean by convexity. Return the *outer* bracket endpoint after bisection.
fn lower(mean: f64, h: f64) -> f64 {
    if mean == 0. {
        return 0.;
    }
    if mean == 1. {
        return (-h).exp();
    }
    let (mut lo, mut hi) = (0., mean);
    for _ in 0..60 {
        let p = 0.5 * (lo + hi);
        let kl = mean * (mean / p).ln() + (1. - mean) * ((1. - mean) / (1. - p)).ln();
        if kl > h {
            lo = p;
        } else {
            hi = p;
        }
    }
    lo
}

impl Estimate {
    /// Binomial standard error for an individual label, without shell bias.
    pub fn stderr(&self, label: usize) -> f64 {
        assert!(self.walks > 1);
        let p = self.probabilities[label];
        (p * (1. - p) / (self.walks - 1) as f64).sqrt()
    }
    /// Simultaneous 95% intervals for the true Dirichlet probabilities,
    /// assuming independent randomness, exact geometry and arithmetic.
    /// Uses bounded scores and a union bound, including for zero hits.
    pub fn intervals95(&self) -> Vec<[f64; 2]> {
        let m = self.probabilities.len();
        let h = (40. * m as f64).ln() / self.walks as f64;
        self.probabilities
            .iter()
            .zip(&self.terminal)
            .map(|(&p, &b)| {
                [
                    lower((p - b).clamp(0., 1.), h),
                    1. - lower((1. - p - (self.shell_bound - b)).clamp(0., 1.), h),
                ]
            })
            .collect()
    }
}

struct Random(u64);
impl Random {
    fn mix(mut x: u64) -> u64 {
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        x ^ (x >> 31)
    }
    fn new(seed: u64, id: usize) -> Self {
        Self(Self::mix(
            Self::mix(seed ^ 0xb0677757c7a1207d).wrapping_add(id as u64),
        ))
    }
    fn draw(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        ((Self::mix(self.0) >> 12) as f64 + 0.5) / (1_u64 << 51) as f64 - 1.
    }
    fn direction(&mut self) -> V {
        loop {
            let x = self.draw();
            let y = self.draw();
            let s = x * x + y * y;
            if s < 1. && s > 0. {
                let f = 2. * (1. - s).sqrt();
                return [x * f, y * f, 1. - 2. * s];
            }
        }
    }
}

impl Scene {
    /// Triangle vertices and nonnegative boundary label, in a common
    /// length unit. A zero-area triangle is treated as its edge union.
    pub fn new(triangles: Vec<([[f64; 3]; 3], usize)>) -> Self {
        assert!(!triangles.is_empty());
        let mut min_labels = 0;
        let mut tris: Vec<Triangle> = triangles
            .into_iter()
            .map(|(v, label)| {
                assert!(v.iter().flatten().all(|x| x.is_finite()));
                min_labels = min_labels.max(label.checked_add(1).unwrap());
                Triangle::new(v, label)
            })
            .collect();
        let mut nodes = Vec::with_capacity(tris.len());
        let root = build(&mut tris, 0, &mut nodes);
        let b = nodes[root].bounds;
        let scale =
            b.lo.into_iter()
                .chain(b.hi)
                .map(f64::abs)
                .fold(0., f64::max);
        assert!(scale > 0. && dot(sub(b.hi, b.lo), sub(b.hi, b.lo)).is_finite());
        Self {
            tris,
            nodes,
            min_labels,
            roundoff: 128. * f64::EPSILON * scale,
        }
    }
    fn visit(&self, index: usize, p: V, ignore: usize, best: &mut Nearest) {
        match self.nodes[index].kind {
            Kind::Leaf(start, end) => {
                for j in start..end {
                    if j == ignore {
                        continue;
                    }
                    let d2 = self.tris[j].distance2(p);
                    if d2 < best.d2
                        || (d2 == best.d2
                            && best.index != usize::MAX
                            && self.tris[j].label < self.tris[best.index].label)
                    {
                        best.other2 = best.other2.min(best.d2);
                        best.d2 = d2;
                        best.index = j;
                    } else {
                        best.other2 = best.other2.min(d2);
                    }
                }
            }
            Kind::Branch(a, b) => {
                let da = self.nodes[a].bounds.distance2(p);
                let db = self.nodes[b].bounds.distance2(p);
                let (i, j, di, dj) = if da <= db {
                    (a, b, da, db)
                } else {
                    (b, a, db, da)
                };
                if di <= best.d2 {
                    self.visit(i, p, ignore, best)
                } else {
                    best.other2 = best.other2.min(di);
                }
                if dj <= best.d2 {
                    self.visit(j, p, ignore, best)
                } else {
                    best.other2 = best.other2.min(dj);
                }
            }
        }
    }
    fn nearest(&self, p: V) -> Nearest {
        let mut best = Nearest {
            d2: f64::INFINITY,
            index: usize::MAX,
            other2: f64::INFINITY,
        };
        self.visit(self.nodes.len() - 1, p, usize::MAX, &mut best);
        best
    }
    // Distance to any competing triangle is 1-Lipschitz. A known
    // nearest triangle remains nearest if its revised distance plus
    // displacement is below the old lower bound for all competitors.
    fn reuse(&self, p: V, anchor: &mut (V, Nearest)) -> Nearest {
        let v = anchor.1;
        let since = sub(p, anchor.0);
        let lower = v.other2.sqrt() - dot(since, since).sqrt() - 2. * self.roundoff;
        if lower > 0. {
            let d2 = self.tris[v.index].distance2(p);
            if d2 < lower * lower {
                return Nearest {
                    d2,
                    index: v.index,
                    other2: lower * lower,
                };
            }
        }
        let next = self.nearest(p);
        *anchor = (p, next);
        next
    }
    /// Exact in real arithmetic. All triangles compete for the nearest point.
    pub fn closest(&self, p: V) -> (f64, usize) {
        let near = self.nearest(p);
        (near.d2.sqrt(), self.tris[near.index].label)
    }
    // If a ball centered at the projection reaches neither an edge nor
    // another triangle, the domain inside it is locally a half-ball.
    // Its chance of exiting on the curved part bounds terminal label error.
    fn shell(&self, p: V, near: Nearest) -> f64 {
        let t = &self.tris[near.index];
        let mut radius = f64::INFINITY;
        for i in 0..3 {
            radius = radius.min(dot(sub(p, t.v[i]), t.inward[i]));
        }
        let d = near.d2.sqrt();
        if radius <= d + self.roundoff {
            return 1.;
        }
        let c = add_scaled(p, t.normal, -dot(sub(p, t.v[0]), t.normal));
        let mut other = Nearest {
            d2: radius * radius,
            index: usize::MAX,
            other2: f64::INFINITY,
        };
        self.visit(self.nodes.len() - 1, c, near.index, &mut other);
        let r = other.d2.sqrt() - self.roundoff;
        if r <= d {
            return 1.;
        }
        let s = d / r;
        let a = (1. + s * s).sqrt();
        (s * (1. + 1. / (a + 1.)) / a).min(1.)
    }
    fn estimate(
        &self,
        p: V,
        labels: usize,
        walks: usize,
        epsilon: f64,
        seed: u64,
        allowance: Option<f64>,
    ) -> Estimate {
        assert!(labels >= self.min_labels && walks > 0);
        assert!(
            epsilon.is_finite() && epsilon > 2. * self.roundoff,
            "shell below coordinate precision"
        );
        let bounds = self.nodes.last().unwrap().bounds;
        assert!(p.iter().all(|v| v.is_finite()) && bounds.distance2(p) == 0.);
        let initial = self.nearest(p);
        let batches = walks.div_ceil(512);
        let stats: Vec<_> = (0..batches)
            .into_par_iter()
            .map(|batch| {
                let mut hits = vec![0_usize; labels];
                let mut terminal = vec![0_f64; labels];
                let mut steps = 0_u64;
                for k in batch * 512..(batch * 512 + 512).min(walks) {
                    let mut rng = Random::new(seed, k);
                    let mut q = p;
                    let mut took = 0;
                    let mut anchor = (q, initial);
                    let mut nearest = initial;
                    loop {
                        let d = nearest.d2.sqrt();
                        if d <= epsilon {
                            let beta = allowance.map_or(0., |_| self.shell(q, nearest));
                            if beta <= allowance.unwrap_or(1.) || d <= 2. * self.roundoff {
                                let label = self.tris[nearest.index].label;
                                hits[label] += 1;
                                terminal[label] += beta;
                                steps += took;
                                break;
                            }
                        }
                        assert!(took < 1_000_000, "unresolved trajectory {k}");
                        q = add_scaled(q, rng.direction(), d - self.roundoff);
                        assert!(
                            bounds.distance2(q) <= self.roundoff * self.roundoff,
                            "escaped boundary on trajectory {k}"
                        );
                        nearest = self.reuse(q, &mut anchor);
                        took += 1;
                    }
                }
                (hits, terminal, steps)
            })
            .collect();
        let mut counts = vec![0_usize; labels];
        let mut terminal = vec![0_f64; labels];
        let mut total = 0_u64;
        for (hits, error, steps) in stats {
            for (sum, h) in counts.iter_mut().zip(hits) {
                *sum += h
            }
            for (sum, b) in terminal.iter_mut().zip(error) {
                *sum += b
            }
            total += steps;
        }
        assert_eq!(counts.iter().sum::<usize>(), walks);
        for t in &mut terminal {
            *t /= walks as f64
        }
        Estimate {
            probabilities: counts
                .into_iter()
                .map(|n| n as f64 / walks as f64)
                .collect(),
            walks,
            mean_steps: total as f64 / walks as f64,
            shell_bound: terminal.iter().sum(),
            terminal,
        }
    }
    /// Full estimate including a terminal-shell error certificate.
    pub fn probe(&self, p: V, labels: usize, walks: usize, epsilon: f64, seed: u64) -> Estimate {
        self.estimate(p, labels, walks, epsilon, seed, Some(1.))
    }
    /// Continue walks that arrive too close to competing faces, stopping
    /// when the local allowance is met or coordinate precision is reached.
    /// At that floor the actual bound is retained even if above target.
    pub fn adaptive(
        &self,
        p: V,
        labels: usize,
        walks: usize,
        epsilon: f64,
        seed: u64,
        max_error: f64,
    ) -> Estimate {
        assert!(max_error > 0. && max_error <= 1.);
        self.estimate(p, labels, walks, epsilon, seed, Some(max_error))
    }
    /// Exit fractions only. Path and label choices match probe exactly.
    pub fn probabilities(
        &self,
        p: V,
        labels: usize,
        walks: usize,
        epsilon: f64,
        seed: u64,
    ) -> Vec<f64> {
        self.estimate(p, labels, walks, epsilon, seed, None)
            .probabilities
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    type Soup = Vec<([V; 3], usize)>;

    fn quad(s: &mut Soup, axis: usize, d: f64, u: [f64; 2], v: [f64; 2], label: usize) {
        let p = |i, j| {
            let mut q = [0.; 3];
            q[axis] = d;
            q[(axis + 1) % 3] = u[i];
            q[(axis + 2) % 3] = v[j];
            q
        };
        s.push(([p(0, 0), p(1, 0), p(1, 1)], label));
        s.push(([p(0, 0), p(0, 1), p(1, 1)], label)); // opposite orientation
    }
    fn cube() -> Soup {
        let mut s = Vec::new();
        for axis in 0..3 {
            for side in 0..2 {
                quad(
                    &mut s,
                    axis,
                    side as f64,
                    [0., 1.],
                    [0., 1.],
                    axis * 2 + side,
                );
            }
        }
        s
    }
    // Probability of hitting the +x face in a unit cube before every other face.
    // Odd double sine expansion of constant data on that face.
    fn far(x: f64, y: f64, z: f64) -> f64 {
        use std::f64::consts::PI;
        let mut sum = 0.;
        for a in (1..128).step_by(2) {
            for b in (1..128).step_by(2) {
                let u = PI * a as f64;
                let v = PI * b as f64;
                let q = u.hypot(v);
                sum += 16. * (u * y).sin() * (v * z).sin() * (q * x).sinh() / (u * v * q.sinh());
            }
        }
        sum
    }
    #[test]
    fn three_dimensional_harmonic_measure() {
        let scene = Scene::new(cube());
        for (i, p) in [[0.5, 0.5, 0.5], [0.73, 0.29, 0.41]]
            .into_iter()
            .enumerate()
        {
            let mut exact = [0.; 6];
            for k in 0..3 {
                let (x, y, z) = (p[k], p[(k + 1) % 3], p[(k + 2) % 3]);
                exact[2 * k] = far(1. - x, y, z);
                exact[2 * k + 1] = far(x, y, z);
            }
            assert!((exact.iter().sum::<f64>() - 1.).abs() < 1e-12);
            let t = scene.probe(p, 6, 65536, 1e-7, 1112 + i as u64);
            assert!(t.shell_bound < 1e-3);
            let ci = t.intervals95();
            let mut z = 0_f64;
            for j in 0..6 {
                assert!(ci[j][0] <= exact[j] && exact[j] <= ci[j][1]);
                z = z.max((t.probabilities[j] - exact[j]).abs() / t.stderr(j));
            }
            eprintln!(
                "cube {i}, max z={z:.4}, shell={:.3e}, steps={:.3}",
                t.shell_bound, t.mean_steps
            );
            assert!(z < 4.);
        }
    }

    #[test]
    fn disconnection_and_rare_events() {
        let mut closed = cube();
        quad(&mut closed, 0, 0.5, [0., 1.], [0., 1.], 6);
        let start = [0.465, 0.5, 0.5];
        let s = Scene::new(closed);
        let blocked = s.probe(start, 7, 32768, 1e-6, 432);
        assert_eq!(blocked.probabilities[1], 0.);
        assert!(blocked.intervals95()[1][1] > 0.);
        let mut pierced = cube();
        for a in [[0., 0.45], [0.55, 1.]] {
            quad(&mut pierced, 0, 0.5, [0., 1.], a, 6);
            quad(&mut pierced, 0, 0.5, a, [0.45, 0.55], 6);
        }
        let s = Scene::new(pierced);
        let coarse = s.probe(start, 7, 32768, 1e-3, 432);
        let t = s.probe(start, 7, 32768, 1e-7, 432);
        let improved = s.adaptive(start, 7, 32768, 1e-3, 432, 1e-6);
        eprintln!(
            "adaptive exit={:.6}, shell={:.3e}, mean steps={:.3}",
            improved.probabilities[1], improved.shell_bound, improved.mean_steps
        );
        assert!(improved.shell_bound < t.shell_bound && improved.mean_steps > coarse.mean_steps);
        assert!(t.probabilities[1] > 0.);
        assert!(t.shell_bound < coarse.shell_bound);
        eprintln!(
            "pierced exit={:.6}, shell={:.3e}->{:.3e}",
            t.probabilities[1], coarse.shell_bound, t.shell_bound
        );
    }

    #[test]
    fn closing_a_jittered_voronoi_throat() {
        let cells = crate::cells::build([7, 6, 6], 1., 0.28, 242);
        // Two layers of solid grain cells span the box except for a
        // two-by-two through passage. Walks see only exposed polygons.
        let scene = |sealed: bool| {
            let solid = |i: usize| {
                (3..=4).contains(&(i % 7))
                    && (sealed || !(2..=3).contains(&(i / 7 % 6)) || !(2..=3).contains(&(i / 42)))
            };
            let mut soup = Vec::new();
            for (i, c) in cells.iter().enumerate() {
                if solid(i) {
                    continue;
                }
                for f in &c.faces {
                    let v = &f.vertices;
                    let label = match f.other {
                        Some(j) if !solid(j) => continue,
                        Some(_) => 2,
                        None => usize::from(v.iter().all(|q| q[0] == 7.)),
                    };
                    for a in 1..v.len() - 1 {
                        soup.push(([v[0], v[a], v[a + 1]], label));
                    }
                }
            }
            Scene::new(soup)
        };
        let p = cells[2 + 7 * 3 + 42 * 3].p;
        let probe = |sealed| scene(sealed).adaptive(p, 3, 16384, 1e-3, 448, 1e-6);
        let open = probe(false);
        let shut = probe(true);
        eprintln!(
            "voronoi passage exit={:.6}->{:.6}, grain={:.6}->{:.6}, shell={:.3e}/{:.3e}",
            open.probabilities[1],
            shut.probabilities[1],
            open.probabilities[2],
            shut.probabilities[2],
            open.shell_bound,
            shut.shell_bound,
        );
        assert_eq!(shut.probabilities[1], 0.);
        assert!(open.probabilities[1] > 0.);
        assert!(open.shell_bound <= 1e-6 && shut.shell_bound <= 1e-6);
        assert!(open.intervals95()[2][1] < shut.intervals95()[2][0]);
    }

    #[test]
    fn bvh_against_exhaustive_distance() {
        let mut rng = Random::new(178, 1);
        let mut point = || std::array::from_fn(|_| rng.draw());
        let soup = (0..256)
            .map(|label| ([point(), point(), point()], label))
            .collect();
        let s = Scene::new(soup);
        for _ in 0..1024 {
            let p = point();
            let best = s
                .tris
                .iter()
                .map(|t| t.distance2(p))
                .fold(f64::INFINITY, f64::min);
            assert_eq!(s.nearest(p).d2, best);
        }
        // Body, edge and vertex regions on a plane.
        let tri = Triangle::new([[0., 0., 1.], [2., 0., 1.], [0., 2., 1.]], 0);
        assert_eq!(tri.distance2([0.4, 0.3, 3.]), 4.);
        assert_eq!(tri.distance2([2., 2., 3.]), 6.);
        assert_eq!(tri.distance2([-1., -2., 4.]), 14.);
        let line = Triangle::new([[0.; 3], [1.; 3], [1.; 3]], 0);
        assert!((line.distance2([1., 0., 0.]) - 2. / 3.).abs() < f64::EPSILON);
    }

    #[test]
    fn schedule_and_opt_in_certificate() {
        let scene = Scene::new(cube());
        let probe = |n| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(n)
                .build()
                .unwrap()
                .install(|| scene.probe([0.2; 3], 7, 3607, 1e-6, 1))
        };
        let t = probe(1);
        assert_eq!(t, probe(3));
        assert_eq!(
            t.probabilities,
            scene.probabilities([0.2; 3], 7, 3607, 1e-6, 1)
        );
        assert_eq!(t.probabilities[6], 0.);
    }

    #[test]
    fn local_shell_upper_bound() {
        let scene = Scene::new(cube());
        let p = [0.001, 0.25, 0.75];
        let nearest = scene.nearest(p);
        let b = scene.shell(p, nearest);
        assert!((0.001..=0.00601).contains(&b));
        let seam = [0.001, 0.5, 0.5];
        assert_eq!(scene.shell(seam, scene.nearest(seam)), 1.);
    }

    #[test]
    fn bounded_score_intervals_allow_rare_events() {
        let n = 32768;
        let t = Estimate {
            probabilities: vec![0., 1.],
            walks: n,
            mean_steps: 1.,
            shell_bound: 0.,
            terminal: vec![0.; 2],
        };
        let ci = t.intervals95();
        let upper = 1. - (1. / 80_f64).powf(1. / n as f64);
        assert_eq!(ci[0][0], 0.);
        assert_eq!(ci[1][1], 1.);
        assert!((ci[0][1] - upper).abs() < 1e-14);
        assert!((ci[1][0] - (1. - upper)).abs() < 1e-14);
        let t = Estimate {
            shell_bound: 1.,
            terminal: vec![0., 1.],
            ..t
        };
        assert_eq!(t.intervals95(), [[0., 1.]; 2]);
    }
    #[test]
    fn reuse_does_not_change_distances() {
        let s = Scene::new(cube());
        let mut reused = 0;
        for k in 0..256 {
            let mut rng = Random::new(699, k);
            let mut p = [0.31, 0.46, 0.54];
            let mut a = (p, s.nearest(p));
            for _ in 0..100 {
                let d = a.1.d2.sqrt();
                if d < 1e-10 {
                    break;
                }
                let q = add_scaled(p, rng.direction(), d * 0.1);
                let exact = s.nearest(q);
                let prior = a.0;
                let cached = s.reuse(q, &mut a);
                assert_eq!(cached.d2, exact.d2);
                let other = s
                    .tris
                    .iter()
                    .enumerate()
                    .filter(|&(i, _)| i != cached.index)
                    .map(|(_, t)| t.distance2(q))
                    .fold(f64::INFINITY, f64::min);
                assert!(cached.other2 <= other + 1e-14);
                reused += usize::from(prior == a.0);
                p = q;
            }
        }
        assert!(reused > 5000);
    }
}
