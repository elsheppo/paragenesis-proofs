//! Independent 2D walks in a symmetric, piecewise-linear aperture.
//! Input distances must all have the same units. See PROFILE_WALK.md.

use super::{Dimension, Estimate, Moments, Random};
use rayon::prelude::*;
use std::f64::consts::{E, PI};

#[derive(Clone, Copy)]
struct Segment {
    x: f64,
    y: f64,
    slope: f64,
    cosine: f64,
}

impl Segment {
    fn at(self, x: f64) -> f64 {
        self.y + self.slope * (x - self.x)
    }
}

// Hierarchy over contiguous segments. Each tangent line in the group
// passes above (x0,floor) and has slope in [m0,m1].
struct Bound {
    x0: f64,
    x1: f64,
    low: f64,
    high: f64,
    floor: f64,
    m0: f64,
    m1: f64,
    min_cos: f64,
    children: Option<[usize; 2]>,
}

fn build(nodes: &mut Vec<Bound>, edges: &[Segment], start: usize, end: usize) -> usize {
    let x0 = edges[start].x;
    let x1 = edges[end].x;
    let mut node = Bound {
        x0,
        x1,
        low: f64::INFINITY,
        high: 0.,
        floor: f64::INFINITY,
        m0: f64::INFINITY,
        m1: f64::NEG_INFINITY,
        min_cos: 1.,
        children: None,
    };
    for e in &edges[start..=end] {
        node.low = node.low.min(e.y);
        node.high = node.high.max(e.y);
    }
    for e in &edges[start..end] {
        node.floor = node.floor.min(e.at(x0));
        node.m0 = node.m0.min(e.slope);
        node.m1 = node.m1.max(e.slope);
        node.min_cos = node.min_cos.min(e.cosine);
    }
    if end - start > 1 {
        let mid = (start + end) / 2;
        node.children = Some([
            build(nodes, edges, start, mid),
            build(nodes, edges, mid, end),
        ]);
    }
    nodes.push(node);
    nodes.len() - 1
}

pub struct Profile {
    edges: Vec<Segment>, // last item is a sentinel for the right endpoint
    nodes: Vec<Bound>,
    length: f64,
    ell: f64,
    restart: f64,
    corner: f64,
    shell: f64,
    panel_fraction: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Probe {
    pub sample: Estimate,
    /// Uniform bound on mixed-port shell error.
    pub shell_bound: f64,
    /// Sample mean of accumulated local wedge error bounds along the path.
    /// This statistic has sampling error of its own.
    pub corner_allowance: f64,
    pub corner_restarts: f64,
}

#[derive(Default)]
struct Batch {
    values: Moments,
    corners: usize,
    allowance: f64,
}

impl Profile {
    /// Upper boundary in strictly increasing x order, first x = 0.
    pub fn new(vertices: &[[f64; 2]], ell: f64, restart: f64, corner: f64, shell: f64) -> Self {
        assert!(vertices.len() >= 2 && vertices[0][0] == 0.);
        for v in [ell, restart, corner, shell] {
            assert!(v.is_finite() && v > 0.);
        }
        let mut edges = Vec::new();
        for (i, &[x, y]) in vertices.iter().enumerate() {
            assert!(x.is_finite() && y.is_finite() && y > 4. * corner);
            let slope = if let Some(&[u, v]) = vertices.get(i + 1) {
                assert!(u - x > 4. * corner);
                (v - y) / (u - x)
            } else {
                0.
            };
            edges.push(Segment {
                x,
                y,
                slope,
                cosine: 1. / slope.hypot(1.),
            });
        }
        let mut nodes = Vec::new();
        build(&mut nodes, &edges, 0, edges.len() - 1);
        let length = edges.last().unwrap().x;
        let restart = restart
            .min(0.25 * ell)
            .min(0.25 * nodes.last().unwrap().low);
        let out = Self {
            edges,
            nodes,
            length,
            ell,
            restart,
            corner,
            shell,
            panel_fraction: 0.5,
        };
        out.shell_factor();
        out
    }

    /// Further limit the local wall restart by the horizontal distance to
    /// either end of the segment. Tighten this near mixed-boundary corners.
    pub fn with_panel_fraction(mut self, fraction: f64) -> Self {
        assert!(fraction > 0. && fraction <= 0.5);
        self.panel_fraction = fraction;
        self
    }

    // Uniform bound based on two D/N wedges and half-disks away from
    // the mixed corners. See PROFILE_WALK.md for the comparison argument.
    fn shell_factor(&self) -> f64 {
        let last = self.edges.len() - 2;
        let mut worst = 0.0_f64;
        for (i, sign) in [(0, 1.), (last, -1.)] {
            let edge = self.edges[i];
            let radius = (self.edges[i + 1].x - edge.x).min(self.nodes.last().unwrap().low) * 0.5;
            let omega = PI / 2. + sign * edge.slope.atan();
            let beta = PI / (2. * omega);
            let alpha = 0.8 * beta.min(1.);
            let s = omega.sin();
            let ratio = self.shell / radius;
            assert!(ratio < s / 8.);
            let arc = 4. * beta * omega / (PI * s * (1. - 2f64.powf(-2. * beta)))
                * ratio.powf(beta.min(1.));
            let robin = radius * omega / (self.ell * s * (alpha * omega).cos()) * ratio.powf(alpha);
            let interior = 4. / PI * (4. * ratio / s).atan();
            worst = worst.max(arc + robin).max(interior);
        }
        worst
    }

    // Limit R² simultaneously for every panel, including its lower mirror.
    // Outside the box there can be no intersection. Inside, d_min > 0
    // makes every intersected face front-facing and 2e ell d_min >= R²
    // keeps every Robin reflectance nonnegative.
    fn limit(&self, index: usize, x: f64, y: f64, r2: f64) -> f64 {
        let b = &self.nodes[index];
        let dx = (b.x0 - x).max(x - b.x1).max(0.);
        let dy = (b.low - y).max(y - b.high).max(0.);
        let box2 = dx * dx + dy * dy;
        if box2 >= r2 {
            return r2;
        }
        let slope = if x < b.x0 { b.m1 } else { b.m0 };
        let d = (b.floor + slope * (x - b.x0) - y) * b.min_cos;
        let allowed = box2.max((2. * E * self.ell) * d);
        if allowed >= r2 {
            return r2;
        }
        if let Some([left, right]) = b.children {
            if allowed < 0.35 * r2 {
                let (first, second) = if x > self.nodes[left].x1 {
                    (right, left)
                } else {
                    (left, right)
                };
                let reduced = self.limit(first, x, y, r2);
                return self.limit(second, x, y, reduced);
            }
        }
        allowed
    }

    fn segment(&self, x: f64) -> usize {
        self.edges[1..self.edges.len() - 1].partition_point(|e| e.x <= x)
    }

    // The certified star has at most one crossing on a ray. For a known
    // outside endpoint the crossing segment is found by bisection.
    fn intersect(&self, x: f64, y: f64, dx: f64, dy: f64, end_x: f64, sign: f64) -> usize {
        let (mut lo, mut hi) = (0, self.edges.len() - 1);
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            let e = self.edges[mid];
            let before = if e.x <= x.min(end_x) {
                true
            } else if e.x >= x.max(end_x) {
                false
            } else {
                // Compare the signed gap multiplied by dx, so a
                // reversed ray also selects the correct left interval.
                (e.y - sign * y) * dx > (e.x - x) * sign * dy
            };
            if before {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        lo
    }

    // Mirror-Neumann exit law on the two sectors of a vertex wedge.
    // The Robin loss omitted during this restart has a local barrier bound.
    fn wedge(
        &self,
        v: usize,
        from_left: bool,
        dist: f64,
        sign: f64,
        rng: &mut Random,
    ) -> ([f64; 2], f64) {
        let vertex = self.edges[v];
        let angle0 = self.edges[v - 1].slope.atan() - PI;
        let omega = vertex.slope.atan() - angle0;
        let rho = (dist / self.corner).powf(PI / omega);
        let [a, b, _] = rng.direction(Dimension::D2);
        let phi = 2. * ((1. - rho) * b.abs()).atan2((1. + rho) * (1. + a));
        let theta = angle0 + omega * if from_left { phi / PI } else { 1. - phi / PI };
        let (s, c) = theta.sin_cos();
        let p = [
            vertex.x + self.corner * c,
            sign * (vertex.y + self.corner * s),
        ];
        let bound = (self.corner + dist) / (self.ell * (omega * 0.5).sin());
        (p, bound)
    }

    fn trace(
        &self,
        start: [f64; 2],
        mut wall: Option<usize>,
        ports: [f64; 2],
        rng: &mut Random,
        batch: &mut Batch,
    ) {
        let [mut x, mut y] = start;
        let mut weight = 1.;
        let mut steps = 0;
        loop {
            let port = x.min(self.length - x);
            if port <= self.shell || weight == 0. {
                let value = ports[usize::from(x > self.length * 0.5)];
                batch.values.add(weight * value, steps);
                return;
            }
            steps += 1;
            assert!(steps <= 1_000_000, "unresolved path");
            if let Some(i) = wall.take() {
                let e: Segment = self.edges[i];
                let sign = y.signum();
                let left = x - e.x;
                let right = self.edges[i + 1].x - x;
                let v = if left < right { i } else { i + 1 };
                let dist = left.min(right).abs() / e.cosine;
                if v != 0 && v + 1 < self.edges.len() && dist < 0.25 * self.corner {
                    let (p, bound) = self.wedge(v, v > i, dist, sign, rng);
                    batch.corners += 1;
                    batch.allowance += weight * bound;
                    [x, y] = p;
                } else {
                    // Remain strictly within the current panel's x extent.
                    let h = self.restart.min(self.panel_fraction * left.min(right));
                    assert!(h > 0.);
                    let tangent = if rng.draw() < 0.5 { -1. } else { 1. };
                    x += h * e.cosine * (e.slope + tangent);
                    y += sign * h * e.cosine * (-1. + e.slope * tangent);
                    weight /= 1. + h / self.ell;
                }
            } else {
                let limit = self.limit(self.nodes.len() - 1, x, y.abs(), port * port);
                assert!(limit > 0., "unresolved near-wall position {x} {y}");
                let radius = limit.sqrt() * (1. - 1e-10);
                let [dx, dy, _] = rng.direction(Dimension::D2);
                let (nx, ny) = (x + dx * radius, y + dy * radius);
                let j = self.segment(nx);
                if ny.abs() < self.edges[j].at(nx) {
                    (x, y) = (nx, ny);
                } else {
                    let sign = ny.signum();
                    let i = self.intersect(x, y, dx, dy, nx, sign);
                    let e = self.edges[i];
                    let rate = sign * dy - e.slope * dx;
                    let t = (e.at(x) - sign * y) / rate;
                    assert!(rate > 0. && t > 0.);
                    let rho = 1. - t * (radius / t).ln() / (self.ell * rate * e.cosine);
                    assert!((0.0..=1.0).contains(&rho), "rho={rho} t={t} R={radius}");
                    weight *= rho;
                    x += t * dx;
                    y = sign * e.at(x);
                    wall = Some(i);
                }
            }
            if weight < 0.02 {
                weight = if rng.draw() < weight / 0.02 { 0.02 } else { 0. };
            }
        }
    }

    /// Probe on a polygon edge, including its vertices.
    pub fn wall(&self, x: f64, ports: [f64; 2], walks: usize, seed: u64) -> Probe {
        assert!((0.0..=self.length).contains(&x));
        let i = self.segment(x);
        self.estimate([x, self.edges[i].at(x)], Some(i), ports, walks, seed)
    }

    /// Probe strictly inside the fluid.
    pub fn fluid(&self, p: [f64; 2], ports: [f64; 2], walks: usize, seed: u64) -> Probe {
        assert!((0.0..=self.length).contains(&p[0]));
        assert!(p[1].abs() < self.edges[self.segment(p[0])].at(p[0]));
        self.estimate(p, None, ports, walks, seed)
    }

    fn estimate(
        &self,
        p: [f64; 2],
        wall: Option<usize>,
        ports: [f64; 2],
        walks: usize,
        seed: u64,
    ) -> Probe {
        assert!(walks >= 2 && ports.iter().all(|v| v.is_finite() && *v >= 0.));
        const BLOCK: usize = 256;
        let batches: Vec<_> = (0..walks.div_ceil(BLOCK))
            .into_par_iter()
            .map(|b| {
                let mut batch = Batch::default();
                for i in b * BLOCK..((b + 1) * BLOCK).min(walks) {
                    self.trace(p, wall, ports, &mut Random::path(seed, i), &mut batch);
                }
                batch
            })
            .collect();
        let mut total = Batch::default();
        for b in batches {
            total.values = total.values.merge(b.values);
            total.corners += b.corners;
            total.allowance += b.allowance;
        }
        let scale = ports[0].max(ports[1]);
        Probe {
            sample: total.values.estimate(walks, scale, 0.),
            shell_bound: scale * self.shell_factor(),
            corner_allowance: scale * total.allowance / walks as f64,
            corner_restarts: total.corners as f64 / walks as f64,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reference;

    const FOLDS: [[f64; 2]; 7] = [
        [0., 1.],
        [0.5, 1.6],
        [1., 0.3],
        [2., 1.8],
        [2.5, 0.4],
        [3.5, 0.3],
        [4., 1.],
    ];

    #[test]
    fn stars_cover_only_front_facing_intersections() {
        // Deliberately nonconvex graph. Check every panel and both mirrors
        // independently of the hierarchy, then brute-force the first hit.
        let slit = Profile::new(&FOLDS, 0.3, 1e-3, 1e-6, 1e-9);
        let mut rng = Random::path(8, 0);
        let mut hits = 0;
        for _ in 0..32768 {
            let x = slit.length * rng.draw();
            let y = slit.edges[slit.segment(x)].at(x) * (2. * rng.draw() - 1.);
            let r = slit
                .limit(
                    slit.nodes.len() - 1,
                    x,
                    y.abs(),
                    x.min(slit.length - x).powi(2),
                )
                .sqrt();
            let [dx, dy, _] = rng.direction(Dimension::D2);
            let mut crossing = None;
            for (i, e) in slit.edges[..FOLDS.len() - 1].iter().enumerate() {
                for sign in [-1., 1.] {
                    let next = slit.edges[i + 1].x;
                    let tangent = (x - e.x + (sign * y - e.y) * e.slope) * e.cosine.powi(2);
                    let nearest = (e.x + tangent).clamp(e.x, next);
                    let distance = (x - nearest).hypot(sign * y - e.at(nearest));
                    let d = (e.at(x) - sign * y) * e.cosine;
                    if distance < r * (1. - 1e-10) {
                        assert!(d > 0. && r * r <= 2. * E * slit.ell * d * (1. + 1e-9));
                    }
                    let t = (e.at(x) - sign * y) / (sign * dy - e.slope * dx);
                    if t > 0. && t < r && (e.x..next).contains(&(x + t * dx)) {
                        assert!(crossing.is_none());
                        crossing = Some(i);
                    }
                }
            }
            let (u, v) = (x + dx * r, y + dy * r);
            if v.abs() >= slit.edges[slit.segment(u)].at(u) {
                let i = slit.intersect(x, y, dx, dy, u, v.signum());
                assert_eq!(crossing, Some(i));
                hits += 1;
            } else {
                assert!(crossing.is_none());
            }
        }
        assert!(hits > 1000);
    }

    #[test]
    fn flat_controls_match_finite_volumes() {
        let p = Profile::new(
            &[[0., 0.5], [0.8, 0.5], [1.5, 0.5], [2., 0.5]],
            0.2,
            0.001,
            1e-5,
            1e-9,
        );
        let v = p.fluid([1., 0.], [1., 0.], 32768, 42);
        let fv = reference::refined(2., 1., 0.2, 512);
        assert!((v.sample.mean - fv.center).abs() < 5. * v.sample.stderr);
        assert!(v.shell_bound < 1e-4);
    }

    #[test]
    fn vertex_launch_and_reversal() {
        let p = Profile::new(&FOLDS, 1., 0.001, 1e-5, 1e-9);
        let mut rev = FOLDS.map(|[x, y]| [4. - x, y]);
        rev.reverse();
        let q = Profile::new(&rev, 1., 0.001, 1e-5, 1e-9);
        let a = p.wall(1., [1., 0.], 32768, 43);
        let b = q.wall(3., [0., 1.], 32768, 44);
        assert!(a.corner_restarts >= 1. && a.corner_allowance > 0.);
        assert!(
            (a.sample.mean - b.sample.mean).abs() < 5. * a.sample.stderr.hypot(b.sample.stderr)
        );
        let v = p.wall(1., [1., 0.], 32768, 43);
        assert_eq!(v.sample.mean, a.sample.mean);
    }
}
