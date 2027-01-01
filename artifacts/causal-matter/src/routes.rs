//! Positive-width connectivity in a box-clipped 3D Voronoi partition.
//! Empty face adjacency proves separation. A positive radius certifies
//! a concrete polyline through the fluid. See ROUTES.md for the proof.

use crate::cells::{Cell, Face, V};
use std::cmp::Reverse;
use std::collections::BinaryHeap;

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn length(a: V) -> f64 {
    dot(a, a).sqrt()
}

// Area centroid of a planar convex polygon via a triangle fan. Preserve
// the same ordering of the shared polygon when walking in either direction.
fn center(f: &Face) -> V {
    let a = f.vertices[0];
    let mut sum = [0.; 3];
    let mut area = 0.;
    for pair in f.vertices[1..].windows(2) {
        let b = sub(pair[0], a);
        let c = sub(pair[1], a);
        let cross = [
            b[1] * c[2] - b[2] * c[1],
            b[2] * c[0] - b[0] * c[2],
            b[0] * c[1] - b[1] * c[0],
        ];
        let w = length(cross);
        area += w;
        for k in 0..3 {
            sum[k] += w * (b[k] + c[k]);
        }
    }
    if area == 0. {
        return a; // Unresolved floating-point sliver. Keep its adjacency.
    }
    std::array::from_fn(|k| a[k] + sum[k] / (3. * area))
}

/// Insert the shared face centroids between successive generators on a
/// path from `path`. Indices must belong to the same cell partition.
pub fn polyline(cells: &[Cell], ids: &[usize]) -> Vec<V> {
    let mut result = Vec::new();
    for (step, &j) in ids.iter().enumerate() {
        if step > 0 {
            let i = ids[step - 1];
            let f = cells[i.min(j)]
                .faces
                .iter()
                .find(|f| f.other == Some(i.max(j)))
                .expect("nonadjacent route");
            result.push(center(f));
        }
        result.push(cells[j].p);
    }
    result
}

struct Plane {
    other: Option<usize>,
    anchor: V,
    inward: V,
}
impl Plane {
    fn new(cells: &[Cell], i: usize, face: &Face) -> Self {
        let p = cells[i].p;
        let (anchor, inward) = if let Some(j) = face.other {
            let q = cells[j].p;
            let v = sub(p, q);
            let len = length(v);
            (
                std::array::from_fn(|k| 0.5 * (p[k] + q[k])),
                v.map(|x| x / len),
            )
        } else {
            // Exterior faces lie on one of the six planes of the box.
            let a = face.vertices[0];
            let mut n = [0.; 3];
            let axis = (0..3)
                .find(|&k| face.vertices.iter().all(|v| v[k] == a[k]))
                .expect("non-box exterior");
            n[axis] = (p[axis] - a[axis]).signum();
            (a, n)
        };
        Self {
            anchor,
            inward,
            other: face.other,
        }
    }
    fn clearance(&self, p: V) -> f64 {
        dot(sub(p, self.anchor), self.inward)
    }
}

fn margin(planes: &[Plane], p: V, skip: usize) -> f64 {
    planes
        .iter()
        .filter(|f| f.other != Some(skip))
        .map(|f| f.clearance(p))
        .fold(f64::INFINITY, f64::min)
}

/// Widest certified route in the active face graph between two sets of
/// generators. Returns a conservative radius in the input length unit
/// and successive cell indices. Inactive endpoints are ignored. No
/// geometric tolerance ever removes a positive-area adjacency, so a
/// numerically unresolved open route is Some((0., ...)), never None.
pub fn path(
    cells: &[Cell],
    active: &[bool],
    left: &[bool],
    right: &[bool],
) -> Option<(f64, Vec<usize>)> {
    let n = cells.len();
    assert_eq!([active.len(), left.len(), right.len()], [n; 3]);
    let scale = cells
        .iter()
        .flat_map(|c| c.p)
        .map(f64::abs)
        .fold(0., f64::max);
    let guard = 1024. * f64::EPSILON * scale;
    let mut site = vec![0.; n];
    let mut best = vec![-1.; n];
    let mut prev = vec![usize::MAX; n];
    let mut queue = BinaryHeap::new();
    let mut planes = Vec::with_capacity(n);
    for (i, c) in cells.iter().enumerate() {
        if !active[i] {
            planes.push(Vec::new());
            continue;
        }
        let walls: Vec<_> = c.faces.iter().map(|f| Plane::new(cells, i, f)).collect();
        site[i] = margin(&walls, c.p, usize::MAX);
        planes.push(walls);
        if left[i] {
            best[i] = site[i];
            queue.push((best[i].to_bits(), Reverse(i)));
        }
    }
    // Positive f64 bit patterns have the same order as their values.
    // The secondary key and strict relaxation make ties deterministic.
    while let Some((bits, Reverse(i))) = queue.pop() {
        let r = f64::from_bits(bits);
        if r < best[i] {
            continue;
        }
        if right[i] {
            let mut ids = vec![i];
            let mut j = i;
            while prev[j] != usize::MAX {
                j = prev[j];
                ids.push(j);
            }
            ids.reverse();
            return Some(((r - guard).max(0.), ids));
        }
        for f in &cells[i].faces {
            let Some(j) = f.other else { continue };
            let bound = r.min(site[j]);
            if !active[j] || bound <= best[j] {
                continue;
            }
            let face = if i < j {
                f
            } else {
                cells[j].faces.iter().find(|g| g.other == Some(i)).unwrap()
            };
            let c = center(face);
            // Reflection across the bisector exchanges the two halves
            // of the path. A ball crossing this face fits in the pair
            // if its two reflected centers clear every nonshared plane.
            let next = bound
                .min(margin(&planes[i], c, j))
                .min(margin(&planes[j], c, i))
                .max(0.);
            if next > best[j] {
                best[j] = next;
                prev[j] = i;
                queue.push((next.to_bits(), Reverse(j)));
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cells::build;
    use crate::freewalk::Scene;
    use std::collections::VecDeque;

    fn ports(n: usize, nx: usize) -> (Vec<bool>, Vec<bool>) {
        (
            (0..n).map(|i| i % nx == 0).collect(),
            (0..n).map(|i| i % nx == nx - 1).collect(),
        )
    }

    // Boolean oracle independent of Voronoi face geometry and path widths.
    fn bfs(cells: &[Cell], active: &[bool], left: &[bool], right: &[bool]) -> bool {
        let mut queue = VecDeque::new();
        let mut visited = vec![false; cells.len()];
        for i in 0..cells.len() {
            if active[i] && left[i] {
                visited[i] = true;
                queue.push_back(i);
            }
        }
        while let Some(i) = queue.pop_front() {
            if right[i] {
                return true;
            }
            for j in cells[i].faces.iter().filter_map(|f| f.other) {
                if active[j] && !visited[j] {
                    visited[j] = true;
                    queue.push_back(j);
                }
            }
        }
        false
    }

    fn check_route(
        cells: &[Cell],
        active: &[bool],
        left: &[bool],
        right: &[bool],
        r: f64,
        ids: &[usize],
    ) {
        assert!(left[ids[0]] && right[*ids.last().unwrap()]);
        assert!(ids.iter().all(|&i| active[i]));
        assert!(r > 0.);
        // Independently test against only exposed triangles. Their
        // distances do not refer to cached inter-cell half-spaces.
        let mut triangles = Vec::new();
        for (i, c) in cells.iter().enumerate().filter(|(i, _)| active[*i]) {
            for f in &c.faces {
                if f.other.is_some_and(|j| active[j]) {
                    continue;
                }
                let v = &f.vertices;
                for pair in v[1..].windows(2) {
                    triangles.push(([v[0], pair[0], pair[1]], i));
                }
            }
        }
        let scene = Scene::new(triangles);
        let points = polyline(cells, ids);
        assert_eq!(points.len(), 2 * ids.len() - 1);
        assert!(scene.closest(points[0]).0 >= r);
        for pair in points.windows(2) {
            for a in 1..=16 {
                let t = a as f64 / 16.;
                let p = std::array::from_fn(|k| pair[0][k] * (1. - t) + pair[1][k] * t);
                assert!(scene.closest(p).0 >= r);
            }
        }
    }

    #[test]
    fn a_pillar_is_not_a_seal() {
        let cells = build([7, 7, 7], 2., 0., 0);
        let (l, r) = ports(cells.len(), 7);
        let mut fluid: Vec<_> = (0..cells.len())
            .map(|i| i % 7 != 3 || i / 49 != 3)
            .collect();
        let (width, route) = path(&cells, &fluid, &l, &r).unwrap();
        assert!((width - 1.).abs() < 1e-10);
        check_route(&cells, &fluid, &l, &r, width, &route);
        for (i, a) in fluid.iter_mut().enumerate() {
            *a = i % 7 != 3;
        }
        assert!(path(&cells, &fluid, &l, &r).is_none());
        fluid[3 + 7 * 4 + 49 * 5] = true; // only surviving pore
        let (width, route) = path(&cells, &fluid, &l, &r).unwrap();
        assert!(route.contains(&(3 + 7 * 4 + 49 * 5)));
        check_route(&cells, &fluid, &l, &r, width, &route);
    }

    #[test]
    fn no_corner_or_edge_shortcuts() {
        let cells = build([2; 3], 1., 0., 0);
        let (l, r) = ports(cells.len(), 2);
        for mask in 0_u16..256 {
            let a: Vec<_> = (0..8).map(|k| mask & (1 << k) != 0).collect();
            let through = [0, 2, 4, 6].into_iter().any(|i| a[i] && a[i + 1]);
            assert_eq!(path(&cells, &a, &l, &r).is_some(), through);
        }
        let (width, route) = path(&cells, &[true; 8], &l, &l).unwrap();
        assert!((width - 0.5).abs() < 1e-10);
        assert_eq!(route, vec![0]);
    }

    #[test]
    fn jittered_disorder_matches_bfs_and_exposed_surfaces() {
        let cells = build([6, 5, 4], 1., 0.43, 250);
        let (l, r) = ports(cells.len(), 6);
        let mut seed = 48_u64;
        let mut open = 0;
        for threshold in 1..=64 {
            let a: Vec<_> = (0..cells.len())
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    (seed >> 58) < threshold
                })
                .collect();
            let witness = path(&cells, &a, &l, &r);
            assert_eq!(witness.is_some(), bfs(&cells, &a, &l, &r));
            if let Some((width, ids)) = witness {
                let reverse = path(&cells, &a, &r, &l).unwrap();
                assert_eq!(width, reverse.0);
                check_route(&cells, &a, &l, &r, width, &ids);
                open += 1;
            }
        }
        eprintln!("jittered masks, {open} open and {} sealed", 64 - open);
        assert!(open > 0 && open < 64);
    }

    #[test]
    fn widest_of_two_disjoint_routes() {
        let cells = build([7, 5, 5], 3., 0.25, 27);
        let (l, r) = ports(cells.len(), 7);
        let lane = |j: usize| {
            (0..cells.len())
                .map(|i| i / 7 % 5 == j && i / 35 == j)
                .collect::<Vec<_>>()
        };
        let (a, b) = (lane(1), lane(3));
        let both: Vec<_> = a.iter().zip(&b).map(|(&u, &v)| u || v).collect();
        let (ra, _) = path(&cells, &a, &l, &r).unwrap();
        let (rb, _) = path(&cells, &b, &l, &r).unwrap();
        assert_ne!(ra, rb);
        let (width, ids) = path(&cells, &both, &l, &r).unwrap();
        assert_eq!(width, ra.max(rb));
        check_route(&cells, &both, &l, &r, width, &ids);
    }
}
