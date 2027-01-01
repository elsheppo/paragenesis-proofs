//! Nonperiodic Voronoi cells. Dyadic generator positions let us make every
//! clipping decision in integer arithmetic. See CELLS.md for the bounds.
use rayon::prelude::*;

pub type V = [f64; 3];

#[derive(Clone, Debug, PartialEq)]
pub struct Face {
    /// None marks an exterior face. The mirrored interior face has exactly
    /// the same area and the same polygon in reverse order.
    pub other: Option<usize>,
    pub area: f64,
    /// Cyclic points in world coordinates, wound outward.
    pub vertices: Vec<V>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Cell {
    /// Generator (orthogonal finite-volume site), not the centroid.
    pub p: V,
    pub volume: f64,
    pub faces: Vec<Face>,
}

const Q: i64 = 1 << 20;
type I = [i64; 3];

fn bits(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

fn coord(i: usize, [nx, ny, _]: [usize; 3]) -> [usize; 3] {
    [i % nx, (i / nx) % ny, i / (nx * ny)]
}
fn generator(seed: u64, i: usize, d: [usize; 3], amp: i64) -> I {
    let cell = coord(i, d);
    std::array::from_fn(|k| {
        let random =
            bits(seed.wrapping_add((3 * i as u64 + k as u64).wrapping_mul(0x9e3779b97f4a7c15)));
        let delta = ((random as u128 * (2 * amp + 1) as u128) >> 64) as i64 - amp;
        cell[k] as i64 * Q + Q / 2 + delta
    })
}

#[derive(Clone, Copy)]
struct Plane {
    // Coefficients apply to r = 2 * (x - site) in lattice units.
    n: I,
    b: i64,
    other: Option<usize>,
}
#[derive(Clone, Copy)]
struct Vertex {
    num: [i128; 3],
    den: i128,
    // Constraint supporting the edge from the previous vertex.
    incoming: usize,
}

fn cross(a: I, b: I) -> I {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

impl Vertex {
    fn meet(planes: &[Plane], p: usize, incoming: usize, outgoing: usize) -> Self {
        let (a, b, c) = (planes[p], planes[incoming], planes[outgoing]);
        let bc = cross(b.n, c.n);
        let ca = cross(c.n, a.n);
        let ab = cross(a.n, b.n);
        let den = (0..3)
            .map(|j| i128::from(a.n[j]) * i128::from(bc[j]))
            .sum::<i128>();
        assert_ne!(den, 0, "a strict crossing must have one intersection");
        let num = std::array::from_fn(|j| {
            (i128::from(a.b) * i128::from(bc[j])
                + i128::from(b.b) * i128::from(ca[j])
                + i128::from(c.b) * i128::from(ab[j]))
                * den.signum()
        });
        Vertex {
            num,
            den: den.abs(),
            incoming,
        }
    }
    fn side(&self, p: Plane) -> i128 {
        self.num[0] * i128::from(p.n[0])
            + self.num[1] * i128::from(p.n[1])
            + self.num[2] * i128::from(p.n[2])
            - self.den * i128::from(p.b)
    }
    fn world(&self, center: I, h: f64, dims: [usize; 3]) -> V {
        std::array::from_fn(|k| {
            let den = 2 * self.den;
            let n = self.num[k] + den * i128::from(center[k]);
            let max = dims[k] as i128 * i128::from(Q) * den;
            assert!((0..=max).contains(&n));
            if n == 0 {
                return 0.;
            }
            if n == max {
                return dims[k] as f64 * h;
            }
            // Round n/den to nearest-even once. Adjacent faces may reach
            // the same rational vertex with different unreduced fractions.
            let mut shift = 52 + n.leading_zeros() - den.leading_zeros();
            let t = n << shift;
            let (mut q, mut r) = (t / den, t % den);
            if q < 1i128 << 52 {
                q *= 2;
                r *= 2;
                shift += 1;
                if r >= den {
                    q += 1;
                    r -= den;
                }
            }
            if 2 * r > den || (2 * r == den && q & 1 != 0) {
                q += 1;
            }
            q as f64 * f64::from_bits(u64::from(1023 - shift) << 52) * (h / Q as f64)
        })
    }
}

fn clip(
    planes: &[Plane],
    p: usize,
    k: usize,
    poly: &mut Vec<Vertex>,
    tmp: &mut Vec<Vertex>,
) -> bool {
    let cut = planes[k];
    let mut prev = poly.last().unwrap().side(cut);
    let mut inside = false;
    tmp.clear();
    for &cur in &*poly {
        let side = cur.side(cut);
        if side < 0 {
            if prev > 0 {
                tmp.push(Vertex::meet(planes, p, k, cur.incoming));
            }
            tmp.push(cur);
            inside = true;
        } else if side == 0 {
            let incoming = if prev > 0 { k } else { cur.incoming };
            tmp.push(Vertex { incoming, ..cur });
        } else if prev < 0 {
            tmp.push(Vertex::meet(planes, p, cur.incoming, k));
        }
        prev = side;
    }
    std::mem::swap(poly, tmp);
    inside && poly.len() >= 3
}

#[cfg(test)]
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[cfg(test)]
fn vector_area(points: &[V]) -> V {
    let mut area = [0.; 3];
    for pair in points[1..].windows(2) {
        let a = sub(pair[0], points[0]);
        let b = sub(pair[1], points[0]);
        for (i, s) in area.iter_mut().enumerate() {
            let j = (i + 1) % 3;
            let k = (i + 2) % 3;
            *s += 0.5 * (a[j] * b[k] - a[k] * b[j]);
        }
    }
    area
}

// Exact determinant residuals for each triangle's base and altitude
// avoid subtracting world coordinates that round to the same value.
fn polygon_area(poly: &[Vertex], planes: &[Plane], p: usize, h: f64) -> f64 {
    let a = poly[0];
    let n = planes[p].n;
    let mut sum = 0.;
    for pair in poly[1..].windows(2) {
        let (b, c) = (pair[0], pair[1]);
        let eb = planes[b.incoming];
        let ec = planes[c.incoming];
        let cross = cross(eb.n, ec.n);
        let det = (0..3)
            .map(|j| i128::from(n[j]) * i128::from(cross[j]))
            .sum::<i128>();
        assert_ne!(det, 0);
        let base = c.side(eb).abs() as f64 / c.den as f64;
        let altitude = a.side(ec).abs() as f64 / a.den as f64;
        sum += base * altitude / det.abs() as f64;
    }
    let norm = ((n[0] * n[0] + n[1] * n[1] + n[2] * n[2]) as f64).sqrt();
    0.5 * (h / (2 * Q) as f64).powi(2) * norm * sum
}

fn half_cell(sites: &[I], i: usize, dims: [usize; 3], h: f64, amp: i64) -> Cell {
    let center = sites[i];
    let mut planes = Vec::with_capacity(140);
    let mut exterior = [false; 6];
    // The artificial box is strictly outside the possible Voronoi region.
    for (k, &size) in dims.iter().enumerate() {
        for sign in [-1, 1] {
            let d = if sign < 0 {
                center[k]
            } else {
                size as i64 * Q - center[k]
            };
            let mut n = [0; 3];
            n[k] = sign;
            exterior[planes.len()] = d <= 2 * Q;
            planes.push(Plane {
                n,
                b: 2 * d.min(2 * Q),
                other: None,
            });
        }
    }
    // Every point has a site within sqrt(3)*(Q/2+amp). Sites farther
    // than twice that distance cannot contribute a positive-area face.
    let max_dist2 = 12 * (Q / 2 + amp).pow(2);
    let a = coord(i, dims);
    let range = |k: usize| a[k].saturating_sub(4)..(a[k] + 5).min(dims[k]);
    for z in range(2) {
        for y in range(1) {
            for x in range(0) {
                let j = x + dims[0] * (y + dims[1] * z);
                if i == j {
                    continue;
                }
                let n: I = std::array::from_fn(|k| sites[j][k] - center[k]);
                let b = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
                if b <= max_dist2 {
                    planes.push(Plane {
                        n,
                        b,
                        other: Some(j),
                    });
                }
            }
        }
    }
    planes[6..].sort_unstable_by_key(|f| (f.b, f.other));
    let mut poly = Vec::with_capacity(16);
    let mut tmp = Vec::with_capacity(16);
    let mut faces = Vec::with_capacity(18);
    let mut volume = 0.;
    'face: for (p, &plane) in planes.iter().enumerate() {
        if p < 6 && !exterior[p] || plane.other.is_some_and(|j| j < i) {
            continue;
        }
        let axis = (0..3).max_by_key(|&k| plane.n[k].abs()).unwrap();
        let u = 2 * ((axis + 1) % 3);
        let v = 2 * ((axis + 2) % 3);
        poly.clear();
        for (left, right) in [(u, v), (v, u + 1), (u + 1, v + 1), (v + 1, u)] {
            poly.push(Vertex::meet(&planes, p, left, right));
        }
        // Clip the two remaining box planes and all competitor bisectors.
        for k in (2 * axis..2 * axis + 2).chain(6..planes.len()) {
            if k != p && !clip(&planes, p, k, &mut poly, &mut tmp) {
                continue 'face;
            }
        }
        let mut vertices: Vec<V> = poly.iter().map(|v| v.world(center, h, dims)).collect();
        if plane.n[axis] < 0 {
            vertices.reverse()
        }
        let area = polygon_area(&poly, &planes, p, h);
        assert!(area > 0. && area.is_finite(), "unrepresentable face area");
        if plane.other.is_none() {
            volume += area * (plane.b as f64 / (2 * Q) as f64) * h / 3.;
        }
        faces.push(Face {
            other: plane.other,
            area,
            vertices,
        });
    }
    Cell {
        p: center.map(|x| x as f64 * (h / Q as f64)),
        volume,
        faces,
    }
}

/// A clipped nonperiodic box partition. Site indices increase along x,
/// then y, then z. Jitter bounds the absolute displacement per axis in
/// units of h. Its range is [0, 0.45].
pub fn build(dims: [usize; 3], h: f64, jitter: f64, seed: u64) -> Vec<Cell> {
    assert!(dims.iter().all(|&n| n > 0 && n <= i32::MAX as usize));
    assert!(h.is_finite() && h > 0. && (0.0..=0.45).contains(&jitter));
    let amp = (jitter * Q as f64).floor() as i64;
    let count = dims
        .into_iter()
        .try_fold(1_usize, usize::checked_mul)
        .unwrap();
    let sites: Vec<_> = (0..count).map(|i| generator(seed, i, dims, amp)).collect();
    let mut cells: Vec<_> = (0..count)
        .into_par_iter()
        .map(|i| half_cell(&sites, i, dims, h, amp))
        .collect();
    // Each interior polygon is built exactly once. Sharing its rounded
    // world vertices also makes opposite areas bit-identical.
    for i in 0..count {
        let (left, right) = cells.split_at_mut(i + 1);
        let mut own = 0.;
        for face in &left[i].faces {
            if let Some(j) = face.other.filter(|&j| j > i) {
                let d: I = std::array::from_fn(|k| sites[j][k] - sites[i][k]);
                let length = ((d[0] * d[0] + d[1] * d[1] + d[2] * d[2]) as f64).sqrt();
                let v = face.area * (length * (h / Q as f64)) / 6.;
                own += v;
                right[j - i - 1].volume += v;
                right[j - i - 1].faces.push(Face {
                    other: Some(i),
                    area: face.area,
                    vertices: face.vertices.iter().copied().rev().collect(),
                });
            }
        }
        left[i].volume += own;
        assert!(left[i].volume > 0. && left[i].volume.is_finite());
    }
    cells
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(cells: &[Cell], dims: [usize; 3], h: f64) {
        let mut exterior = 0.;
        let mut max_residual = 0f64;
        let mut min_face = f64::INFINITY;
        let mut n = 0;
        for (i, c) in cells.iter().enumerate() {
            let mut closure = [0.; 3];
            let mut gradient = [0.; 3];
            assert!(c.volume > 0.);
            for f in &c.faces {
                n += 1;
                min_face = min_face.min(f.area);
                let av = vector_area(&f.vertices);
                for k in 0..3 {
                    closure[k] += av[k];
                }
                for pair in f.vertices[1..].windows(2) {
                    let tri = [f.vertices[0], pair[0], pair[1]];
                    let q = tri
                        .iter()
                        .map(|p| p[0] - 2. * p[1] + 3. * p[2])
                        .sum::<f64>()
                        / 3.;
                    let a = vector_area(&tri);
                    for k in 0..3 {
                        gradient[k] += q * a[k];
                    }
                }
                match f.other {
                    None => {
                        exterior += f.area;
                        assert!((0..3).any(|j| f.vertices.iter().all(|p| p[j] == 0.)
                            || f.vertices
                                .iter()
                                .all(|p| (p[j] - dims[j] as f64 * h).abs() < 1e-12 * h)));
                    }
                    Some(j) => {
                        let rev = cells[j].faces.iter().find(|g| g.other == Some(i)).unwrap();
                        assert_eq!(f.area, rev.area);
                        assert!(f.vertices.iter().eq(rev.vertices.iter().rev()));
                        let d = sub(cells[j].p, c.p);
                        let nn = d.into_iter().map(|x| x * x).sum::<f64>().sqrt();
                        for k in 0..3 {
                            assert!((f.area * d[k] / nn - av[k]).abs() < 1e-12 * h * h);
                        }
                    }
                }
            }
            for k in 0..3 {
                max_residual = max_residual.max(closure[k].abs() / (h * h));
                assert!((gradient[k] / c.volume - [1., -2., 3.][k]).abs() < 1e-10);
            }
        }
        let [a, b, c] = dims;
        let volume = cells.iter().map(|c| c.volume).sum::<f64>();
        eprintln!("dims={dims:?}, residual={max_residual:e}, smallest={min_face:e}, n={n}, volume={volume}, exterior={exterior}");
        assert!(max_residual < 1e-12);
        assert!((volume / (h.powi(3) * (a * b * c) as f64) - 1.).abs() < 1e-11);
        assert!((exterior / (2. * h * h * (a * b + b * c + a * c) as f64) - 1.).abs() < 1e-11);
    }

    #[test]
    fn regular_boxes() {
        for dims in [[1, 1, 1], [2, 1, 3], [6, 8, 10]] {
            let cells = build(dims, 0.5, 0., 0);
            check(&cells, dims, 0.5);
            for c in &cells {
                assert_eq!(c.faces.len(), 6);
                assert!((c.volume - 0.125).abs() < 1e-15);
                assert!(c
                    .faces
                    .iter()
                    .all(|f| f.vertices.len() == 4 && f.area == 0.25));
            }
        }
    }
    #[test]
    fn irregular_partition() {
        for (dims, s, j, h) in [
            ([1, 1, 1], 0, 0.45, 0.01),
            ([1, 17, 6], 4321, 0.45, 10.),
            ([15, 9, 11], 1, 0.30, 1.),
            ([10, 12, 7], 7, 0.45, 0.7),
        ] {
            let cells = build(dims, h, j, s);
            check(&cells, dims, h);
        }
    }
    #[test]
    fn every_edge_has_one_bitwise_reverse() {
        for (seed, j) in [(3432, 0.35), (73415, 0.45), (32, 0.)] {
            let cells = build([8, 8, 8], 1.7, j, seed);
            for c in &cells {
                let mut ring = std::collections::BTreeSet::new();
                for f in &c.faces {
                    for (a, b) in f.vertices.iter().zip(f.vertices.iter().cycle().skip(1)) {
                        assert_ne!(a, b);
                        assert!(ring.insert((a.map(f64::to_bits), b.map(f64::to_bits))));
                    }
                }
                for &(a, b) in &ring {
                    assert!(
                        ring.contains(&(b, a)),
                        "missing reverse edge seed {seed}: {a:?}, {b:?}"
                    );
                }
            }
        }
    }
    #[test]
    fn tiny_jitter_preserves_slivers() {
        let dims = [8, 8, 8];
        let h = 1.7;
        let cells = build(dims, h, 1. / Q as f64, 932);
        check(&cells, dims, h);
        let mut smallest = f64::INFINITY;
        for c in &cells {
            let mut ring = std::collections::BTreeMap::new();
            for f in &c.faces {
                assert!(f.area > 0.);
                smallest = smallest.min(f.area);
                for (a, b) in f.vertices.iter().zip(f.vertices.iter().cycle().skip(1)) {
                    *ring
                        .entry((a.map(f64::to_bits), b.map(f64::to_bits)))
                        .or_insert(0) += 1;
                }
            }
            for (&(a, b), &count) in &ring {
                assert_eq!(ring.get(&(b, a)), Some(&count));
            }
        }
        assert!(smallest < 1e-24);
    }
    #[test]
    fn nearest_points_and_vertices() {
        let dims = [8, 7, 6];
        let h = 2.5;
        let scene = |workers| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap()
                .install(|| build(dims, h, 0.41, 20261213))
        };
        let cells = scene(1);
        assert_eq!(cells, scene(5));
        let dist = |a, b| sub(a, b).into_iter().map(|x| x * x).sum::<f64>();
        // Every returned vertex must be on the correct side of all
        // bisectors, including those pruned by the radius test.
        for c in &cells {
            for f in &c.faces {
                for &p in &f.vertices {
                    let d = dist(c.p, p);
                    assert!(cells
                        .iter()
                        .all(|other| dist(other.p, p) >= d - 1e-12 * h * h));
                }
            }
        }
        // Point-to-cell via the full face set vs nearest generator.
        for j in 0..2048_u64 {
            let p = std::array::from_fn(|k| {
                bits(j * 3 + k as u64 + 25731) as f64 / u64::MAX as f64 * dims[k] as f64 * h
            });
            let index = cells
                .iter()
                .enumerate()
                .min_by(|a, b| dist(a.1.p, p).total_cmp(&dist(b.1.p, p)))
                .unwrap()
                .0;
            for (i, c) in cells.iter().enumerate() {
                let inside = c.faces.iter().all(|f| {
                    let av = vector_area(&f.vertices);
                    let r = sub(p, f.vertices[0]);
                    (0..3).map(|k| av[k] * r[k]).sum::<f64>() <= 0.
                });
                assert_eq!(inside, i == index);
            }
        }
    }
    #[test]
    #[ignore = "degenerate coordinates and world scaling sweep"]
    fn pressure() {
        let mut tested = 0;
        let mut smallest = f64::INFINITY;
        for seed in 0..128 {
            let d = [6, 6, 5];
            let h = [1e-6, 1., 1e4][seed as usize % 3];
            let jitter = [
                1. / Q as f64,
                2. / Q as f64,
                3. / Q as f64,
                4. / Q as f64,
                0.03125,
                0.45,
            ][seed as usize % 6];
            let cells = build(d, h, jitter, seed);
            tested += cells.len();
            let mut total = 0.;
            for (i, c) in cells.iter().enumerate() {
                let mut flux = [0.; 3];
                total += c.volume;
                for f in &c.faces {
                    smallest = smallest.min(f.area / (h * h));
                    let an = vector_area(&f.vertices);
                    let area = an.iter().map(|x| x * x).sum::<f64>().sqrt();
                    assert!((area - f.area).abs() < 1e-13 * h * h);
                    for k in 0..3 {
                        flux[k] += an[k];
                    }
                    if let Some(j) = f.other {
                        let rev = cells[j].faces.iter().find(|g| g.other == Some(i)).unwrap();
                        assert_eq!(rev.area, f.area);
                    }
                }
                assert!(flux.iter().all(|x| x.abs() < 1e-13 * h * h));
            }
            assert!((total / (cells.len() as f64 * h.powi(3)) - 1.).abs() < 1e-13);
        }
        eprintln!("{tested} pressure cells, minimum face area/h² {smallest:e}");
    }

    #[test]
    #[ignore = "20–100k cell throughput"]
    fn throughput() {
        for (dims, j) in [([32, 25, 25], 0.3), ([40, 50, 50], 0.45)] {
            let start = std::time::Instant::now();
            let cells = build(dims, 1., j, 354329);
            let elapsed = start.elapsed().as_secs_f64();
            eprintln!(
                "build {} cells, jitter {j}: {elapsed:.3}s on {} workers",
                cells.len(),
                rayon::current_num_threads()
            );
            check(&cells, dims, 1.);
        }
    }
}
