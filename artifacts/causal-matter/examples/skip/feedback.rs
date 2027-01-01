//! Residual transport bound for an early approximation carried into real growth.
//! Policy and proof in CARRY.md. The frozen preparation implementation remains
//! independently replayable. Here the polynomial uses a fixed lazy weight
//! and conditions its coefficients on staying within the degree budget.
use super::{steps, Cell, Model, Pulse, Row};
use causal_matter::mineral::{Water, PATCHES};

type V = [f64; 3];
type Baths = [Option<Water>; PATCHES];
fn to_vec(w: Water) -> V {
    [w.a, w.b, w.t]
}

// Same graph and backward Clenshaw recurrence as the frozen jump comparison.
// Here the scaled operator uses dt / q, with different coefficients.
struct Mesh {
    n: usize,
    weights: Vec<V>,
    patch: [Vec<(usize, f64)>; PATCHES],
}
impl Mesh {
    fn new(model: &Model, n: usize, x: &[Cell]) -> Self {
        let mut patch: [Vec<(usize, f64)>; PATCHES] =
            std::array::from_fn(|_| Vec::with_capacity(n * n / 4));
        let mut weights = Vec::with_capacity(x.len());
        let h = 1. / n as f64;
        for (i, c) in x.iter().enumerate() {
            let d = model.diffusivity(i, c.m);
            let mut f = [0.; 3];
            for (axis, step) in [1, n, n * n].into_iter().enumerate() {
                let u = i / step % n;
                if u + 1 < n {
                    let e = model.diffusivity(i + step, x[i + step].m);
                    f[axis] = 2. * d * e / (d + e) / (h * h);
                }
                if u == 0 || u + 1 == n {
                    let [v, w] = [[n, n * n], [1, n * n], [1, n]][axis];
                    let p = axis * 8
                        + usize::from(u > 0) * 4
                        + (i / v % n) / (n / 2)
                        + 2 * ((i / w % n) / (n / 2));
                    patch[p].push((i, 1. / (h * (0.125 + 0.5 * h / d))));
                }
            }
            weights.push(f);
        }
        Self { n, weights, patch }
    }
    fn polynomial(
        &self,
        field: &mut Vec<V>,
        work: &mut [Vec<V>; 2],
        w: &[f64],
        dt: f64,
        ports: &Baths,
    ) {
        let n = self.n;
        let l = n.pow(3);
        let [a, b] = work;
        let mut current = a;
        let mut old = b;
        old.fill([0.; 3]);
        for (v, x) in current.iter_mut().zip(field.iter()) {
            *v = x.map(|c| c * w[w.len() - 1]);
        }
        for j in (0..w.len() - 1).rev() {
            let scale = if j == 0 { 1. } else { 2. };
            for i in 0..old.len() {
                for s in 0..3 {
                    old[i][s] = scale * current[i][s] - old[i][s] + w[j] * field[i][s];
                }
            }
            let mut edge = |i: usize, j: usize, r: f64| {
                let d = scale * dt * r;
                for s in 0..3 {
                    let q = d * (current[j][s] - current[i][s]);
                    old[i][s] += q;
                    old[j][s] -= q;
                }
            };
            for z in 0..n {
                for y in 0..n {
                    for x in 0..n {
                        let i = x + n * (y + n * z);
                        let [u, v, q] = self.weights[i];
                        if x + 1 < n {
                            edge(i, i + 1, u)
                        }
                        if y + 1 < n {
                            edge(i, i + n, v)
                        }
                        if z + 1 < n {
                            edge(i, i + n * n, q)
                        }
                    }
                }
            }
            for (p, list) in self.patch.iter().enumerate() {
                if ports[p].is_none() {
                    continue;
                }
                let mut sum = [0.; 3];
                for &(i, rate) in list {
                    let d = scale * dt * rate;
                    for (s, q) in sum.iter_mut().enumerate() {
                        let delta = d * (current[l + p][s] - current[i][s]);
                        old[i][s] += delta;
                        *q += delta;
                    }
                }
                for (s, q) in sum.iter().enumerate() {
                    old[l + p][s] -= q / (l as f64 * 0.05);
                }
            }
            std::mem::swap(&mut current, &mut old);
        }
        std::mem::swap(field, current);
    }
}

// Fourier weights of the k-fold lazy walk. Recur backwards for positive
// ratios rather than evaluating a difference of large factorials.
fn weights(k: usize, q: f64, d: usize) -> Vec<f64> {
    assert!((1..k).contains(&d));
    let mut r = vec![0.; k + 2];
    for j in (1..=k).rev() {
        r[j] = (k - j + 1) as f64 / (2. * j as f64 * (1. - q) / q + (k + j + 1) as f64 * r[j + 1]);
    }
    let (mut mass, mut a) = (1., 2.);
    let mut w = vec![1.];
    for ratio in &r[1..=d] {
        a *= ratio;
        mass += a;
        w.push(a);
    }
    for v in &mut w {
        *v /= mass;
    }
    w
}
fn observe(p: &Pulse, b: &Baths, c: Cell) -> Row {
    let mut out = [0.; 76];
    for (i, (u, v)) in p.baths.iter().zip(b).enumerate() {
        if let (Some(a), Some(w)) = (u, v) {
            for s in 0..3 {
                out[3 * i + s] = to_vec(*a)[s] - to_vec(*w)[s];
            }
        }
    }
    out[72..].copy_from_slice(&[c.a, c.b, c.t, 4. * c.m]);
    out
}
fn prefix_len(ps: &[Pulse]) -> usize {
    let (mut a, mut b) = (false, false);
    for (j, p) in ps.iter().enumerate() {
        for w in p.baths.iter().flatten() {
            a |= w.a > 0.;
            b |= w.b > 0.;
        }
        if a && b {
            return j;
        }
    }
    ps.len()
}
#[derive(Default)]
pub struct Cost {
    pub rows: Vec<Row>,
    pub updates: u64,
    pub geometry: u64,
    pub checks: u64,
    pub faces: u64,
    pub prefix: usize,
    pub accelerated: usize,
    pub degree: usize,
    pub regular: usize,
    pub attempted: f64,
    pub monitor: u64,
    pub bound: f64,
    pub restart: bool,
}
impl Cost {
    fn advance(&mut self, model: &Model, p: &Pulse, x: &mut [Cell], n: usize) {
        let r = model.advance(x, p);
        self.rows.push(observe(p, &r.spent, r.inventory));
        self.updates += (x.len() * r.substeps) as u64;
        self.checks += 4 * x.len() as u64;
        self.faces += (r.substeps * p.baths.iter().flatten().count() * n * n / 4) as u64;
    }
}

const PRELOAD_ERROR: f64 = 1e-11;
const ENTRY: f64 = 1e-7;
const RESIDUAL: f64 = 1e-12;
#[derive(Default, Clone, Copy)]
struct Node {
    d: f64,
    delta: V,
    energy: [f64; 2],
}
impl Node {
    #[inline]
    fn add(&mut self, f: V) {
        for (a, b) in self.delta.iter_mut().zip(f) {
            *a += b;
        }
        self.energy[0] += f[0] * f[0] + f[1] * f[1];
        self.energy[1] += f[2] * f[2];
    }
}
#[inline]
fn flux(a: Cell, b: Cell, d: f64) -> V {
    [d * (b.a - a.a), d * (b.b - a.b), d * (b.t - a.t)]
}
struct Error {
    solute: f64,
    dye: f64,
    solid: f64,
}
impl Error {
    fn bound(&self) -> f64 {
        (20f64.sqrt() * self.solute.max(self.dye)).max(4. * self.solid)
    }
}
// Use nominal face fluxes to bound the effect of ALL compatible true
// conductivities. Energy is accumulated at both endpoints while the edge
// is live. The extra arithmetic is charged as a second full stencil.
fn suffix(
    model: &Model,
    mesh: &Mesh,
    x: &mut [Cell],
    p: &Pulse,
    e: &mut Error,
    o: &mut Cost,
) -> bool {
    let n = mesh.n;
    let l = x.len();
    let sqrt_vol_inv = (l as f64).sqrt();
    let k = steps(n, p);
    let dt = p.duration / k as f64;
    let r = dt * (n * n) as f64;
    let mut scratch = vec![Node::default(); l];
    let mut baths = p.baths;
    let faces = p.baths.iter().flatten().count() * n * n / 4;
    o.checks += (2 * l + 256) as u64;
    for _ in 0..k {
        o.updates += l as u64;
        o.monitor += l as u64;
        o.faces += 2 * faces as u64;
        o.checks += 1 + PATCHES as u64;
        for (i, a) in scratch.iter_mut().enumerate() {
            *a = Node {
                d: model.diffusivity(i, x[i].m),
                ..Node::default()
            };
        }
        let mut edge = |i: usize, j: usize| {
            let (d, g) = (scratch[i].d, scratch[j].d);
            let f = flux(x[i], x[j], 2. * d * g / (d + g));
            scratch[i].add(f);
            scratch[j].add(f.map(|v| -v));
        };
        for z in 0..n {
            for y in 0..n {
                let row = n * (y + n * z);
                for i in row..row + n - 1 {
                    edge(i, i + 1);
                }
                if y + 1 < n {
                    for i in row..row + n {
                        edge(i, i + n);
                    }
                }
                if z + 1 < n {
                    for i in row..row + n {
                        edge(i, i + n * n);
                    }
                }
            }
        }
        for (w, indices) in baths.iter_mut().zip(&mesh.patch) {
            if let Some(w) = w {
                let cell = Cell {
                    a: w.a,
                    b: w.b,
                    t: w.t,
                    m: 0.,
                };
                let mut sum = [0.; 3];
                for &(i, _) in indices {
                    let d = scratch[i].d;
                    let f = flux(x[i], cell, 2. * d / (1. + n as f64 * 0.25 * d));
                    scratch[i].add(f);
                    for j in 0..3 {
                        sum[j] += f[j];
                    }
                }
                let credit = r / (l as f64 * 0.05);
                w.a -= credit * sum[0];
                w.b -= credit * sum[1];
                w.t -= credit * sum[2];
                if !to_vec(*w).iter().all(|v| (0.0..=1.023).contains(v)) {
                    return false;
                }
            }
        }
        let mut qa = 0f64;
        let mut qt = 0f64;
        let mut peak = 0f64;
        let mut excess = 0f64;
        let gap = e.solid * sqrt_vol_inv * (1. + 1e-8) + 1e-14;
        for (i, (c, node)) in x.iter_mut().zip(&scratch).enumerate() {
            let g = model.diffusivity(i, 0.);
            let free = 1. - 4. * c.m;
            let lo = (free - 4. * gap).max(0.);
            let hi = (free + 4. * gap).min(1.);
            let lower = g * (0.01 + 0.99 * lo * lo * lo);
            let slope = 11.88 * g * hi * hi / node.d;
            let factor = slope * slope / (2. * lower);
            qa = qa.max(node.energy[0] * factor);
            qt = qt.max(node.energy[1] * factor);
            c.a += r * node.delta[0];
            c.b += r * node.delta[1];
            c.t += r * node.delta[2];
            let delta = c.a * c.b - 0.0225;
            peak = peak.max(c.a * c.a + c.b * c.b);
            excess = excess.max(delta.abs());
            let amount = 32. * dt * delta * if delta > 0. { free } else { 4. * c.m };
            c.a -= amount;
            c.b -= amount;
            c.m += amount;
            if ![c.a, c.b, c.t].iter().all(|v| (0.0..=1.023).contains(v))
                || !(0.0..=0.25).contains(&c.m)
            {
                return false;
            }
        }
        // Pad the monitor separately from the residual in a complete step.
        qa = qa * (1. + 1e-6) + 1e-6;
        qt = qt * (1. + 1e-6) + 1e-6;
        peak += 1e-11;
        excess += 1e-11;
        let z = r / (2. - 12. * r) * e.solid * e.solid;
        let pre = (e.solute * e.solute + z * qa).sqrt();
        let tube = pre * sqrt_vol_inv * (1. + 1e-8);
        let b = (32. * (peak.sqrt() + tube / 2.)).min(46.3);
        let c = (128. * (excess + 1.45 * tube)).min(132.);
        e.solute = (1. + 14. * dt + 2. * (dt * b).powi(2)).sqrt() * pre
            + std::f64::consts::SQRT_2 * dt * c * e.solid
            + RESIDUAL;
        e.dye = (e.dye * e.dye + z * qt).sqrt() + RESIDUAL;
        e.solid += dt * b * pre + RESIDUAL;
        e.solute *= 1. + 1e-8;
        e.solid *= 1. + 1e-8;
        e.dye *= 1. + 1e-8;
        o.attempted = e.bound() * (1. + 1e-8) + 1e-10;
        if !(0.0..=0.00999).contains(&o.attempted) {
            return false;
        }
    }
    o.rows.push(observe(p, &baths, model.inventory(x)));
    true
}
fn degree(n: usize, p: &Pulse) -> (usize, f64) {
    let k = steps(n, p);
    ((40 * k).isqrt() + 1, 0.625)
}
pub fn run(n: usize, seed: u64, ps: &[Pulse], stress: bool) -> Cost {
    assert!(n.is_multiple_of(2) && (4..=256).contains(&n) && (1..=1024).contains(&ps.len()));
    assert!(ps.iter().all(|p| p.duration > 0.
        && p.duration <= 1.
        && p.baths
            .iter()
            .flatten()
            .flat_map(|w| to_vec(*w))
            .all(|v| (0.0..=1.).contains(&v))));
    let f = prefix_len(ps);
    let model = Model::new(n, seed);
    let mut x = model.initial();
    let l = x.len();
    let mut o = Cost {
        geometry: l as u64,
        checks: (l + 512 * ps.len()) as u64,
        prefix: f,
        ..Cost::default()
    };
    let saved: usize = ps[..f]
        .iter()
        .map(|p| steps(n, p).saturating_sub(2 * degree(n, p).0 + 16))
        .sum();
    let later = ps[f..].iter().map(|p| steps(n, p)).sum::<usize>();
    let time = ps[f..].iter().map(|p| p.duration).sum::<f64>();
    let before = ps[..f].iter().map(|p| steps(n, p)).sum::<usize>();
    let decline = saved == 0
        || !matches!(n, 8 | 16 | 32)
        || f > 8
        || before > 5200
        || ps.iter().any(|p| p.duration < 1e-7)
        || (!stress && (saved < later + 8 || time > 0.080000001));

    if !decline {
        let mesh = Mesh::new(&model, n, &x);
        o.updates += l as u64;
        let mut admissible = true;
        o.checks += l as u64;
        assert!((0..l).all(|i| (0.149..=1.).contains(&model.diffusivity(i, 0.))));
        for p in &ps[..f] {
            let (d, q) = degree(n, p);
            let k = steps(n, p);
            if k <= 2 * d + 16 {
                o.advance(&model, p, &mut x, n);
                o.checks += l as u64;
                if x.iter()
                    .any(|c| c.m != 0. || ![c.a, c.b, c.t].iter().all(|v| (0.0..=1.).contains(v)))
                {
                    admissible = false;
                    break;
                }
                continue;
            }
            let mut field: Vec<V> = x
                .iter()
                .map(|c| [c.a, c.b, c.t])
                .chain(p.baths.iter().map(|b| to_vec(b.unwrap_or_default())))
                .collect();
            let w = weights(k, q, d);
            let mut scratch = [field.clone(), field.clone()];
            mesh.polynomial(
                &mut field,
                &mut scratch,
                &w,
                p.duration / k as f64 / q,
                &p.baths,
            );
            o.updates += (l * d) as u64;
            o.checks += ((d + 8) * (l + PATCHES) + 3 * k + d + 130) as u64;
            o.faces += (p.baths.iter().flatten().count() * n * n / 4 * d) as u64;
            if !field.iter().flatten().all(|v| (0.0..=1.).contains(v)) {
                admissible = false;
                break;
            }
            for (c, z) in x.iter_mut().zip(&field) {
                let [a, b, t] = *z;
                *c = Cell { a, b, t, m: 0. };
            }
            let spent = std::array::from_fn(|j| {
                p.baths[j].map(|_| {
                    let [a, b, t] = field[l + j];
                    Water { a, b, t }
                })
            });
            o.rows.push(observe(p, &spent, model.inventory(&x)));
            o.accelerated += 1;
            o.degree += d;
            o.regular += k;
        }
        let mut e = Error {
            solute: PRELOAD_ERROR + ENTRY,
            dye: PRELOAD_ERROR + ENTRY,
            solid: 0.,
        };
        if admissible
            && ps[f..]
                .iter()
                .all(|p| suffix(&model, &mesh, &mut x, p, &mut e, &mut o))
        {
            o.bound = e.bound() * (1. + 1e-8) + 1e-10;
            return o;
        }
        o.restart = true;
        o.accelerated = 0;
        o.rows.clear();
        o.checks += l as u64;
        x.fill(Cell::default());
    }
    for p in ps {
        o.advance(&model, p, &mut x, n);
    }
    o
}
