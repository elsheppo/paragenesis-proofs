//! Early transport powers with a bound through subsequent active exposures.
//! The error estimate is for exact operations. See PREPARATION.md for the
//! separate conditioning diagnostic and the restricted precision gate.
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

// Return log of a bound for endpoint amplification over the nonlinear part.
// X encloses both the combined reactant L2 derivative and tracer L2 derivative.
// Rescale the two coordinates together. M is the derivative in physical solid.
fn log_gain(n: usize, ps: &[Pulse]) -> f64 {
    let mut scale = 0.;
    let (mut x, mut m) = (1f64, 0f64);
    for p in ps {
        let k = steps(n, p);
        let dt = p.duration / k as f64;
        let l = dt * (n * n) as f64;
        // Weight the solid tangent by max(1,tau/max(free,filled)).
        let tau = 1. - 132. / (10 * n * n + 256) as f64;
        let z = 896. / (tau * tau) * l / (2. - 12. * l);
        let a = (1. + 14. * dt + 4300. * dt * dt).sqrt();
        for _ in 0..k {
            let y = (x * x + z * m * m).sqrt();
            x = a * y + 187. * dt * m;
            m += 46.3 * dt * y;
            if x.max(m) > 1e80 {
                x /= 1e80;
                m /= 1e80;
                scale += 1e80f64.ln();
            }
        }
    }
    scale + (20f64.sqrt() * x).max(4. * m).ln()
}

// Fourier weights of the k-fold lazy walk. Recur backwards for positive
// ratios rather than evaluating a difference of large factorials.
fn weights(k: usize, q: f64, d: usize) -> Vec<f64> {
    assert!((1..k).contains(&d));
    let mut r = vec![0.; k + 2];
    for j in (1..=k).rev() {
        r[j] = (k - j + 1) as f64 / (2. * j as f64 * (1. - q) / q + (k + j + 1) as f64 * r[j + 1]);
    }
    let (mut mass, mut a, mut tail) = (1., 2., 0.);
    let mut w = vec![1.];
    for (j, ratio) in r[1..=k].iter().enumerate() {
        a *= ratio;
        mass += a;
        if j < d {
            w.push(a);
        } else {
            tail += a;
        }
    }
    w[0] += tail;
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
    pub log10_gain: f64,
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
pub fn run(n: usize, seed: u64, ps: &[Pulse], guard: bool) -> Cost {
    assert!(n.is_multiple_of(2) && (4..=256).contains(&n) && (1..=1024).contains(&ps.len()));
    assert!(ps.iter().all(|p| p.duration > 0.
        && p.duration <= 1.
        && p.baths
            .iter()
            .flatten()
            .flat_map(|w| to_vec(*w))
            .all(|v| (0.0..=1.0).contains(&v))));
    let f = prefix_len(ps);
    let model = Model::new(n, seed);
    let mut x = model.initial();
    let l = x.len();
    let total = ps[f..].iter().map(|p| steps(n, p)).sum::<usize>();
    let log = log_gain(n, &ps[f..]);
    let mut o = Cost {
        geometry: l as u64,
        checks: (l + 512 * ps.len() + total) as u64,
        log10_gain: log / std::f64::consts::LN_10,
        prefix: f,
        ..Cost::default()
    };
    let mut mesh = None;
    let mut limit = 0.;
    for p in &ps[..f] {
        let k = steps(n, p);
        let dt = p.duration / k as f64;
        let q = (6. * (n * n) as f64 * dt).max(1. / 3.);
        let variance = 2. * k as f64 * q;
        // Each polynomial contributes <= 4 sqrt(2.2) exp(-d² / variance)
        // to the incoming volume norm of either transported quantity.
        let d = (variance * (log + (6. * f as f64 / 0.004).ln()))
            .sqrt()
            .ceil() as usize;
        // Second, stricter mode budgets an additional 1e-10 incoming norm
        // at the hand-off. Neither mode purports to prove binary64 roundoff.
        if 2 * d + 16 >= k || log > 560. || (guard && log > (5e7f64).ln()) {
            o.advance(&model, p, &mut x, n);
            continue;
        }
        let mesh = mesh.get_or_insert_with(|| {
            o.updates += l as u64;
            Mesh::new(&model, n, &x)
        });
        let mut field: Vec<V> = x
            .iter()
            .map(|c| [c.a, c.b, c.t])
            .chain(p.baths.iter().map(|b| to_vec(b.unwrap_or_default())))
            .collect();
        let w = weights(k, q, d);
        let mut scratch = [field.clone(), field.clone()];
        mesh.polynomial(&mut field, &mut scratch, &w, dt / q, &p.baths);
        o.updates += (l * d) as u64;
        o.checks += ((d + 5) * (l + PATCHES) + 2 * k + d + 2 * l + 128) as u64;
        o.faces += (p.baths.iter().flatten().count() * n * n / 4 * d) as u64;
        let spent = std::array::from_fn(|j| {
            p.baths[j].map(|_| {
                let [a, b, t] = field[l + j];
                Water { a, b, t }
            })
        });
        // An inadmissible polynomial is never used for a subsequent solve.
        if !field.iter().flatten().all(|v| (0.0..=1.).contains(v)) {
            o.restart = true;
            o.bound = 0.;
            o.rows.clear();
            o.checks += l as u64;
            x.fill(Cell::default());
            for p in ps {
                o.advance(&model, p, &mut x, n);
            }
            return o;
        }
        for (c, z) in x.iter_mut().zip(&field) {
            let [a, b, t] = *z;
            *c = Cell { a, b, t, m: 0. };
        }
        o.rows.push(observe(p, &spent, model.inventory(&x)));
        o.accelerated += 1;
        o.degree += d;
        o.regular += k;
        limit += 6. * (log - (d * d) as f64 / variance).exp();
    }
    o.bound = limit;
    assert!(o.bound <= 0.00401);
    for p in &ps[f..] {
        o.advance(&model, p, &mut x, n);
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn walk_coefficients_and_rescaling() {
        for q in [1. / 3., 0.46, 0.6] {
            for k in [2usize, 5, 17, 63, 256] {
                let w = weights(k, q, k - 1);
                assert!((w.iter().sum::<f64>() - 1.).abs() < 2e-14);
                for z in [-1., -0.5, 0., 0.1, 0.91, 1.] {
                    let mut t = 1.;
                    let mut u = z;
                    let mut approx = w[0];
                    for b in &w[1..] {
                        approx += b * u;
                        (t, u) = (u, 2. * z * u - t);
                    }
                    let truth = (1. - q + q * z).powi(k as i32);
                    assert!((truth - approx).abs() <= 4. * (0.5 * q).powi(k as i32) + 1e-13);
                }
            }
        }
    }
    #[test]
    fn charge_the_strict_decline() {
        let (seed, ps) = super::super::control(1);
        let o = run(16, seed, &ps, true);
        assert_eq!(o.accelerated, 0);
        assert_eq!(
            o.updates,
            16u64.pow(3) * ps.iter().map(|p| steps(16, p) as u64).sum::<u64>()
        );
    }
}
