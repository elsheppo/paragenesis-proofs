//! Accumulate a global error budget through a sequence of bath replacements.
//! Frozen mobility is only a predictor. The reference remains fully reactive.
use super::{steps, Cell, Model, Pulse, Row};
use causal_matter::mineral::{Water, PATCHES};
type V = [f64; 3];
type Baths = [Option<Water>; PATCHES];

#[derive(Default)]
pub struct Cost {
    pub rows: Vec<Row>,
    pub updates: u64,
    pub checks: u64,
    pub geometry: u64,
    pub faces: u64,
    pub prefix: usize,
    pub degree: usize,
    pub accepted: bool,
    pub bound: f64,
    pub anchor_m: f64,
    pub changes: f64,
    pub transport: f64,
    pub polynomial: f64,
}
fn to_vec(w: Water) -> V {
    [w.a, w.b, w.t]
}
fn state(c: Cell) -> V {
    [c.a, c.b, c.t]
}
fn exposed(n: usize, p: &Pulse) -> u64 {
    (n * n / 4 * p.baths.iter().flatten().count()) as u64
}
fn row(p: &Pulse, baths: &Baths, c: Cell) -> Row {
    let mut out = [0.; 76];
    for (j, (fresh, spent)) in p.baths.iter().zip(baths).enumerate() {
        if let (Some(a), Some(b)) = (fresh, spent) {
            for s in 0..3 {
                out[3 * j + s] = to_vec(*a)[s] - to_vec(*b)[s];
            }
        }
    }
    out[72..].copy_from_slice(&[c.a, c.b, c.t, 4. * c.m]);
    out
}
fn all(n: usize, model: &Model, ps: &[Pulse], mut o: Cost) -> Cost {
    let len = n.pow(3) as u64;
    o.checks += len;
    let mut x = model.initial();
    o.rows.clear();
    o.bound = 0.;
    o.accepted = false;
    o.changes = 0.;
    o.transport = 0.;
    o.polynomial = 0.;
    for p in ps {
        let r = model.advance(&mut x, p);
        o.checks += 4 * len;
        o.updates += len * r.substeps as u64;
        o.faces += r.substeps as u64 * exposed(n, p);
        o.rows.push(row(p, &r.spent, r.inventory));
    }
    o
}

// Cosine-series probabilities. Clenshaw reads them from high degree to zero.
fn coefficients(k: usize, tol: f64) -> (Vec<f64>, f64) {
    let mut p = 1.;
    for i in 1..=k.div_ceil(2) {
        p *= 1. - 0.5 / i as f64;
    }
    let mut w = vec![1.];
    let mut j = k % 2;
    loop {
        if j > 0 {
            w.resize(j + 1, 0.);
            w[j] = 2. * p;
            w[0] -= w[j];
        }
        let tail = p * (k - j) as f64 / (j + 1) as f64;
        if tail <= tol {
            return (w, tail);
        }
        p *= (k - j) as f64 / (k + j + 2) as f64;
        j += 2;
    }
}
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

fn norm_bound(x: &[Cell], b: &Baths, later: &[Pulse]) -> V {
    // Sum of squared deviations for the initial cells and each fresh bath.
    let mut mean = [0.; 3];
    let mut squares = [0.; 3];
    let mut vol = 0.;
    let mut add = |u: V, w: f64| {
        vol += w;
        for s in 0..3 {
            let d = u[s] - mean[s];
            mean[s] += w / vol * d;
            squares[s] += w * d * (u[s] - mean[s]);
        }
    };
    for c in x {
        add(state(*c), 1. / x.len() as f64);
    }
    for w in b
        .iter()
        .flatten()
        .chain(later.iter().flat_map(|p| p.baths.iter().flatten()))
    {
        add(to_vec(*w), 0.05);
    }
    squares.map(|s| s.max(0.).sqrt())
}
fn slope(m: f64) -> f64 {
    let u = 1. - 4. * m;
    if u <= 0.273 {
        30.
    } else {
        11.88 * u * u / (0.01 + 0.99 * u * u * u)
    }
}
struct Block {
    dt: f64,
    weights: Vec<f64>,
}
fn plan(n: usize, x: &[Cell], b: &Baths, ps: &[Pulse], o: &mut Cost) -> Option<Vec<Block>> {
    let norm = norm_bound(x, b, &ps[1..]);
    let mut caps = [0f64; 2];
    let mut m = 0f64;
    for c in x {
        caps[0] = caps[0].max(c.a);
        caps[1] = caps[1].max(c.b);
        m = m.max(c.m);
    }
    o.checks += 2 * x.len() as u64 + ps.len() as u64 * 64;
    let mut up = 0f64;
    let mut down = 0f64;
    let mut blocks = vec![];
    let mut amplitude = 0f64;
    let mut trunc = 0.;
    for (j, p) in ps.iter().enumerate() {
        let baths = if j == 0 { b } else { &p.baths };
        for w in baths.iter().flatten() {
            caps[0] = caps[0].max(w.a);
            caps[1] = caps[1].max(w.b);
        }
        let total = steps(n, p);
        let dt = p.duration / total as f64;
        let k = if j == 0 { total - o.prefix } else { total };
        let mut sum = 0.;
        for _ in 0..k {
            o.checks += 1;
            let shift = up.max(down);
            if shift >= 0.0025 {
                return None;
            }
            let eta = 2. * (0.5 * slope(m) * shift).sinh();
            sum += eta * eta;
            let gain = dt * 32. * (caps[0] * caps[1] - 0.0225).max(0.);
            let loss = dt * 2.88 * m;
            m = (m + gain).min(0.25);
            up += gain;
            down += loss;
            for a in &mut caps {
                *a = (*a + loss).min(1.023);
            }
        }
        amplitude = amplitude.max((sum / k as f64).sqrt());
        let (weights, tail) = coefficients(k, 0.00015 / ps.len() as f64);
        o.checks += (k + 3) as u64;
        trunc += 2. * tail;
        blocks.push(Block { dt, weights });
    }
    o.changes = up.max(down);
    o.transport = amplitude / 0.8;
    o.polynomial = trunc;
    let dual = 1. / 0.05f64.sqrt();
    let a = (o.transport + trunc) * dual;
    o.bound = (4. * o.changes)
        .max(o.changes + a * norm[0].max(norm[1]))
        .max(a * norm[2]);
    (o.bound <= 0.00999).then_some(blocks)
}
fn solve(
    n: usize,
    x: &[Cell],
    w: &Baths,
    ps: &[Pulse],
    blocks: &[Block],
    model: &Model,
    o: &mut Cost,
) {
    let mesh = Mesh::new(model, n, x);
    let len = x.len();
    o.updates += len as u64;
    let mut field: Vec<_> = x.iter().map(|c| state(*c)).chain([[0.; 3]; 24]).collect();
    let mut work = [field.clone(), field.clone()];
    o.checks += 3 * field.len() as u64;
    for (j, (p, block)) in ps.iter().zip(blocks).enumerate() {
        let baths = if j == 0 { w } else { &p.baths };
        for (i, b) in baths.iter().enumerate() {
            field[len + i] = to_vec(b.unwrap_or_default());
        }
        let d = block.weights.len() - 1;
        mesh.polynomial(&mut field, &mut work, &block.weights, block.dt, baths);
        o.updates += (d * len) as u64;
        o.faces += exposed(n, p) * d as u64;
        o.degree += d;
        o.checks += ((d + 2) * (len + PATCHES) + len) as u64;
        let mut totals = [0.; 3];
        for cell in &field[..len] {
            for s in 0..3 {
                totals[s] += cell[s];
            }
        }
        let spent = std::array::from_fn(|i| {
            baths[i].map(|_| {
                let [a, b, t] = field[len + i];
                Water { a, b, t }
            })
        });
        let [a, b, t] = totals.map(|s| s / len as f64);
        o.rows.push(row(
            p,
            &spent,
            Cell {
                a,
                b,
                t,
                m: o.anchor_m,
            },
        ));
    }
}

// Keep paid segments after a failed guard. Inputs that cannot be continued
// through the fresh-bath API get a fully charged replay from clean.
// Positive durations and finite inputs are validated before taking any step.
pub fn run(n: usize, seed: u64, ps: &[Pulse]) -> Cost {
    assert!(n.is_multiple_of(2) && (4..=256).contains(&n) && (1..=1024).contains(&ps.len()));
    assert!(ps.iter().all(|p| p.duration > 0.
        && p.duration <= 1.
        && p.baths
            .iter()
            .flatten()
            .flat_map(|w| to_vec(*w))
            .all(|s| (0.0..=1.).contains(&s))));
    let model = Model::new(n, seed);
    let mut x = model.initial();
    let len = x.len() as u64;
    let mut o = Cost {
        geometry: len,
        checks: len + 512 * ps.len() as u64,
        ..Cost::default()
    };
    if let Some(blocks) = plan(n, &x, &ps[0].baths, ps, &mut o) {
        solve(n, &x, &ps[0].baths, ps, &blocks, &model, &mut o);
        o.accepted = true;
        return o;
    }
    let p = &ps[0];
    let k = steps(n, p);
    if k <= 60 || p.baths.iter().flatten().any(|w| w.a.max(w.b) > 0.3) {
        return all(n, &model, ps, o);
    }
    let dt = p.duration / k as f64;
    let mut w = p.baths;
    for stop in [k.div_ceil(4), (5 * k).div_ceil(12), (5 * k).div_ceil(8), k] {
        o.checks += 160;
        if w.iter()
            .flatten()
            .flat_map(|v| to_vec(*v))
            .any(|v| !(0.0..=1.).contains(&v))
        {
            return all(n, &model, ps, o);
        }
        let batch = stop - o.prefix;
        let mut sub = Pulse {
            duration: dt * batch as f64,
            baths: w,
        };
        for _ in 0..4 {
            if steps(n, &sub) == batch {
                break;
            }
            sub.duration = if steps(n, &sub) > batch {
                sub.duration.next_down()
            } else {
                sub.duration.next_up()
            };
        }
        assert_eq!(steps(n, &sub), batch);
        let r = model.advance(&mut x, &sub);
        o.prefix = stop;
        o.faces += batch as u64 * exposed(n, p);
        o.updates += len * batch as u64;
        o.checks += 4 * len;
        o.anchor_m = r.inventory.m;
        w = r.spent;
        if stop == k {
            o.bound = 0.;
            o.changes = 0.;
            o.polynomial = 0.;
            o.transport = 0.;
            o.rows.push(row(p, &w, r.inventory));
            for p in &ps[1..] {
                let r = model.advance(&mut x, p);
                o.checks += 4 * len;
                o.updates += len * r.substeps as u64;
                o.faces += r.substeps as u64 * exposed(n, p);
                o.rows.push(row(p, &r.spent, r.inventory));
            }
            return o;
        }
        if let Some(blocks) = plan(n, &x, &w, ps, &mut o) {
            solve(n, &x, &w, ps, &blocks, &model, &mut o);
            o.accepted = true;
            return o;
        }
    }
    unreachable!()
}
