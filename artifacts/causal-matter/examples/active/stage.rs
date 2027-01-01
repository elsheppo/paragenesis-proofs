//! Stabilized polynomials for an interval of k discrete Euler maps.
//! The macro step approximates F^k, where the one-step difference is F - I.
use causal_matter::mineral::{Model, Pulse, PATCHES};
pub type V = [f64; 4];
pub type Row = [f64; 76];
pub fn steps(n: usize, p: &Pulse) -> usize {
    (p.duration * (10 * n * n + 256) as f64).ceil() as usize
}
pub fn filled(n: usize) -> Vec<V> {
    vec![[0.; 4]; n * n * n + PATCHES]
}
pub struct Domain {
    pub n: usize,
    pub g: Vec<f64>,
    pub sides: [Vec<usize>; PATCHES],
    pub d: Vec<f64>,
}
pub fn install(x: &mut [V], p: &Pulse) {
    let l = x.len() - PATCHES;
    for (v, b) in x[l..].iter_mut().zip(p.baths) {
        *v = b.map_or([0.; 4], |w| [w.a, w.b, w.t, 0.]);
    }
}
pub fn observe(x: &[V], p: &Pulse) -> Row {
    let l = x.len() - PATCHES;
    let mut row = [0.; 76];
    for (i, b) in p.baths.iter().enumerate() {
        if let Some(v) = b {
            for (s, q) in [v.a, v.b, v.t].iter().enumerate() {
                row[3 * i + s] = q - x[l + i][s]
            }
        }
    }
    for c in &x[..l] {
        for j in 0..4 {
            row[72 + j] += c[j]
        }
    }
    for v in &mut row[72..] {
        *v /= l as f64
    }
    row[75] *= 4.;
    row
}
#[inline]
pub fn mobility(g: f64, m: f64) -> f64 {
    let u = (1. - 4. * m).clamp(0., 1.);
    g * (0.01 + 0.99 * u * u * u)
}
impl Domain {
    pub fn new(n: usize, seed: u64) -> Self {
        let model = Model::new(n, seed);
        let l = n * n * n;
        let sides = std::array::from_fn(|p| {
            let axis = p / 8;
            let [v, w] = [[1, 2], [0, 2], [0, 1]][axis];
            let mut ids = Vec::with_capacity(n * n / 4);
            let mut c = [0; 3];
            c[axis] = p / 4 % 2 * (n - 1);
            for j in 0..n / 2 {
                for i in 0..n / 2 {
                    c[v] = i + (p % 2) * (n / 2);
                    c[w] = j + ((p / 2) % 2) * (n / 2);
                    ids.push((c[2] * n + c[1]) * n + c[0]);
                }
            }
            ids
        });
        Self {
            n,
            g: (0..l).map(|i| model.diffusivity(i, 0.)).collect(),
            sides,
            d: vec![0.; l],
        }
    }
    // one difference on cells and finite baths, each face credited and debited jointly
    pub fn eval(&mut self, x: &[V], p: &Pulse, dt: f64, y: &mut [V]) {
        let n = self.n;
        let l = self.g.len();
        let q = dt * (n * n) as f64;
        for (i, d) in self.d.iter_mut().enumerate() {
            *d = mobility(self.g[i], x[i][3]);
        }
        y.fill([0.; 4]);
        let mut edge = |i: usize, j: usize| {
            let a = self.d[i];
            let b = self.d[j];
            let k = q * 2. * a * b / (a + b);
            for s in 0..3 {
                let r = k * (x[j][s] - x[i][s]);
                y[i][s] += r;
                y[j][s] -= r;
            }
        };
        for z in 0..n {
            for v in 0..n {
                let i = (z * n + v) * n;
                for j in i..i + n - 1 {
                    edge(j, j + 1)
                }
                if v + 1 < n {
                    for j in i..i + n {
                        edge(j, j + n)
                    }
                }
                if z + 1 < n {
                    for j in i..i + n {
                        edge(j, j + n * n)
                    }
                }
            }
        }
        for (j, ids) in self.sides.iter().enumerate() {
            if p.baths[j].is_none() {
                continue;
            }
            let b = l + j;
            let mut sums = [0.; 3];
            for &i in ids {
                let d = self.d[i];
                let k = q * 2. * d / (1. + 0.25 * n as f64 * d);
                for s in 0..3 {
                    let r = k * (x[b][s] - x[i][s]);
                    y[i][s] += r;
                    sums[s] += r
                }
            }
            for (s, r) in sums.iter().enumerate() {
                y[b][s] = -r / (l as f64 * 0.05)
            }
        }
        for (c, r) in x.iter().zip(y.iter_mut()).take(l) {
            let e = (c[0] + r[0]) * (c[1] + r[1]) - 0.0225;
            let f = (4. * c[3]).clamp(0., 1.);
            let w = dt * 32. * e * if e >= 0. { 1. - f } else { f };
            r[3] = w;
            r[0] -= w;
            r[1] -= w;
        }
    }
}
#[derive(Clone, Copy)]
pub struct Mix {
    mu: f64,
    nu: f64,
    tau: f64,
    cor: f64,
}
pub fn recurrence(k: usize) -> Vec<Mix> {
    if k == 1 {
        return vec![];
    }
    let s = ((3.2 * k as f64).sqrt().ceil() as usize).max(2);
    let w = 1. + 2. / (s * s) as f64;
    let mut cheb = vec![[1., 0., 0.], [w, 1., 0.]];
    for j in 2..=s {
        let [a, b, c] = cheb[j - 1];
        let [x, y, z] = cheb[j - 2];
        cheb.push([
            2. * w * a - x,
            2. * (a + w * b) - y,
            2. * (2. * b + w * c) - z,
        ]);
    }
    let d = (k - 1) as f64 * cheb[s][1] / cheb[s][2];
    let mut b = vec![1., d.recip()];
    let mut coeff = vec![];
    for j in 2..=s {
        b.push((1. + d * cheb[j][2] / cheb[j][1]) / (d * cheb[j][1]));
        let tau = 2. * d * b[j] / b[j - 1];
        coeff.push(Mix {
            mu: 2. * w * b[j] / b[j - 1],
            nu: -b[j] / b[j - 2],
            tau,
            cor: tau * (b[j - 1] * cheb[j - 1][0] - 1.),
        });
    }
    coeff
}
pub struct Scratch {
    pub prev: Vec<V>,
    pub older: Vec<V>,
    pub initial: Vec<V>,
    pub delta: Vec<V>,
}
impl Scratch {
    pub fn new(n: usize) -> Self {
        Self {
            prev: filled(n),
            older: filled(n),
            initial: filled(n),
            delta: filled(n),
        }
    }
    // prev is the answer. caller swaps with start after all inspections
    pub fn advance(&mut self, grid: &mut Domain, p: &Pulse, dt: f64, start: &[V], mix: &[Mix]) {
        grid.eval(start, p, dt, &mut self.initial);
        for (i, x) in start.iter().enumerate() {
            self.older[i] = *x;
            for (s, &v) in x.iter().enumerate() {
                self.prev[i][s] = v + self.initial[i][s];
            }
        }
        for &Mix { mu, nu, tau, cor } in mix {
            grid.eval(&self.prev, p, dt, &mut self.delta);
            for (i, x) in start.iter().enumerate() {
                for (s, &q) in x.iter().enumerate() {
                    self.older[i][s] = q
                        + mu * (self.prev[i][s] - q)
                        + nu * (self.older[i][s] - q)
                        + tau * self.delta[i][s]
                        + cor * self.initial[i][s];
                }
            }
            std::mem::swap(&mut self.prev, &mut self.older);
        }
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn moments_of_the_discrete_map() {
        for k in [1usize, 4, 32, 96, 128, 256, 512, 1024] {
            let mut old = [0., 0.];
            let mut x = [1., 0.];
            for m in recurrence(k) {
                let u = [
                    m.mu * x[0] + m.nu * old[0] + m.tau + m.cor,
                    m.mu * x[1] + m.nu * old[1] + m.tau * x[0],
                ];
                old = x;
                x = u;
            }
            assert!(
                (x[0] - k as f64).abs() < 1e-7 && (x[1] - (k * (k - 1) / 2) as f64).abs() < 1e-6
            );
        }
    }
}
