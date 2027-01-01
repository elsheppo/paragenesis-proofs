//! Unreduced dynamics. Eliminate live cells from A to B, retaining both
//! shared reservoirs to the end. A break splits the chain into fragments.
#[derive(Debug, Clone)]
pub struct Model {
    pub m: usize,
    pub k: usize,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub z: Vec<f64>,
}
#[derive(Debug, Clone)]
pub struct Bath {
    pub k: usize,
    pub m: usize,
    pub live: Vec<bool>,
    /// Concentrations in row-major order then A and B.
    pub fluid: Vec<f64>,
    /// Newly precipitated masses in the same order.
    pub deposit: Vec<f64>,
    pub trapped: f64,
    /// Terminal volumes in units of the total chain volume.
    pub storage: [f64; 2],
}
impl Model {
    pub fn start(&self, shared: bool) -> Bath {
        self.loaded(shared, 1.)
    }
    pub fn loaded(&self, shared: bool, hot: f64) -> Bath {
        self.reservoirs(shared, hot, [1.; 2])
    }
    pub fn reservoirs(&self, shared: bool, hot: f64, storage: [f64; 2]) -> Bath {
        assert!(storage.iter().all(|v| (1.0..=2.).contains(v)));
        assert!((0.0..=1.).contains(&hot));
        let (m, k) = (self.m, self.k);
        assert!(m > 0 && k > 0);
        let n = m * k;
        assert_eq!((self.x.len(), self.y.len(), self.z.len()), (n, n, m));
        assert!(self
            .x
            .iter()
            .chain(&self.y)
            .chain(&self.z)
            .all(|x| (0.0..=1.).contains(x)));
        let shift = if shared {
            (self.z.iter().sum::<f64>() / m as f64 - 0.5) * 0.125
        } else {
            0.
        };
        let fluid = self
            .y
            .iter()
            .copied()
            .chain([hot, 1. - hot])
            .map(|v| 1. + (v - 0.5) * 0.125 + shift)
            .collect();
        Bath {
            k,
            m,
            fluid,
            live: vec![true; n],
            deposit: vec![0.; n + 2],
            trapped: 0.,
            storage,
        }
    }
}
#[derive(Clone, Copy, Default)]
struct Back {
    left: f64,
    right: f64,
    intercept: f64,
}
impl Bath {
    pub fn paths(&self) -> usize {
        self.live
            .chunks_exact(self.k)
            .filter(|r| r.iter().all(|v| *v))
            .count()
    }
    pub fn mass(&self) -> f64 {
        let n = self.m * self.k;
        self.trapped
            + self.deposit.iter().sum::<f64>()
            + self.fluid[..n].iter().sum::<f64>()
            + n as f64 * (self.storage[0] * self.fluid[n] + self.storage[1] * self.fluid[n + 1])
    }
    // Solve (d V + L) c = rhs, using unit conductance. For a tracer use
    // rhs = d e_A. Otherwise use rhs = V c_previous.
    fn solve(&self, d: f64, label: bool) -> Vec<f64> {
        let n = self.k * self.m;
        let [va, vb] = self.storage.map(|v| v * n as f64);
        let mut back = vec![Back::default(); n];
        let (mut da, mut db, mut link) = (d * va, d * vb, 0.);
        let (mut a, mut b) = if label {
            (d, 0.)
        } else {
            (va * self.fluid[n], vb * self.fluid[n + 1])
        };
        for start in (0..n).step_by(self.k) {
            let (mut g, mut extra, mut incoming) = (1., 0., 0.);
            for (i, cell) in back.iter_mut().enumerate().skip(start).take(self.k) {
                if !self.live[i] {
                    (g, extra, incoming) = (0., 0., 0.);
                    continue;
                }
                let end = i + 1 == start + self.k;
                let h = if end || self.live[i + 1] { 1. } else { 0. };
                let shunt = d + extra;
                let rhs = incoming + if label { 0. } else { self.fluid[i] };
                let pivot = shunt + g + h;
                *cell = Back {
                    left: g / pivot,
                    right: h / pivot,
                    intercept: rhs / pivot,
                };
                da += g * shunt / pivot;
                a += g * rhs / pivot;
                g = g * h / pivot;
                extra = h * shunt / pivot;
                incoming = h * rhs / pivot;
                if end {
                    db += extra;
                    b += incoming;
                    link += g;
                }
            }
        }
        let det = da * db + (da + db) * link;
        let mut u = vec![0.; n + 2];
        u[n] = (a * db + link * (a + b)) / det;
        u[n + 1] = (b * da + link * (a + b)) / det;
        for (r, row) in back.chunks_exact(self.k).enumerate() {
            let mut right = u[n + 1];
            for (j, v) in row.iter().enumerate().rev() {
                right = v.intercept + v.left * u[n] + v.right * right;
                u[r * self.k + j] = right;
            }
        }
        u
    }
    /// Update chemistry and optionally let the new precipitate occlude passages.
    pub fn tick(&mut self, x: &[f64], occlude: bool) {
        self.react(x, occlude, &[]);
    }
    /// Public, row-specific offset to the closure height at the A entrance.
    pub fn grow_marked(&mut self, x: &[f64], offsets: &[f64]) {
        assert_eq!(offsets.len(), self.m);
        assert!(offsets.iter().all(|d| d.abs() <= super::W));
        self.react(x, true, offsets);
    }
    fn react(&mut self, x: &[f64], occlude: bool, offsets: &[f64]) {
        let n = self.m * self.k;
        assert_eq!(x.len(), n);
        self.fluid = self.solve(2., false);
        for (i, (v, y)) in self.fluid.iter_mut().zip(&mut self.deposit).enumerate() {
            *y += *v
                * if i < n {
                    1.
                } else {
                    self.storage[i - n] * n as f64
                };
            let extra = if !offsets.is_empty() && i < n && i % self.k == 0 {
                offsets[i / self.k]
            } else {
                0.
            };
            if i < n && occlude && self.live[i] && x[i] + *y >= 9. / 8. + extra {
                self.live[i] = false;
                self.trapped += *v;
                *v = 0.;
            }
        }
    }
    /// Separate unit tracer pulse after growth. Return masses at all sites.
    pub fn pulse(&self) -> Vec<f64> {
        let n = self.m * self.k;
        let dt =
            6. * ((1. + self.storage[0] + self.storage[1]) * n as f64) * (3. * self.k as f64 + 1.);
        let mut u = self.solve(1. / dt, true);
        for (v, f) in u[n..].iter_mut().zip(self.storage) {
            *v *= f * n as f64;
        }
        u
    }
}
