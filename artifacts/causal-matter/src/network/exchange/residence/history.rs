//! Numerical checks for HISTORY.md. Positive memory compression and a
//! separate quantized realization. Floating-point probes, no certificates.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Channel {
    Common,
    Differential,
}
impl Channel {
    fn parity(self) -> usize {
        usize::from(self == Self::Differential)
    }
    fn mass(self) -> f64 {
        if self == Self::Common {
            0.5
        } else {
            1. / 6.
        }
    }
    pub fn log_scale(self, sigma: f64, j: usize) -> f64 {
        let m = 2 * j + self.parity();
        let fact = |d| (1..=d).map(|i| (i as f64).log2()).sum::<f64>();
        (2 * j + 1) as f64 * sigma.log2()
            + if self == Self::Common { -1. } else { 1. }
            + 2. * fact(m)
            - fact(2 * m)
            - fact(2 * m + 1)
    }
    /// Fredholm determinant of 1+sigma*K restricted to this parity.
    pub fn determinant(self, sigma: f64) -> f64 {
        let r = 0.5 * sigma.sqrt();
        if self == Self::Common {
            r.cosh()
        } else {
            r.sinh() / r
        }
    }
}
#[derive(Clone)]
struct Tri {
    a: Vec<f64>,
    b: Vec<f64>,
}
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}
fn normalize(x: &mut [f64]) -> f64 {
    let r = dot(x, x).sqrt();
    assert!(r.is_finite() && r > 0.);
    for v in x {
        *v /= r;
    }
    r
}
impl Tri {
    // Inverse Dirichlet Laplacian in alternating shifted Legendre basis.
    fn green(side: Channel, sigma: f64, n: usize) -> Self {
        let mut a = vec![];
        let mut b = vec![];
        for j in 0..n {
            let t = (4 * j + 2 * side.parity() + 1) as f64;
            a.push(sigma / (4. * t) * (1. / (t + 2.) + if j > 0 { 1. / (t - 2.) } else { 0. }));
            if j + 1 < n {
                b.push(sigma / (4. * (t + 2.) * (t * (t + 4.)).sqrt()));
            }
        }
        Self { a, b }
    }
    fn apply(&self, x: &[f64]) -> Vec<f64> {
        let mut z: Vec<_> = x.iter().zip(&self.a).map(|(u, v)| u * v).collect();
        for (j, &r) in self.b.iter().enumerate() {
            z[j] += r * x[j + 1];
            z[j + 1] += r * x[j];
        }
        z
    }
    fn solve(&self, rhs: &[f64], sign: f64) -> Vec<f64> {
        // (I + sign * self)^{-1}, SPD throughout the admitted range.
        let mut d: Vec<_> = self.a.iter().map(|&a| 1. + sign * a).collect();
        let mut x = rhs.to_vec();
        for (i, &v) in self.b.iter().enumerate() {
            let m = sign * v / d[i];
            d[i + 1] -= m * sign * v;
            x[i + 1] -= m * x[i];
        }
        for i in (0..x.len()).rev() {
            if i < self.b.len() {
                x[i] -= sign * self.b[i] * x[i + 1]
            }
            x[i] /= d[i];
        }
        x
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Measure {
    /// Lagged flux weights.
    Flux,
    /// Equilibrium storage weights.
    Capacity,
}
#[derive(Clone)]
pub struct Chain {
    jac: Tri,
    pub channel: Channel,
    pub measure: Measure,
    pub mass: f64,
}
impl Chain {
    /// Fully reorthogonalized reduction of the fractionally transformed
    /// Green operator. The exterior truncation can be doubled independently.
    pub fn new(channel: Channel, sigma: f64, measure: Measure, d: usize, pad: usize) -> Self {
        assert!((1e-8..=1.).contains(&sigma) && (1..=256).contains(&d) && (4..=512).contains(&pad));
        let k = Tri::green(channel, sigma, d + pad);
        let mut u = vec![0.; d + pad];
        u[0] = (sigma * channel.mass()).sqrt();
        if measure == Measure::Flux {
            u = k.solve(&u, 1.)
        }
        let mass = normalize(&mut u).powi(2);
        let mut basis = vec![u];
        let mut a = vec![];
        let mut b = vec![];
        for j in 0..d {
            let v = &basis[j];
            let mut y = k.solve(&k.apply(v), 1.);
            a.push(dot(&y, v));
            if j + 1 == d {
                break;
            }
            for _ in 0..2 {
                for w in &basis {
                    let c = dot(&y, w);
                    for (s, t) in y.iter_mut().zip(w) {
                        *s -= c * t
                    }
                }
            }
            b.push(normalize(&mut y));
            basis.push(y);
        }
        Self {
            jac: Tri { a, b },
            channel,
            measure,
            mass,
        }
    }
    pub fn log_norm(&self, j: usize) -> f64 {
        self.mass.log2() + 2. * self.jac.b[..j].iter().map(|x| x.log2()).sum::<f64>()
    }
    /// Moment via paths from and back to the first index.
    pub fn moment(&self, k: usize) -> f64 {
        let mut x = vec![0.; self.jac.a.len()];
        x[0] = self.mass;
        for _ in 0..k {
            x = self.jac.apply(&x);
        }
        x[0]
    }
    /// Base-2 log of the finite-order minimax term d_j ||S_j||_1/|p_j(-1)|.
    /// Excludes the common factor of height/2.
    pub fn log_box_scale(&self, j: usize) -> f64 {
        assert!(self.measure == Measure::Flux && j < self.jac.a.len());
        let det = |sign: f64| {
            let mut pivot = 1.;
            let mut total = 0.;
            for i in 0..j {
                pivot = 1. + sign * self.jac.a[i]
                    - if i == 0 {
                        0.
                    } else {
                        self.jac.b[i - 1].powi(2) / pivot
                    };
                total += pivot.log2();
            }
            total
        };
        let mut rhs = vec![0.; self.jac.a.len()];
        rhs[j] = 1.;
        self.log_norm(j) + self.jac.solve(&rhs, -1.)[j].log2() - det(1.) - det(-1.)
    }
    /// Sum of all positive moment errors for j nodes of either measure.
    /// Uses a longer finite chain in place of the infinite operator.
    pub fn log_residual(&self, j: usize) -> f64 {
        assert!(j < self.jac.a.len());
        let mut root = 0.;
        let mut pivot = 1.;
        for i in 0..j {
            pivot = 1.
                - self.jac.a[i]
                - if i > 0 {
                    self.jac.b[i - 1].powi(2) / pivot
                } else {
                    0.
                };
            root += pivot.log2();
        }
        let mut rhs = vec![0.; self.jac.a.len()];
        rhs[j] = 1.;
        self.log_norm(j) + self.jac.solve(&rhs, -1.)[j].log2() - 2. * root
    }
    pub fn stream(&self) -> Stream {
        assert_eq!(self.measure, Measure::Capacity);
        Stream {
            chain: self.clone(),
            v: vec![0.; self.jac.a.len()],
            trapped: 0.,
            height: 1.,
        }
    }
    /// Epsilon controls coordinate rounding on this finite chain only.
    /// Truncation of the full flux response must be budgeted separately.
    pub fn quantized(&self, epsilon: f64) -> Quantized {
        assert!(epsilon.is_finite() && epsilon >= 1e-14 && self.measure == Measure::Flux);
        let mut b = vec![0.; self.jac.a.len()];
        b[0] = self.mass.sqrt();
        let limits = self.jac.solve(&b, -1.);
        let bins: Vec<_> = limits
            .iter()
            .enumerate()
            .map(|(j, &v)| {
                let target = epsilon * 6. / (std::f64::consts::PI * (j + 1) as f64).powi(2);
                if v * v <= target {
                    1
                } else {
                    1 + (v * v / (2. * target)).ceil() as u64
                }
            })
            .collect();
        let bits = bins
            .iter()
            .map(|&n| n.next_power_of_two().ilog2() as usize)
            .sum();
        let len = bins.len();
        Quantized {
            chain: self.clone(),
            limits,
            bins,
            bits,
            code: vec![0; len],
        }
    }
}
/// Jacobi basis realization of positive quadrature. At equal ends,
/// flux (one end), total live solute and total buried solute are returned.
pub struct Stream {
    chain: Chain,
    v: Vec<f64>,
    trapped: f64,
    height: f64,
}
impl Stream {
    pub fn advance(&mut self, input: f64, new_height: f64) -> [f64; 3] {
        assert!((0.0..=self.height).contains(&new_height));
        let ch = &self.chain;
        let common = ch.channel == Channel::Common;
        assert!((if common { 0. } else { -1. }..=1.).contains(&input));
        let mut next = ch.jac.apply(&self.v);
        next[0] += (1. - ch.jac.a[0]) * input;
        if next.len() > 1 {
            next[1] -= ch.jac.b[0] * input;
        }
        let flux =
            self.height * (ch.mass * (next[0] - self.v[0]) + if common { 0. } else { 2. * input });
        self.v = next;
        let m = if common { 2. * ch.mass * self.v[0] } else { 0. };
        self.trapped += (self.height - new_height) * m;
        self.height = new_height;
        [flux, self.height * m, self.trapped]
    }
}
/// An independently rounded finite alphabet on each Jacobi coordinate.
/// The theorem bounds quantization in exact arithmetic. Here coefficients
/// and rounding decisions use f64. Bits count the needed binary labels.
pub struct Quantized {
    chain: Chain,
    limits: Vec<f64>,
    bins: Vec<u64>,
    pub bits: usize,
    code: Vec<u64>,
}
impl Quantized {
    pub fn digits(&self) -> &[u64] {
        &self.code
    }
    pub fn dimensions(&self) -> usize {
        self.bins.iter().filter(|&&b| b > 1).count()
    }
    /// Input in [0,1]. Return the past contribution before admitting this input.
    pub fn advance(&mut self, input: f64) -> f64 {
        assert!((0.0..=1.).contains(&input));
        let x: Vec<_> = self
            .code
            .iter()
            .enumerate()
            .map(|(i, &c)| self.limits[i] * (c as f64 / (self.bins[i] - 1).max(1) as f64))
            .collect();
        let mut v = self.chain.jac.apply(&x);
        let amp = self.chain.mass.sqrt();
        v[0] += amp * input;
        for (i, &u) in v.iter().enumerate() {
            if self.bins[i] == 1 {
                continue;
            }
            self.code[i] =
                ((u / self.limits[i]).clamp(0., 1.) * (self.bins[i] - 1) as f64).round() as u64;
        }
        x[0] * amp
    }
}
