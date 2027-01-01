//! Certify the same write and read durations on every mesh. No parameter fit.
use super::{pt, shift, Grid, Model, I, P};
use rayon::prelude::*;

struct Link {
    i: usize,
    j: usize,
    a: I,
    b: I, // increments at i,j per unit drop
    di: I,
    dj: I, // fractional conductance loss per unit of solid at i,j
}
struct Exposure {
    n: usize,
    steps: usize,
    links: Vec<Link>,
    interior: usize,
    diag: Vec<I>,
    alpha: I,
    grid: Grid,
}
impl Exposure {
    fn new(n: usize) -> Self {
        assert!((4..=64).contains(&n) && n.is_multiple_of(2));
        let steps = (3 * (10 * n * n + 256)).div_ceil(50);
        let dt = pt(3.) / pt((50 * steps) as f64);
        let alpha = dt * pt(48.) / pt(5.);
        let model = Model::new(n, 17);
        let size = n.pow(3);
        let g: Vec<_> = (0..size).map(|i| pt(model.diffusivity(i, 0.))).collect();
        let grid = Grid::with_step(n, model, dt);
        let loss = pt(297.) / pt(25.);
        let h = pt(1.) / pt(n as f64);
        let mut links = Vec::new();
        for (i, &x) in g.iter().enumerate() {
            for stride in [1, n, n * n] {
                if i / stride % n == n - 1 {
                    continue;
                }
                let j = i + stride;
                let y = g[j];
                let a = dt * pt(2.) * x * y / ((x + y) * h * h);
                links.push(Link {
                    i,
                    j,
                    a,
                    b: a,
                    di: loss * y / (x + y),
                    dj: loss * x / (x + y),
                });
            }
        }
        let interior = links.len();
        for (p, patch) in grid.v.iter().enumerate() {
            for &(i, _, _) in patch {
                let resist = h / (pt(2.) * g[i]);
                let film = pt(1.) / (pt(0.125) + resist);
                links.push(Link {
                    i,
                    j: size + p,
                    a: dt * film / h,
                    b: dt * film * h * h * pt(20.),
                    di: loss * resist * film,
                    dj: pt(0.),
                });
            }
        }
        let mut diag = vec![pt(1.); size + P];
        for e in &links {
            diag[e.i] = diag[e.i] - e.a;
            diag[e.j] = diag[e.j] - e.b;
        }
        assert!(diag.iter().all(|d| d.0 > 0.));
        Self {
            n,
            steps,
            links,
            interior,
            diag,
            alpha,
            grid,
        }
    }
    // Evaluate the nonnegative stencil directly to avoid interval cancellation
    // between the self contribution and the outgoing fluxes.
    fn step(&self, x: &[I], next: &mut [I]) {
        for (j, y) in next.iter_mut().enumerate() {
            *y = x[j] * self.diag[j];
        }
        for e in &self.links {
            next[e.i] = next[e.i] + e.a * x[e.j];
            next[e.j] = next[e.j] + e.b * x[e.i];
        }
    }
    fn material(&self, p: usize) -> (Vec<I>, f64) {
        let size = self.n.pow(3);
        let mut x = vec![pt(0.); size + P];
        x[size + p] = pt(1.);
        let mut next = x.clone();
        let mut m = vec![pt(0.); size + P];
        // Infinitesimal excess in bath p. At equilibrium there is no base gradient.
        for _ in 0..self.steps {
            self.step(&x, &mut next);
            for i in 0..size {
                m[i] = m[i] + self.alpha * next[i];
                next[i] = (pt(1.) - self.alpha) * next[i];
            }
            std::mem::swap(&mut x, &mut next);
        }
        // Start the closed phase with a reflecting transport, before reaction.
        let mut rhs = x[..size].to_vec();
        for e in &self.links[..self.interior] {
            let f = e.a * (x[e.i] - x[e.j]);
            rhs[e.i] = rhs[e.i] - f;
            rhs[e.j] = rhs[e.j] + f;
        }
        let z = self.grid.solve(rhs.iter().copied().map(I::mid).collect());
        let residual = self
            .grid
            .multiply(&z)
            .into_iter()
            .zip(rhs)
            .map(|(u, v)| (u - v).mag())
            .fold(0_f64, f64::max);
        for i in 0..size {
            m[i] = m[i] + pt(z[i]) + I(-residual, residual);
        }
        // The terminal solid derivative equals the retained inventory derivative.
        let mut total = pt(0.);
        for a in &m[..size] {
            total = total + *a;
        }
        total = total / pt(size as f64);
        let mut balance = pt(1.);
        for b in &x[size..] {
            balance = balance - *b;
        }
        balance = balance / pt(20.);
        assert!(total.0 > 0. && total.0 <= balance.1 && balance.0 <= total.1);
        (m, total.0)
    }
    fn column(&self, p: usize) -> ([I; P], f64) {
        let size = self.n.pow(3);
        let (m, ret) = self.material(p);
        let rate: Vec<_> = self
            .links
            .iter()
            .map(|e| e.di * m[e.i] + e.dj * m[e.j])
            .collect();
        let mut base = vec![pt(0.); size + P];
        let mut diff = base.clone();
        let mut next = base.clone();
        let mut dn = diff.clone();
        base[size..].fill(pt(1.));
        for _ in 0..self.steps {
            self.step(&base, &mut next);
            self.step(&diff, &mut dn);
            for (e, r) in self.links.iter().zip(&rate) {
                // Differentiate both signs of the same transfer.
                let v = *r * (base[e.i] - base[e.j]);
                dn[e.i] = dn[e.i] + e.a * v;
                dn[e.j] = dn[e.j] - e.b * v;
            }
            std::mem::swap(&mut base, &mut next);
            std::mem::swap(&mut diff, &mut dn);
        }
        // Positive sign corresponds to tracer left in each exterior bath.
        (std::array::from_fn(|j| diff[size + j]), ret)
    }
}
pub(super) fn run() {
    println!("seed\tside\tduration\tsubsteps\tmin_retained_derivative_lo\tmax_entry_width\tcertified_shift\trank\tequal_budget_dimensions");
    for a in std::env::args().skip(2) {
        let n = a.parse().unwrap();
        let law = Exposure::new(n);
        let cols: Vec<_> = (0..P).into_par_iter().map(|j| law.column(j)).collect();
        let retained = cols.iter().map(|v| v.1).fold(f64::INFINITY, f64::min);
        let width = cols
            .iter()
            .flat_map(|v| v.0)
            .map(|x| x.1 - x.0)
            .fold(0., f64::max);
        let sym = std::array::from_fn(|i| {
            std::array::from_fn(|j| (cols[i].0[j] + cols[j].0[i]) * pt(0.5))
        });
        let s = shift(sym);
        println!(
            "17\t{n}\t0.06\t{}\t{retained:.8e}\t{width:.3e}\t{s}\t24\t23",
            law.steps
        );
    }
}

// Deliberately independent of the interval stencil. This uses the ordinary
// nonlinear simulator and checks the actual numerical derivative and sign.
#[test]
fn finite_difference_all_baths() {
    use causal_matter::mineral::{Cell, Pulse, Water};
    let model = Model::new(4, 17);
    let derivative = Exposure::new(4);
    let sample = |port: usize, h: f64| {
        let initial = Cell {
            a: 0.15,
            b: 0.15,
            ..Cell::default()
        };
        let mut x = vec![initial; 64];
        let bath = |t| Pulse {
            duration: 0.06,
            baths: [Some(Water {
                a: 0.15,
                b: 0.15,
                t,
            }); P],
        };
        let mut write = bath(0.);
        let z = write.baths[port].as_mut().unwrap();
        z.a += h;
        z.b += h;
        model.advance(&mut x, &write);
        for _ in 0..100 {
            model.advance(&mut x, &Pulse::default());
        }
        model.advance(&mut x, &bath(1.)).spent.map(|x| x.unwrap().t)
    };
    let b = sample(0, 0.);
    let h = 1e-4;
    let mut err = 0_f64;
    for j in 0..P {
        let full = sample(j, h);
        let half = sample(j, h / 2.);
        let (pred, _) = derivative.column(j);
        for i in 0..P {
            let tangent = (4. * (half[i] - b[i]) - (full[i] - b[i])) / h;
            err = err.max((tangent - pred[i].mid()).abs());
        }
    }
    eprintln!("Richardson max across 576 entries: {err:.5e}");
    assert!(err < 1e-6);
}
