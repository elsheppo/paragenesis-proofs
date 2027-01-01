//! Conservative counterdiffusion, reversible precipitation and tracer transport.
//! See MINERAL.md for the physical units, numerical bounds and limitations.

/// Four quadrants per face, ordered -x, +x, -y, +y, -z, +z.
pub const PATCHES: usize = 24;
/// Volume of one well-mixed bath (quarter face area times 0.2 depth).
pub const BATH_VOLUME: f64 = 0.05;
/// Solid inventory per bulk volume at maximum obstruction.
pub const CAPACITY: f64 = 0.25;
const K_SP: f64 = 0.0225;
const RATE: f64 = 32.0;
const FILM: f64 = 8.0;

/// Concentrations of two reactants and a passive tracer.
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct Water {
    pub a: f64,
    pub b: f64,
    pub t: f64,
}

impl Water {
    fn towards(self, other: Self, weight: f64) -> Self {
        Self {
            a: weight * (other.a - self.a),
            b: weight * (other.b - self.b),
            t: weight * (other.t - self.t),
        }
    }

    fn add_scaled(&mut self, q: Self, s: f64) {
        self.a += s * q.a;
        self.b += s * q.b;
        self.t += s * q.t;
    }
}

/// Dissolved fields and immobile solid per bulk volume. A full checkpoint
/// between pulses is one array of cells plus the specimen's (n, seed).
#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct Cell {
    pub a: f64,
    pub b: f64,
    pub t: f64,
    pub m: f64,
}

impl Cell {
    fn water(self) -> Water {
        Water {
            a: self.a,
            b: self.b,
            t: self.t,
        }
    }

    fn react(&mut self, dt: f64) {
        let excess = self.a * self.b - K_SP;
        let filled = self.m / CAPACITY;
        let extent = dt * RATE * excess * if excess > 0.0 { 1.0 - filled } else { filled };
        self.m += extent;
        self.a -= extent;
        self.b -= extent;
    }

    fn valid(self) -> bool {
        // Includes slack beyond reachable states for checkpoint perturbations.
        (0.0..=1.3).contains(&self.a)
            && (0.0..=1.3).contains(&self.b)
            && (self.a - self.b).abs() <= 1.25 + 1e-12
            && (0.0..=1.0 + 1e-12).contains(&self.t)
            && (0.0..=CAPACITY).contains(&self.m)
    }
}

/// Fresh finite baths for one physical exposure. None reflects. In each
/// quadrant number, bit 0 selects the higher half of the first transverse
/// coordinate and bit 1 the second, in x, y, z order.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pulse {
    pub duration: f64,
    pub baths: [Option<Water>; PATCHES],
}

impl Default for Pulse {
    fn default() -> Self {
        Self {
            duration: 0.06,
            baths: [None; PATCHES],
        }
    }
}

#[derive(Debug, Default, Clone, Copy, PartialEq)]
pub struct Report {
    /// Signed integrated amounts entering the specimen on each patch.
    pub flux: [Water; PATCHES],
    /// Final concentrations in the baths just before removal.
    pub spent: [Option<Water>; PATCHES],
    pub substeps: usize,
    /// Final volume integrals over the specimen.
    pub inventory: Cell,
}

/// Smooth initial diffusivity at a physical point in the unit cube. The
/// seed changes only the spatial warp. No random value depends on n.
pub fn substrate(seed: u64, xyz: [f64; 3]) -> f64 {
    assert!(xyz.iter().all(|q| (0.0..=1.0).contains(q)));
    // Nine SplitMix64 coefficients bend the channels without moving
    // points off their original boundary faces.
    let mut key = seed;
    let mut coefficient = || {
        key = key.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = key;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        let bits = (z ^ (z >> 31)) >> 11;
        0.03 * (bits as f64 / (1_u64 << 52) as f64 - 1.0)
    };
    let mut warp = |u: f64, v: f64, w: f64| {
        let shift =
            coefficient() + coefficient() * (2.0 * v - 1.0) + coefficient() * (2.0 * w - 1.0);
        u + 4.0 * u * (1.0 - u) * shift
    };
    let [x, y, z] = xyz;
    let (x, y, z) = (warp(x, y, z), warp(y, z, x), warp(z, x, y));
    let outside = |u: f64, v: f64| {
        let r2 = (u * u + v * v) / (0.12 * 0.12);
        1.0 - 1.0 / (1.0 + r2 * r2)
    };
    // Two longitudinal paths, two transverse links and two vertical bores.
    let mut background = outside(y - 0.25, z - 0.35) * outside(y - 0.75, z - 0.65);
    for center in [0.25, 0.75] {
        background *= outside(x - center, z - (0.2 + 0.6 * y));
        background *= outside(x - center, y - 0.5);
    }
    1.0 - 0.85 * background
}

/// Immutable geometry and boundary indexing. No history or clock is retained.
#[derive(Debug, Clone)]
pub struct Model {
    n: usize,
    open: Vec<f64>,
    boundary: Vec<usize>,
}

impl Model {
    /// Even n ≥ 4 keeps the bath boundaries on cell faces at every resolution.
    pub fn new(n: usize, seed: u64) -> Self {
        assert!(n >= 4 && n.is_multiple_of(2));
        let len = n.checked_pow(3).expect("mesh size overflow");
        let mut open = Vec::with_capacity(len);
        for i in 0..len {
            let ijk = [i % n, i / n % n, i / (n * n)];
            open.push(substrate(seed, ijk.map(|q| (q as f64 + 0.5) / n as f64)));
        }
        let mut boundary = Vec::with_capacity(6 * n * n);
        let half = n / 2;
        for p in 0..PATCHES {
            let axis = p / 8;
            let [u, v] = [[1, 2], [0, 2], [0, 1]][axis];
            let mut q = [0; 3];
            q[axis] = (p / 4 % 2) * (n - 1);
            for j in 0..half {
                for i in 0..half {
                    q[u] = i + (p & 1) * half;
                    q[v] = j + ((p >> 1) & 1) * half;
                    boundary.push(q[0] + n * (q[1] + n * q[2]));
                }
            }
        }
        Self { n, open, boundary }
    }

    /// Initially clean, water-saturated matrix, x fastest then y then z.
    pub fn initial(&self) -> Vec<Cell> {
        vec![Cell::default(); self.open.len()]
    }

    /// Local effective diffusivity for the specified solid inventory.
    pub fn diffusivity(&self, index: usize, m: f64) -> f64 {
        let free = 1.0 - m / CAPACITY;
        self.open[index] * (0.01 + 0.99 * free * free * free)
    }

    pub fn inventory(&self, cells: &[Cell]) -> Cell {
        assert_eq!(cells.len(), self.open.len());
        let mut sum = Cell::default();
        for c in cells {
            sum.a += c.a;
            sum.b += c.b;
            sum.t += c.t;
            sum.m += c.m;
        }
        let v = 1.0 / cells.len() as f64;
        Cell {
            a: sum.a * v,
            b: sum.b * v,
            t: sum.t * v,
            m: sum.m * v,
        }
    }

    /// Advance one pulse, dropping all baths at its end. Panics on invalid
    /// state or boundary data before changing the specimen.
    pub fn advance(&self, cells: &mut [Cell], pulse: &Pulse) -> Report {
        self.advance_refined(cells, pulse, 1)
    }

    /// Take factor times the ordinary number of substeps without refreshing
    /// any bath. Factor must be at least one.
    pub fn advance_refined(&self, cells: &mut [Cell], pulse: &Pulse, factor: usize) -> Report {
        assert_eq!(cells.len(), self.open.len());
        assert!(cells.iter().all(|c| c.valid()), "invalid checkpoint");
        assert!(factor > 0 && pulse.duration > 0.0 && pulse.duration <= 1.0);
        for w in pulse.baths.iter().flatten() {
            assert!(
                [w.a, w.b, w.t].iter().all(|v| (0.0..=1.0).contains(v)),
                "invalid bath"
            );
        }
        let n = self.n;
        let h = 1.0 / n as f64;
        let volume = 1.0 / cells.len() as f64;
        let base = (pulse.duration * (10 * n * n + 256) as f64).ceil() as usize;
        let substeps = base.checked_mul(factor).expect("substep count overflow");
        let dt = pulse.duration / substeps as f64;
        assert!(dt > 0.0);
        let mut report = Report {
            substeps,
            spent: pulse.baths,
            ..Report::default()
        };
        let mut d = vec![0.0; cells.len()];
        let mut delta = vec![Water::default(); cells.len()];
        for _ in 0..substeps {
            for (i, c) in cells.iter().enumerate() {
                d[i] = self.diffusivity(i, c.m);
            }
            // Evaluate each shared face once with both endpoints at old time.
            let mut exchange = |i: usize, j: usize| {
                let harmonic = (2.0 * d[i] * d[j]) / (d[i] + d[j]);
                let q = cells[i]
                    .water()
                    .towards(cells[j].water(), (dt / (h * h)) * harmonic);
                delta[i].add_scaled(q, 1.0);
                delta[j].add_scaled(q, -1.0);
            };
            for z in 0..n {
                for y in 0..n {
                    let row = n * (y + n * z);
                    for x in 0..n {
                        let i = row + x;
                        if x + 1 < n {
                            exchange(i, i + 1);
                        }
                        if y + 1 < n {
                            exchange(i, i + n);
                        }
                        if z + 1 < n {
                            exchange(i, i + n * n);
                        }
                    }
                }
            }
            // One bath concentration for its whole patch. Accumulate the
            // cell increments before debiting this finite exterior volume.
            let patch_len = n * n / 4;
            for (p, indices) in self.boundary.chunks_exact(patch_len).enumerate() {
                let Some(bath) = &mut report.spent[p] else {
                    continue;
                };
                let mut sum = Water::default();
                for &i in indices {
                    let conductance = 1.0 / (1.0 / FILM + 0.5 * h / d[i]);
                    let q = cells[i].water().towards(*bath, dt / h * conductance);
                    delta[i].add_scaled(q, 1.0);
                    sum.add_scaled(q, 1.0);
                }
                bath.add_scaled(sum, -volume / BATH_VOLUME);
                report.flux[p].add_scaled(sum, volume);
            }
            for (c, q) in cells.iter_mut().zip(delta.iter_mut()) {
                c.a += q.a;
                c.b += q.b;
                c.t += q.t;
                *q = Water::default();
                c.react(dt);
            }
        }
        report.inventory = self.inventory(cells);
        report
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(x: f64, y: f64) {
        assert!((x - y).abs() < 2e-12, "{x} vs {y}");
    }

    #[test]
    fn same_material_at_the_same_physical_point() {
        let coarse = Model::new(6, 97);
        let fine = Model::new(18, 97);
        assert_ne!(coarse.open, Model::new(6, 98).open);
        for (i, &g) in coarse.open.iter().enumerate() {
            let [x, y, z] = [i % 6, i / 6 % 6, i / 36].map(|q| 3 * q + 1);
            assert_eq!(g, fine.open[x + 18 * (y + 18 * z)]);
            assert!((0.15..=1.0).contains(&g));
            close(coarse.diffusivity(i, CAPACITY), 0.01 * g);
        }
    }

    #[test]
    fn single_step_only_wets_its_own_exterior_patch() {
        let model = Model::new(4, 10);
        let h = 0.25;
        for p in 0..PATCHES {
            let mut cells = model.initial();
            let mut pulse = Pulse {
                duration: 0.001,
                ..Pulse::default()
            };
            pulse.baths[p] = Some(Water {
                a: 1.0,
                ..Water::default()
            });
            let report = model.advance(&mut cells, &pulse);
            assert_eq!(report.substeps, 1);
            let mut transferred = 0.0;
            for (i, c) in cells.iter().enumerate() {
                let (x, y, z) = (i % 4, i / 4 % 4, i / 16);
                let (surface, u, v) = match p / 4 {
                    0 => (x == 0, y, z),
                    1 => (x == 3, y, z),
                    2 => (y == 0, x, z),
                    3 => (y == 3, x, z),
                    4 => (z == 0, x, y),
                    _ => (z == 3, x, y),
                };
                if surface && p % 4 == u / 2 + 2 * (v / 2) {
                    let q = h * h * pulse.duration / (0.125 + h / (2.0 * model.open[i]));
                    close(c.a, q / (h * h * h));
                    transferred += q;
                } else {
                    assert_eq!(*c, Cell::default());
                }
            }
            close(report.flux[p].a, transferred);
            close(
                (1.0 - report.spent[p].unwrap().a) * BATH_VOLUME,
                transferred,
            );
        }
    }

    #[test]
    fn reflecting_cube_matches_discrete_and_continuous_heat_modes() {
        use std::f64::consts::PI;
        let mut previous = f64::INFINITY;
        for n in [8, 16, 32] {
            let mut model = Model::new(n, 0);
            model.open.fill(1.0); // Homogeneous material, no reaction.
            let mut cells = model.initial();
            let h = 1.0 / n as f64;
            for (i, c) in cells.iter_mut().enumerate() {
                let [x, y, z] = [i % n, i / n % n, i / (n * n)].map(|q| (q as f64 + 0.5) * PI * h);
                c.t = 0.5 + 0.5 * x.cos() * (2.0 * y).cos() * z.cos();
            }
            let initial = cells.clone();
            let pulse = Pulse {
                duration: 0.02,
                ..Pulse::default()
            };
            let r = model.advance(&mut cells, &pulse);
            // Exact eigenvalue for the cell-centred Neumann Laplacian.
            let lambda =
                4.0 / (h * h) * (2.0 * (0.5 * PI * h).sin().powi(2) + (PI * h).sin().powi(2));
            let discrete =
                (1.0 - lambda * pulse.duration / r.substeps as f64).powi(r.substeps as i32);
            let continuum = (-6.0 * PI * PI * pulse.duration).exp();
            let mut error = 0.0_f64;
            for (a, b) in initial.iter().zip(&cells) {
                close(b.t, 0.5 + (a.t - 0.5) * discrete);
                error = error.max((b.t - (0.5 + (a.t - 0.5) * continuum)).abs());
            }
            close(r.inventory.t, 0.5);
            println!("Neumann mode n={n} max_error={error:.6e}");
            assert!(error < previous);
            previous = error;
        }
        assert!(previous < 0.001);
    }

    #[test]
    fn closed_batch_matches_analytic_reaction() {
        // a=b and a+m=M imply (1/a²)' = (2 k / M)(1 - K/a²).
        let model = Model::new(4, 11);
        let pulse = Pulse::default();
        let exact = (1.0 / K_SP
            + (1.0 / (CAPACITY * CAPACITY) - 1.0 / K_SP)
                * (-2.0 * RATE * K_SP * pulse.duration / CAPACITY).exp())
        .sqrt()
        .recip();
        let mut previous = f64::INFINITY;
        for factor in [1, 2, 4, 8] {
            let mut cells = vec![
                Cell {
                    a: CAPACITY,
                    b: CAPACITY,
                    ..Cell::default()
                };
                64
            ];
            let r = model.advance_refined(&mut cells, &pulse, factor);
            let error = (r.inventory.a - exact).abs();
            println!("batch steps={} error={error:.6e}", r.substeps);
            assert!(error < 0.55 * previous);
            close(r.inventory.a + r.inventory.m, CAPACITY);
            assert_eq!(r.inventory.a, r.inventory.b);
            assert_eq!(r.flux, [Water::default(); PATCHES]);
            previous = error;
        }
    }

    #[test]
    fn finite_baths_conserve_both_components_and_tracer_and_replay_exactly() {
        let model = Model::new(6, 91);
        let mut cells = model.initial();
        for k in 0..16 {
            let mut pulse = Pulse::default();
            for (p, bath) in pulse.baths.iter_mut().enumerate() {
                let q = (k + 3 * p) % 7;
                if q != 0 {
                    *bath = Some(Water {
                        a: f64::from(q < 4),
                        b: f64::from(q >= 4),
                        t: (q % 2) as f64,
                    });
                }
            }
            let start = model.inventory(&cells);
            let mut restored = cells.clone();
            let r = model.advance(&mut cells, &pulse);
            assert_eq!(Model::new(6, 91).advance(&mut restored, &pulse), r);
            assert_eq!(cells, restored);
            let mut net = Water::default();
            for p in 0..PATCHES {
                let flux = r.flux[p];
                if let Some(initial) = pulse.baths[p] {
                    let spent = r.spent[p].unwrap();
                    assert!([spent.a, spent.b, spent.t]
                        .iter()
                        .all(|v| (0.0..=1.023).contains(v)));
                    close(flux.a, (initial.a - spent.a) * BATH_VOLUME);
                    close(flux.b, (initial.b - spent.b) * BATH_VOLUME);
                    close(flux.t, (initial.t - spent.t) * BATH_VOLUME);
                } else {
                    assert!(r.spent[p].is_none());
                    assert_eq!(flux, Water::default());
                }
                net.add_scaled(flux, 1.0);
            }
            let end = r.inventory;
            close(start.a + start.m + net.a, end.a + end.m);
            close(start.b + start.m + net.b, end.b + end.m);
            close(start.t + net.t, end.t);
            assert!(cells
                .iter()
                .all(|c| c.valid() && c.a <= 1.023 && c.b <= 1.023));
        }
    }

    #[test]
    fn maximum_obstruction_still_transmits_and_can_dissolve() {
        let model = Model::new(4, 16);
        let mut cells = vec![
            Cell {
                a: 0.15,
                b: 0.15,
                m: CAPACITY,
                t: 0.0
            };
            64
        ];
        let mut pulse = Pulse::default();
        for p in 0..8 {
            pulse.baths[p] = Some(Water {
                a: 0.15,
                b: 0.15,
                t: f64::from(p < 4),
            });
        }
        let r = model.advance(&mut cells, &pulse);
        close(r.inventory.m, CAPACITY);
        assert!(r.flux[4..8].iter().all(|q| q.t < 0.0));
        let wash = Pulse {
            baths: [Some(Water::default()); PATCHES],
            ..Pulse::default()
        };
        let r = model.advance(&mut cells, &wash);
        assert!(r.inventory.m < CAPACITY && r.flux.iter().all(|q| q.a < 0.0 && q.b < 0.0));
    }

    #[test]
    fn malformed_feed_cannot_partially_advance_the_specimen() {
        use std::panic::{catch_unwind, AssertUnwindSafe};
        let model = Model::new(4, 1);
        let mut cells = model.initial();
        let mut pulse = Pulse::default();
        pulse.baths[0] = Some(Water {
            t: 1.0,
            ..Water::default()
        });
        for bad in [f64::NAN, -0.1, 1.01] {
            pulse.baths[23] = Some(Water {
                t: bad,
                ..Water::default()
            });
            assert!(catch_unwind(AssertUnwindSafe(|| model.advance(&mut cells, &pulse))).is_err());
            assert_eq!(cells, model.initial());
        }
    }
}
