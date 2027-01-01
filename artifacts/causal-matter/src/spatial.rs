//! Spatial access to a finite but arbitrarily large 3D reactive graph.
//! Physical equations, oracle, margins, lower witnesses and costs in SPATIAL.md.
use crate::certificate::Range as R;
use std::mem::size_of;

/// The hidden bit for the x-edge from (a,b,c) to (a+1,b,c).
pub type Slot = [usize; 3];
pub const MAX_SIDE: usize = 1 << 20;
pub const MAX_STEPS: usize = 4096;

// Exact integer multiples of every Schur coefficient, including reaction
// and the release load. Small integers stay exactly representable in f64.
const UNIT: usize = 24948;
const LOAD: usize = UNIT / 36 * 37;
const RHO_NUM: f64 = 2.;
const RHO_DEN: f64 = 33.;

fn div(x: R, d: usize) -> R {
    let d = d as f64;
    R {
        lo: (x.lo / d).next_down().max(0.),
        hi: (x.hi / d).next_up(),
    }
}

fn check_side(n: usize) {
    assert!((1..=MAX_SIDE).contains(&n));
}

/// Number of independent hidden geometry bits. None is derived from a seed.
pub fn slots(n: usize) -> u64 {
    check_side(n);
    let n = n as u64;
    n * (n + 1) * (n + 1)
}

fn simplex(k: usize) -> u64 {
    let k = k as u64;
    k * (k + 1) * (k + 2) / 6
}

// Count x-edge starts of L1 distance strictly less than k. The only
// callers use small k from a precision bound, never n^3 enumeration.
fn count(n: usize, k: usize) -> u64 {
    let size = |d| simplex(k.saturating_sub(d));
    size(0) + 2 * size(2 * n + 1) + size(2 * n + 2) - size(n) - 2 * size(n + 1) - size(3 * n + 2)
}

/// Every correct deterministic observer must inspect at least these many
/// bits on every transcript. Use downward rounding and a strict test.
pub fn required(n: usize, width: f64) -> u64 {
    check_side(n);
    assert!(width.is_finite() && width > 0.);
    let mut lower = (1f64 / 1000.).next_down();
    let mut k = 0;
    while lower > width && k < 3 * n {
        lower = (lower / 129.).next_down().max(0.);
        k += 1;
    }
    count(n, k)
}

#[derive(Clone, Debug)]
pub struct Observation {
    /// First post-step elimination of all inlet-to-B paths.
    pub cut: usize,
    /// Deposition on the gate in the first tick.
    pub gate: R,
    /// Cumulative B uptake from tick zero through the horizon.
    pub mass: Vec<R>,
    /// Radius of the last junction solve. Updates include discarded passes.
    pub layers: usize,
    pub queries: u64,
    pub updates: u64,
    /// Combined peak capacity of owned buffers, including the output.
    /// Excludes the oracle, stack, allocator metadata and code.
    pub bytes: usize,
}

impl Observation {
    pub fn width(&self) -> f64 {
        self.mass.iter().map(|v| v.width()).fold(0., f64::max)
    }
}

fn visit(extent: usize, depth: usize, mut f: impl FnMut(Slot, usize)) {
    for z in 0..depth.min(extent) {
        for y in 0..(depth - z).min(extent) {
            for x in 0..(depth - z - y).min(extent) {
                f([x, y, z], x + extent * (y + extent * z));
            }
        }
    }
}

struct BoxGrid {
    n: usize,
    extent: usize,
    bits: Vec<bool>,
}
impl BoxGrid {
    fn update(&self, coord: Slot, i: usize, prev: &[R]) -> R {
        let (mut d, mut b) = (UNIT, LOAD);
        if i == 0 {
            d += UNIT / 11 * 8;
            b += LOAD / 11 * 4;
        }
        let mut incoming = R::default();
        let mut stride = 1;
        for (axis, u) in coord.into_iter().enumerate() {
            let mut edge = |j: usize, start: usize| {
                let (diag, load, g) = if axis == 0 && self.bits[start] {
                    (UNIT / 27 * 17, UNIT / 324 * 173, UNIT / 27)
                } else {
                    (UNIT / 21 * 13, UNIT / 63 * 37, UNIT / 21)
                };
                d += diag;
                b += load;
                incoming = incoming.add(prev[j].scale(g as f64));
            };
            if u != 0 {
                edge(i - stride, i - stride);
            }
            if u < self.n {
                edge(i + stride, i);
            }
            stride *= self.extent;
        }
        div(R::point(b as f64).add(incoming), d)
    }

    // At tick two every initially open side cell is a grain. Rebuild the
    // three stored first-tick mobile values on each segment before taking
    // its second Schur complement. No independent branch source is invented.
    fn second(&self, coord: Slot, i: usize, first: &[R], prev: &[R]) -> R {
        let release = div(R::point(2.), 81);
        let b = div(R::point(37.), 36);
        let mut load = first[i].add(release);
        let mut d = UNIT * 10;
        if i == 0 {
            let (v0, v1) = ends(first[0]);
            load = load.add(div(v1.add(release).scale(3.).add(v0.add(release)), 11));
            d += UNIT / 11 * 80;
        }
        let mut stride = 1;
        for (axis, u) in coord.into_iter().enumerate() {
            let mut edge = |j: usize, start: usize| {
                let on = axis == 0 && self.bits[start];
                let denom = if on { 10 } else { 7 };
                let rhs = b.scale(5.).add(if on {
                    div(R::point(1.), 36)
                } else {
                    R::default()
                });
                let mid = div(rhs.add(first[i]).add(first[j]), if on { 9 } else { 7 });
                let near = div(b.add(first[i]).add(mid), 3).add(release);
                let far = div(b.add(first[j]).add(mid), 3).add(release);
                let midload = near.add(mid.add(release).scale(3.)).add(far);
                load = load
                    .add(div(near, 3))
                    .add(div(midload.add(prev[j]), 3 * denom));
                d += UNIT * 10 / (3 * denom) * (2 * denom - 1);
            };
            if u > 0 {
                edge(i - stride, i - stride);
            }
            if u < self.n {
                edge(i + stride, i);
            }
            stride *= self.extent;
        }
        div(load.scale((UNIT * 10) as f64), d)
    }
}

fn ends(origin: R) -> (R, R) {
    let b = div(R::point(37.), 36);
    (
        div(b.scale(5.).add(origin), 11),
        div(b.scale(4.).add(origin.scale(3.)), 11),
    )
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Refusal {
    BelowResolution,
    InsufficientPrecision { width: f64, queries: u64 },
    GateAmbiguous { lo: f64, hi: f64, queries: u64 },
}

/// Normal-gate family with a priori cut at one. Still requires quantitative
/// observations to predict the downstream curve.
pub fn observe(
    n: usize,
    steps: usize,
    width: f64,
    read: impl FnMut(Slot) -> bool,
) -> Result<Observation, Refusal> {
    observe_gate(n, steps, width, 0.125, read)
}

/// Unknown cut at tick one or two. The gate capacity is a public binary64
/// number. A callback is invoked once per queried slot even after restarts.
/// Unresolved signs, numerical ties and unattained widths are explicit errors.
pub fn observe_gate(
    n: usize,
    steps: usize,
    width: f64,
    capacity: f64,
    mut read: impl FnMut(Slot) -> bool,
) -> Result<Observation, Refusal> {
    check_side(n);
    assert!((1..=MAX_STEPS).contains(&steps) && width.is_finite() && width > 0.);
    assert!((0.125..=0.75).contains(&capacity));
    let dynamic = capacity != 0.125;
    assert!(!dynamic || steps >= 2);
    if width < f64::EPSILON / 2. {
        return Err(Refusal::BelowResolution);
    }
    // First estimate for the direct gate. The dynamic gate may need more
    // layers for either the comparison or the second transport solve.
    let mut bound = (37f64 / 396.).next_up();
    let mut layers = 0usize;
    while bound > width * 0.875 {
        bound = (bound * RHO_NUM / RHO_DEN).next_up();
        layers += 1;
    }
    let (mut queries, mut updates) = (0, 0);
    let mut old_depth = 0;
    let mut grid = BoxGrid {
        n,
        extent: 0,
        bits: vec![],
    };
    loop {
        let extent = (layers + 1).min(n + 1);
        let volume = extent.pow(3);
        let mut bits = vec![false; volume];
        visit(extent, layers, |coord, i| {
            let [x, y, z] = coord;
            if x < n {
                if x + y + z < old_depth {
                    bits[i] = grid.bits[x + grid.extent * (y + grid.extent * z)];
                } else {
                    bits[i] = read(coord);
                    queries += 1;
                }
            }
        });
        grid = BoxGrid { n, extent, bits };
        assert_eq!(queries, count(n, layers));
        let initial = R {
            lo: (37f64 / 72.).next_down(),
            hi: (37f64 / 36.).next_up(),
        };
        let mut curr = vec![initial; volume];
        let mut next = curr.clone();
        for remaining in (1..=layers).rev() {
            // Unknown cut: use the entire ball so that first-tick data
            // remain enclosed for *every* row needed on the second tick.
            let active = if dynamic { layers } else { remaining };
            visit(extent, active, |coord, i| {
                next[i] = grid.update(coord, i, &curr);
                updates += 1;
            });
            std::mem::swap(&mut curr, &mut next);
        }
        let (mut mobile, gate) = ends(curr[0]);
        let cut = if gate.lo >= capacity {
            1
        } else if gate.hi < capacity {
            2
        } else if layers >= 16 {
            return Err(Refusal::GateAmbiguous {
                lo: gate.lo,
                hi: gate.hi,
                queries,
            });
        } else {
            old_depth = layers;
            layers = (layers + layers.div_ceil(2)).clamp(1, 16);
            continue;
        };
        let mut precursor = div(R::point(2.), 9);
        let mut mass = Vec::with_capacity(steps + 1);
        mass.extend([R::default(), mobile]);
        let mut bytes = grid.bits.capacity() * size_of::<bool>()
            + (curr.capacity() + next.capacity() + mass.capacity()) * size_of::<R>();
        if cut == 2 {
            let first = curr;
            curr = vec![R { lo: 0., hi: 2. }; volume];
            bytes += curr.capacity() * size_of::<R>();
            for active in (1..=layers).rev() {
                visit(extent, active, |coord, i| {
                    next[i] = grid.second(coord, i, &first, &curr);
                    updates += 1;
                });
                std::mem::swap(&mut curr, &mut next);
            }
            precursor = div(precursor.scale(8.), 9);
            let release = precursor.scale(0.125);
            mobile = div(
                curr[0]
                    .add(gate.add(release))
                    .add(mobile.add(release).scale(4.)),
                11,
            );
            mass.push(mass[1].add(mobile));
        }
        for t in cut + 1..=steps {
            precursor = div(precursor.scale(8.), 9);
            mobile = div(mobile.add(precursor.scale(0.125)), 3);
            mass.push(mass[t - 1].add(mobile.scale(2.)));
        }
        let result = Observation {
            cut,
            gate,
            mass,
            layers,
            queries,
            updates,
            bytes,
        };
        let attained = result.width();
        if attained > width && layers < 16 {
            old_depth = layers;
            layers = (layers + layers.div_ceil(2)).clamp(1, 16);
            continue;
        }
        if attained > width {
            return Err(Refusal::InsufficientPrecision {
                width: attained,
                queries,
            });
        }
        return Ok(result);
    }
}

/// Exact *cut only* for the separate, critically tuned gate in SPATIAL.md.
/// The symbolic threshold is fixed by the public geometry family. Computing
/// that threshold numerically is unnecessary to evaluate this decision.
pub fn critical_cut(n: usize, mut read: impl FnMut(Slot) -> bool) -> (usize, u64) {
    check_side(n);
    let mut calls = 0;
    for z in 0..=n {
        for y in 0..=n {
            for x in 0..n {
                calls += 1;
                if read([x, y, z]) {
                    return (2, calls);
                }
            }
        }
    }
    (1, calls)
}

/// Public one-sided bounds for a shared graph neighborhood. The caller
/// supplies certified ceilings in both the reference and the hidden worlds.
#[derive(Clone, Copy, Debug)]
pub struct Erosion {
    pub theta: f64,
    pub precursor: f64,
    pub mobile: f64,
    pub release: f64,
    pub capture: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct Core {
    pub radius: usize,
    /// Valid at the horizon only if all comparison margins passed.
    pub dose_error: f64,
    /// First failed reference guard, if any. Never evidence of a true fork.
    pub unresolved: Option<usize>,
}

impl Erosion {
    /// Check lower bounds on absolute dose-to-capacity margins for retained
    /// sites at each tick. Use infinity for an empty set of comparisons.
    pub fn check(&self, layers: usize, margins: &[f64]) -> Core {
        assert!((0. ..1.).contains(&self.theta) && layers > 0);
        for v in [self.precursor, self.mobile, self.release, self.capture] {
            assert!(v >= 0. && v.is_finite());
        }
        let mut decay = R::point(1.);
        for _ in 0..layers {
            decay = decay.scale(self.theta);
        }
        let increment = R::point(self.precursor)
            .add(R::point(self.precursor).scale(self.release))
            .add(R::point(self.mobile))
            .times(decay);
        let mut error = R::default();
        let mut dose = R::default();
        let mut unresolved = None;
        for (t, &margin) in margins.iter().enumerate() {
            assert!(margin >= 0.);
            error = error.add(increment);
            dose = dose.add(error.scale(self.capture));
            assert!(dose.hi.is_finite());
            if margin <= dose.hi && unresolved.is_none() {
                unresolved = Some(t + 1);
            }
        }
        Core {
            radius: layers
                .checked_mul(2)
                .and_then(|r| r.checked_mul(margins.len()))
                .expect("radius overflow"),
            dose_error: dose.hi,
            unresolved,
        }
    }
}
