//! Passive continuum connectors and causal guards. See TRANSFER.md.
//! The partial coupling constructor uses exact checked fractions.
//! The chemistry and support paths use outward nonnegative intervals.
use crate::certificate::Range as R;

#[derive(Clone, Copy, Debug)]
pub enum Error {
    Invalid,
    /// Arithmetic range exceeded. No feasibility conclusion.
    Arithmetic,
    /// Positive requested entries contain a triangle. Use the full CP criterion.
    Triangle,
    /// No completion in the split-collar class.
    Impossible,
    /// Some compatible values may be on either side of the threshold.
    Unresolved {
        site: usize,
        deposit: R,
    },
}

type Result<T> = std::result::Result<T, Error>;

fn valid(x: R) -> bool {
    0. <= x.lo && x.lo <= x.hi && x.hi.is_finite()
}
fn checked(x: R) -> Result<R> {
    valid(x).then_some(x).ok_or(Error::Arithmetic)
}
fn point(x: f64) -> R {
    R::point(x)
}
fn positive_difference(a: R, b: R) -> R {
    R {
        lo: (a.lo - b.hi).next_down().max(0.),
        hi: if a.hi <= b.lo {
            0.
        } else {
            (a.hi - b.lo).next_up()
        },
    }
}
fn div(a: R, b: R) -> Result<R> {
    if b.lo <= 0. || !valid(b) || !valid(a) {
        return Err(Error::Arithmetic);
    }
    checked(R {
        lo: (a.lo / b.hi).next_down().max(0.),
        hi: if a.hi == 0. {
            0.
        } else {
            (a.hi / b.lo).next_up()
        },
    })
}
fn sqrt(x: R) -> R {
    R {
        lo: x.lo.sqrt().next_down().max(0.),
        hi: if x.hi == 0. {
            0.
        } else {
            x.hi.sqrt().next_up()
        },
    }
}

/// Reference collar coefficients. d is grounded-tip admittance, s is
/// sech(length * sqrt(loss / diffusivity)). d=0 represents no contact.
#[derive(Clone, Copy, Debug)]
pub struct Collar {
    pub d: R,
    pub s: R,
}

impl Collar {
    fn valid(self) -> bool {
        valid(self.d) && valid(self.s) && self.s.hi <= 1.
    }

    /// Exact input coefficients, with a convenient zero-contact case.
    pub fn new(d: f64, s: f64) -> Result<Self> {
        let c = Self {
            d: point(d),
            s: point(s),
        };
        c.valid().then_some(c).ok_or(Error::Invalid)
    }

    /// An insulated product passage. The numerical bound avoids relying on
    /// a particular libm implementation of hyperbolic functions.
    pub fn prism(area: f64, length: f64, diffusivity: f64, loss: f64) -> Result<Self> {
        if ![area, length, diffusivity, loss]
            .iter()
            .all(|&x| valid(point(x)))
            || length == 0.
            || diffusivity == 0.
        {
            return Err(Error::Invalid);
        }
        let base = div(point(area).scale(diffusivity), point(length))?;
        if loss == 0. || area == 0. {
            return Ok(Self {
                d: base,
                s: point(1.),
            });
        }
        let mut q = div(point(loss).scale(length).scale(length), point(diffusivity))?;
        let mut doubles = 0;
        while q.hi > 1. {
            q = q.scale(0.25);
            doubles += 1;
        }
        // cosh(sqrt(q)), sinh(sqrt(q))/sqrt(q). After term 12 the
        // tail is smaller than that last term for 0 <= q <= 1.
        let series = |odd: u32| {
            let mut term = point(1.);
            let mut sum = term;
            for n in 1..=12 {
                let j = 2 * n + odd;
                term = div(term.times(q), point((j * (j - 1)) as f64))?;
                sum = sum.add(term);
            }
            checked(sum.add(R {
                lo: 0.,
                hi: term.hi,
            }))
        };
        let (c, h) = (series(0)?, series(1)?);
        let mut s = div(point(1.), c)?;
        let mut f = div(c, h)?;
        s.hi = s.hi.min(1.);
        for _ in 0..doubles {
            let s2 = s.times(s);
            let z = positive_difference(point(2.), s2);
            f = checked(f.times(z))?;
            s = div(s2, z)?;
            s.hi = s.hi.min(1.);
        }
        Ok(Self {
            d: checked(base.times(f))?,
            s,
        })
    }
}

/// Three-dimensional relative form error for a bi-Lipschitz reference map
/// with all singular values in [lower,upper], preserving scalar coefficients.
pub fn distortion3(lower: f64, upper: f64) -> Result<f64> {
    if !(0. < lower && lower <= 1. && 1. <= upper && upper.is_finite()) {
        return Err(Error::Invalid);
    }
    if lower == upper {
        return Ok(0.);
    }
    let (l2, h2) = (point(lower).scale(lower), point(upper).scale(upper));
    let a = div(l2, point(upper))?.lo.min(l2.scale(lower).lo);
    let b = div(h2, point(lower))?.hi.max(h2.scale(upper).hi);
    Ok(checked(R {
        lo: 0.,
        hi: (1. - a).max(b - 1.).next_up(),
    })?
    .hi)
}

#[derive(Debug)]
pub struct Support {
    /// Enclosure of the exact maximum of `[(diag(d)-Y)u]_i` for the
    /// reference collars. A different completion can maximize each row.
    pub relief: R,
    /// Candidate target-shaft weights. Free unused shafts give the lower witness.
    pub split: Vec<f64>,
    /// Square root of the dual multiplier used for the upper bound.
    pub level: f64,
}

/// One-row support at fixed nonnegative mouth concentrations, allowing
/// arbitrary passive hidden joins and grounds. No shape distortion in this call.
pub fn support(ports: &[Collar], i: usize, u: &[f64]) -> Result<Support> {
    if ports.len() != u.len()
        || i >= u.len()
        || !ports.iter().all(|c| c.valid())
        || !u.iter().all(|&v| valid(point(v)))
    {
        return Err(Error::Invalid);
    }
    let mut split = vec![0.; u.len()];
    let Collar { d, s } = ports[i];
    if d.hi == 0. || s.hi == 0. {
        return Ok(Support {
            relief: R::default(),
            split,
            level: 0.,
        });
    }
    let yi = checked(s.scale(u[i]))?;
    let mut roots = Vec::new();
    for (j, p) in ports.iter().enumerate() {
        if j != i && p.d.hi > 0. {
            let w = positive_difference(checked(p.s.scale(u[j]))?, yi);
            if w.hi > 0. {
                roots.push((j, sqrt(w)));
            }
        }
    }
    // Only a proposal. Neither feasibility nor rounding relies on
    // selecting the correct active set.
    roots.sort_unstable_by(|a, b| b.1.hi.total_cmp(&a.1.hi));
    let mut level = 0.;
    let mut weight = d.hi;
    for &(j, q) in &roots {
        if q.hi <= level {
            break;
        }
        weight += ports[j].d.hi;
        level += (q.hi - level) * (ports[j].d.hi / weight);
    }
    if !level.is_finite() || !weight.is_finite() {
        return Err(Error::Arithmetic);
    }
    let mut upper = checked(d.scale(level).scale(level))?;
    let mut lower = R::default();
    let mut left = d.lo;
    for (j, q) in roots {
        let dj = ports[j].d;
        let gap = positive_difference(q, point(level));
        upper = checked(upper.add(dj.times(gap).times(gap)))?;
        if left > 0. && dj.lo > 0. && q.lo > level {
            let r = if level == 0. {
                left
            } else {
                (dj.lo * (q.lo / level - 1.)).min(left)
            };
            if r > 0. {
                split[j] = r;
                left = positive_difference(point(left), point(r)).lo;
                let x = div(dj.scale(r), dj.add(point(r)))?;
                lower = checked(lower.add(x.times(q).times(q)))?;
            }
        }
    }
    let gain = checked(R {
        lo: lower.lo,
        hi: upper.hi,
    })?;
    let relief = checked(s.times(d.times(yi).add(gain)))?;
    Ok(Support {
        relief,
        split,
        level,
    })
}

/// One backward Euler tick on well-mixed, unit-volume host sites. Known links
/// are reciprocal. Any affine source returned by a guest belongs in load.
pub struct Step<'a> {
    pub ports: &'a [Collar],
    pub links: &'a [(usize, usize, f64)],
    pub load: &'a [R],
    pub uptake: &'a [R],
    pub thresholds: &'a [Option<f64>],
    pub distortion: f64,
}

#[derive(Debug)]
pub struct State {
    pub mobile: Vec<R>,
    pub deposit: Vec<R>,
}

#[derive(Debug)]
pub struct Receipt {
    pub state: State,
    pub at_threshold: Vec<bool>,
    /// Sum of homogeneous outward flows. Net transfer also includes
    /// the affine guest return, if any, on the right hand side.
    pub homogeneous_loss: R,
}

impl State {
    /// Every sweep intersects with another valid enclosure. A small sweep
    /// budget sacrifices tightness only. No state is mutated on a refusal.
    pub fn advance(&self, step: &Step<'_>, sweeps: usize) -> Result<Receipt> {
        let n = step.ports.len();
        if n == 0
            || [
                self.mobile.len(),
                self.deposit.len(),
                step.uptake.len(),
                step.load.len(),
                step.thresholds.len(),
            ]
            .iter()
            .any(|&m| m != n)
            || !self
                .mobile
                .iter()
                .chain(&self.deposit)
                .chain(step.uptake)
                .chain(step.load)
                .copied()
                .all(valid)
            || !step.ports.iter().all(|p| p.valid())
            || !valid(point(step.distortion))
            || !step.thresholds.iter().flatten().all(|&t| valid(point(t)))
        {
            return Err(Error::Invalid);
        }
        let mut f = Vec::with_capacity(n);
        let mut diagonal = Vec::with_capacity(n);
        let mut ceiling: f64 = 0.;
        for (i, p) in step.ports.iter().enumerate() {
            let rhs = checked(self.mobile[i].add(step.load[i]))?;
            f.push(rhs);
            ceiling = ceiling.max(rhs.hi);
            diagonal.push(checked(point(1.).add(step.uptake[i]).add(p.d))?);
        }
        for &(i, j, g) in step.links {
            if i >= n || j >= n || i == j || !valid(point(g)) {
                return Err(Error::Invalid);
            }
            diagonal[i] = checked(diagonal[i].add(point(g)))?;
            diagonal[j] = checked(diagonal[j].add(point(g)))?;
        }
        let mut mobile = vec![
            R {
                lo: 0.,
                hi: ceiling
            };
            n
        ];
        for _ in 0..sweeps {
            let mut rhs = f.clone();
            for &(i, j, g) in step.links {
                rhs[i] = checked(rhs[i].add(mobile[j].scale(g)))?;
                rhs[j] = checked(rhs[j].add(mobile[i].scale(g)))?;
            }
            let highs: Vec<_> = mobile.iter().map(|v| v.hi).collect();
            let mut energy = R::default();
            if step.distortion > 0. {
                for (p, &v) in step.ports.iter().zip(&highs) {
                    energy = checked(energy.add(p.d.scale(v).scale(v)))?;
                }
            }
            for (i, c) in mobile.iter_mut().enumerate() {
                let err =
                    checked(sqrt(checked(step.ports[i].d.times(energy))?).scale(step.distortion))?;
                let relief = support(step.ports, i, &highs)?.relief.hi;
                let bounds = R {
                    lo: positive_difference(rhs[i], err).lo,
                    hi: rhs[i].add(err).add(point(relief)).hi,
                };
                let update = div(bounds, diagonal[i])?;
                *c = checked(R {
                    lo: c.lo.max(update.lo),
                    hi: c.hi.min(update.hi),
                })?;
            }
        }
        let mut at_threshold = vec![false; n];
        let mut deposit = Vec::with_capacity(n);
        let mut total = R::default();
        let mut kept = R::default();
        for i in 0..n {
            let uptake = checked(mobile[i].times(step.uptake[i]))?;
            let mass = checked(self.deposit[i].add(uptake))?;
            deposit.push(mass);
            total = checked(total.add(f[i]))?;
            kept = checked(kept.add(mobile[i]).add(uptake))?;
            if let Some(t) = step.thresholds[i] {
                if mass.lo >= t {
                    at_threshold[i] = true;
                } else if mass.hi >= t {
                    return Err(Error::Unresolved {
                        site: i,
                        deposit: mass,
                    });
                }
            }
        }
        Ok(Receipt {
            state: State { mobile, deposit },
            at_threshold,
            homogeneous_loss: checked(positive_difference(total, kept))?,
        })
    }
}

/// Reduced nonnegative rational. Intermediate overflow is a refusal.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fraction {
    pub num: u128,
    pub den: u128,
}

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

fn mul(a: u128, b: u128) -> Result<u128> {
    a.checked_mul(b).ok_or(Error::Arithmetic)
}

impl Fraction {
    fn int(x: u64) -> Self {
        Self {
            num: x as u128,
            den: 1,
        }
    }
    fn sum(self, other: Self, subtract: bool) -> Result<Self> {
        let g = gcd(self.den, other.den);
        let a = mul(self.num, other.den / g)?;
        let b = mul(other.num, self.den / g)?;
        let t = if subtract {
            a.checked_sub(b).ok_or(Error::Impossible)?
        } else {
            a.checked_add(b).ok_or(Error::Arithmetic)?
        };
        let common = gcd(t, g);
        Ok(Self {
            num: t / common,
            den: mul(self.den / g, other.den / common)?,
        })
    }
    fn add(self, x: Self) -> Result<Self> {
        self.sum(x, false)
    }
    fn sub(self, x: Self) -> Result<Self> {
        self.sum(x, true)
    }
    fn times(self, other: Self) -> Result<Self> {
        let a = gcd(self.num, other.den);
        let b = gcd(other.num, self.den);
        Ok(Self {
            num: mul(self.num / a, other.num / b)?,
            den: mul(self.den / b, other.den / a)?,
        })
    }
    fn over(self, x: Self) -> Result<Self> {
        if x.num == 0 {
            return Err(Error::Arithmetic);
        }
        self.times(Self {
            num: x.den,
            den: x.num,
        })
    }
}

/// One shared passive node joins just these two shafts. Conductance
/// in normalized coordinates is the harmonic combination ab/(a+b).
#[derive(Debug)]
pub struct Pair {
    pub i: usize,
    pub j: usize,
    pub a: Fraction,
    pub b: Fraction,
}

#[derive(Debug)]
pub struct Plan {
    pub pairs: Vec<Pair>,
    /// Can be grounded or left free without changing any cross term.
    pub spare: Vec<Fraction>,
}

/// Exact partial realization for triangle-free positive observations.
/// Inputs are in common integer units. Requested values are M_ij, i.e.
/// physical coupling divided by s_i s_j. Unspecified pairs are filled by zero.
pub fn realize(d: &[u64], observed: &[(usize, usize, u64)]) -> Result<Plan> {
    let n = d.len();
    if n == 0 {
        return Err(Error::Invalid);
    }
    let zero = Fraction::int(0);
    let one = Fraction::int(1);
    let mut a = vec![vec![zero; n]; n];
    let mut seen = std::collections::BTreeSet::new();
    for &(i, j, x) in observed {
        if i >= n || j >= n || i == j || !seen.insert((i.min(j), i.max(j))) {
            return Err(Error::Invalid);
        }
        a[i][j] = Fraction::int(x);
        a[j][i] = Fraction::int(x);
    }
    for &(i, j, x) in observed {
        if x > 0
            && a[i]
                .iter()
                .zip(&a[j])
                .any(|(&s, &t)| s != zero && t != zero)
        {
            return Err(Error::Triangle);
        }
    }
    let mut diagonal: Vec<_> = d.iter().copied().map(Fraction::int).collect();
    for &(i, j, x) in observed {
        diagonal[i] = diagonal[i].sub(Fraction::int(x))?;
        diagonal[j] = diagonal[j].sub(Fraction::int(x))?;
    }
    // Eliminate the Z-matrix diag(d)-Q_x, storing *magnitudes* of
    // its nonpositive off-diagonals. Save pivot rows for back-substitution.
    for k in 0..n {
        for i in k + 1..n {
            if a[k][i] == zero {
                continue;
            }
            if diagonal[k] == zero {
                return Err(Error::Impossible);
            }
            let scale = a[k][i].over(diagonal[k])?;
            diagonal[i] = diagonal[i].sub(a[k][i].times(scale)?)?;
            let (earlier, later) = a.split_at_mut(i);
            for (entry, &pivot) in later[0][i + 1..].iter_mut().zip(&earlier[k][i + 1..]) {
                *entry = entry.add(pivot.times(scale)?)?;
            }
        }
    }
    // Positive p satisfies (diag(d)-Q_x)p >= 0. Isolated remaining
    // vertices may use p=1, including exact zero pivots.
    let mut p = vec![one; n];
    for i in (0..n).rev() {
        let mut rhs = zero;
        for (k, &x) in p.iter().enumerate().skip(i + 1) {
            rhs = rhs.add(a[i][k].times(x)?)?;
        }
        if rhs != zero {
            p[i] = rhs.over(diagonal[i])?;
        }
    }
    let mut spare: Vec<_> = d.iter().copied().map(Fraction::int).collect();
    let mut pairs = Vec::new();
    for &(i, j, x) in observed {
        if x == 0 {
            continue;
        }
        let a = Fraction::int(x).times(one.add(p[j].over(p[i])?)?)?;
        let b = Fraction::int(x).times(one.add(p[i].over(p[j])?)?)?;
        spare[i] = spare[i].sub(a)?;
        spare[j] = spare[j].sub(b)?;
        pairs.push(Pair { i, j, a, b });
    }
    Ok(Plan { pairs, spare })
}

/// Exact one-row construction including M_ii. Only the target mouth
/// has a prescribed diagonal. Unused donor mouths may be left free.
#[derive(Debug)]
pub struct RowPlan {
    pub pairs: Vec<Pair>,
    pub free: Fraction,
    pub grounded: Fraction,
}

pub fn realize_row(d: &[u64], i: usize, row: &[u64]) -> Result<RowPlan> {
    if row.len() != d.len() || i >= row.len() {
        return Err(Error::Invalid);
    }
    let mut free = Fraction::int(row[i]);
    let mut grounded = Fraction::int(d[i]).sub(free)?;
    let mut pairs = Vec::new();
    for (j, &x) in row.iter().enumerate() {
        if j == i || x == 0 {
            continue;
        }
        if x >= d[j] {
            return Err(Error::Impossible);
        }
        let x = Fraction::int(x);
        let b = Fraction::int(d[j]);
        let a = b.times(x)?.over(b.sub(x)?)?;
        free = free.sub(a.sub(x)?)?;
        grounded = grounded.sub(x)?;
        pairs.push(Pair { i, j, a, b });
    }
    Ok(RowPlan {
        pairs,
        free,
        grounded,
    })
}
