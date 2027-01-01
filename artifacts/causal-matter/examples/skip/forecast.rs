//! A posteriori extrapolation from one paid step of an open or closed pulse.
//! The comparison trajectory is affine in elapsed time. It carries no state
//! into a subsequent pulse. All attempted work appears in the returned cost.
use super::{steps, Cell, Model, Pulse, Row};
use causal_matter::mineral::{Water, PATCHES};
type Baths = [Option<Water>; PATCHES];
type Vec3 = [f64; 3];

#[derive(Clone, Copy, Default)]
struct Tangent {
    u: Vec3,
    v: Vec3,
    d: f64,
    log: f64,
    beta: f64,
    curve: f64,
    floor: f64,
    half: f64,
    reaction: Reaction,
    ratio: f64,
}
#[derive(Default, Clone, Copy)]
struct Coefficients {
    lap: Vec3,
    drift: Vec3,
    feedback: Vec3,
    forced: Vec3,
}
impl Coefficients {
    fn edge(&mut self, i: Tangent, j: Tangent, k: f64, t: f64) {
        // Normalized conductance is a weighted harmonic mean of normalized
        // diffusivities. A bath has one fixed film resistance.
        let ratio = i.ratio.max(j.ratio);
        let w = if j.d == 0. {
            i.half
        } else if i.d == 0. {
            1. - j.half
        } else {
            j.d / (i.d + j.d)
        };
        let z = 1. - w;
        let slope = w * i.beta + z * j.beta;
        let hi = w * i.curve + z * j.curve;
        let diff = (i.beta - j.beta)
            .abs()
            .max((i.beta - j.beta + t * i.curve).abs())
            .max((i.beta - j.beta - t * j.curve).abs());
        let lo = w * z * diff * diff / (w * j.floor + z * i.floor);
        let h = (i.log * i.reaction.sum).max(j.log * j.reaction.sum);
        let b = (i.log * i.reaction.residual).max(j.log * j.reaction.residual);
        for s in 0..3 {
            let x = j.u[s] - i.u[s];
            let v = j.v[s] - i.v[s];
            let peak = x.abs().max((x + t * v).abs());
            self.lap[s] += k * (v + slope * x);
            self.drift[s] += k * t * (slope.abs() * v.abs() + lo.max(hi) * peak);
            self.feedback[s] += k * ratio * peak * h;
            self.forced[s] += k * ratio * peak * b;
        }
    }
}
fn endpoints(mut f: impl FnMut(usize, usize, f64), n: usize, field: &[Tangent], w: &Baths) {
    let h = 1. / n as f64;
    for i in 0..n.pow(3) {
        for (a, s) in [1, n, n * n].into_iter().enumerate() {
            let pos = i / s % n;
            let d = field[i].d;
            if pos + 1 < n {
                let e = field[i + s].d;
                f(i, i + s, (2. * d * e / (d + e)) / (h * h));
            }
            if pos == 0 || pos + 1 == n {
                let [u, v] = [[n, n * n], [1, n * n], [1, n]][a];
                let p = 8 * a
                    + 4 * usize::from(pos > 0)
                    + (i / u % n) / (n / 2)
                    + 2 * ((i / v % n) / (n / 2));
                if w[p].is_some() {
                    f(i, n.pow(3) + p, 1. / (h * (0.125 + 0.5 * h / d)));
                }
            }
        }
    }
}
const MOBILE_LIMIT: f64 = 0.035;
const SOLID_LIMIT: f64 = 0.01;

#[derive(Default, Clone, Copy)]
struct Reaction {
    difference: f64,
    sum: f64,
    mineral: f64,
    residual: f64,
}
impl Reaction {
    fn insert(&mut self, s: Self, mean: &mut Self) {
        self.difference = self.difference.max(s.difference);
        self.sum = self.sum.max(s.sum);
        self.mineral = self.mineral.max(s.mineral);
        self.residual = self.residual.max(s.residual);
        mean.sum += s.sum;
        mean.residual += s.residual;
    }
}
fn reaction(q: [f64; 2], v: Vec3, m: [f64; 2], r: f64, t: f64) -> Reaction {
    let [a, b] = q;
    let [x, y, _] = v;
    let range = |q: f64, v: f64| {
        [
            (q.min(q + t * v) - MOBILE_LIMIT).max(0.),
            (q.max(q + t * v) + MOBILE_LIMIT).min(1.023),
        ]
    };
    let [al, ah] = range(a, x);
    let [bl, bh] = range(b, y);
    let low = al * bl - 0.0225;
    let high = ah * bh - 0.0225;
    let pos = if high >= 0. { 1. - 4. * m[0] } else { 0. };
    let neg = if low <= 0. { 4. * m[1] } else { 0. };
    let scale = 32. * pos.max(neg);
    let mineral = 128. * low.abs().max(high.abs());
    let dot = ((a * y + b * x)
        .abs()
        .max((a * y + b * x + 2. * t * x * y).abs()))
        + MOBILE_LIMIT * (x.abs() + y.abs());
    Reaction {
        difference: scale * (ah - bl).abs().max((al - bh).abs()).min(1.),
        sum: scale * (ah + bh),
        mineral,
        residual: scale * dot + mineral * r.abs(),
    }
}

#[derive(Default, Clone, Copy)]
struct Gain {
    drift: f64,
    feedback: f64,
    forced: f64,
}
impl Gain {
    fn add(&mut self, x: &Coefficients, s: usize) {
        self.drift = self.drift.max(x.lap[s].abs() + x.drift[s]);
        self.feedback = self.feedback.max(x.feedback[s]);
        self.forced = self.forced.max(x.forced[s]);
    }
    fn transform(&self, t: f64, dt: f64, e: f64, u: f64, b: f64) -> f64 {
        e + dt * (self.drift * t + self.feedback * u + self.forced * b)
    }
}
fn water(w: Water) -> Vec3 {
    [w.a, w.b, w.t]
}
fn log_slope(upper: f64) -> f64 {
    let u = 1. - 4. * upper;
    if u >= 0.273 {
        11.88 * u * u / (0.01 + 0.99 * u * u * u)
    } else {
        30.
    }
}

struct Trial<'a> {
    n: usize,
    model: &'a Model,
    start: &'a [Cell],
    end: &'a [Cell],
    w0: &'a Baths,
    w1: &'a Baths,
    dt: f64,
    k: usize,
}
impl Trial<'_> {
    fn enclose(&self) -> (f64, usize, usize) {
        let Self {
            n,
            model,
            start,
            end,
            w0,
            w1,
            dt,
            k,
        } = *self;
        let t = dt * (k - 1) as f64;
        let len = start.len();
        let mut field = Vec::with_capacity(len + PATCHES);
        let mut worst = Reaction::default();
        let mut mean = Reaction::default();
        for (i, (old, new)) in start.iter().zip(end).enumerate() {
            let r = (new.m - old.m) / dt;
            let u = [old.a, old.b, old.t];
            let v = [
                (new.a - old.a) / dt,
                (new.b - old.b) / dt,
                (new.t - old.t) / dt,
            ];
            let lo = (old.m * (1. - 2.88 * t))
                .max(old.m + t * r.min(0.) - SOLID_LIMIT)
                .max(0.);
            let hi = (old.m + t * r.max(0.) + SOLID_LIMIT).min(0.25);
            let log = log_slope(hi);
            let d = model.diffusivity(i, old.m);
            let reaction = reaction([new.a + dt * r, new.b + dt * r], v, [lo, hi], r, t);
            let free = 1. - 4. * old.m;
            let denom = 0.01 + 0.99 * free.powi(3);
            let floor = model.diffusivity(i, (old.m + t * r.max(0.)).min(0.25)) / d;
            field.push(Tangent {
                u,
                v,
                d,
                log,
                reaction,
                floor,
                half: 4. / (4. + n as f64 * d),
                beta: -11.88 * free * free * r / denom,
                curve: 47.52 * (1. - 4. * lo) * r * r / denom,
                ratio: model.diffusivity(i, lo) / d,
            });
            worst.insert(reaction, &mut mean);
        }
        mean.sum /= len as f64;
        mean.residual /= len as f64;
        for p in 0..PATCHES {
            let u = water(w0[p].unwrap_or_default());
            let e = water(w1[p].unwrap_or_default());
            field.push(Tangent {
                u,
                v: std::array::from_fn(|s| (e[s] - u[s]) / dt),
                floor: 1.,
                ..Tangent::default()
            });
        }
        let mut c = vec![Coefficients::default(); field.len()];
        endpoints(
            |i, j, g| {
                c[i].edge(field[i], field[j], g, t);
                c[j].edge(
                    field[j],
                    field[i],
                    if j < len { g } else { g / (0.05 * len as f64) },
                    t,
                );
            },
            n,
            &field,
            w0,
        );
        let mut bulk = [Gain::default(); 2];
        let mut ports = bulk;
        for (i, a) in c.iter().enumerate() {
            for s in 0..3 {
                let j = usize::from(s == 2);
                bulk[j].add(a, s);
                if i >= len {
                    ports[j].add(a, s);
                }
            }
        }
        let (mut e, mut m, mut mm, mut dye, mut port, mut label) =
            (0f64, 0f64, 0f64, 0f64, 0f64, 0f64);
        let vol = w0.iter().flatten().count() as f64 * 0.05;
        let (mut integrated, mut time, mut bound) = (0., 0., 0.);
        for j in 0..k {
            let s = j as f64 * dt;
            port = ports[0].transform(
                s,
                dt,
                port + dt * 40. * (e - port).max(0.),
                integrated,
                time,
            );
            label = ports[1].transform(
                s,
                dt,
                label + dt * 40. * (dye - label).max(0.),
                integrated,
                time,
            );
            let pre = bulk[0].transform(s, dt, e, integrated, time);
            if !(0.0..=MOBILE_LIMIT).contains(&pre) || !(0.0..=SOLID_LIMIT).contains(&m) {
                return (1., j + 1, j);
            }
            e = pre + dt * (worst.difference * pre + worst.mineral * m + worst.residual * s);
            dye = bulk[1].transform(s, dt, dye, integrated, time);
            integrated += dt * pre;
            time += dt * s;
            m += dt * (worst.sum * pre + worst.residual * s);
            mm += dt * (mean.sum * pre + mean.residual * s);
            bound = port
                .max(label)
                .max(e.min(vol * port + mm))
                .max(dye.min(vol * label))
                .max(4. * mm);
            if !(0.0..=0.00999).contains(&bound) {
                return (1., j + 1, j);
            }
        }
        (bound, k, k)
    }
}
#[derive(Default)]
pub struct Meter {
    pub updates: u64,
    pub checks: u64,
    pub faces: u64,
    pub geometry: u64,
    pub probes: usize,
    pub skipped: usize,
    pub bound: f64,
    pub rows: Vec<Row>,
}
fn length(n: usize, dt: f64, k: usize) -> f64 {
    let mut a = dt * k as f64;
    for _ in 0..4 {
        let nsub = (a * (10 * n * n + 256) as f64).ceil() as usize;
        if nsub == k {
            return a;
        }
        a = if nsub > k { a.next_down() } else { a.next_up() };
    }
    panic!("unable to retain the Euler count")
}
fn observe(p: &Pulse, w: &Baths, z: Cell) -> Row {
    let mut row = [0.; 76];
    for (j, (a, b)) in p.baths.iter().zip(w).enumerate() {
        if let (Some(a), Some(b)) = (a, b) {
            let (x, y) = (water(*a), water(*b));
            for i in 0..3 {
                row[3 * j + i] = x[i] - y[i];
            }
        }
    }
    row[72..].copy_from_slice(&[z.a, z.b, z.t, 4. * z.m]);
    row
}
fn fresh(w: &Baths) -> bool {
    w.iter()
        .flatten()
        .all(|b| water(*b).iter().all(|v| (0.0..=1.0).contains(v)))
}
fn plausible(p: &Pulse, x: &Row) -> bool {
    x.iter().all(|v| v.is_finite())
        && p.baths.iter().enumerate().all(|(j, w)| {
            w.is_none_or(|b| {
                (b.a - x[3 * j] - b.b + x[3 * j + 1]).abs() <= 1.
                    && water(b).iter().enumerate().all(|(i, v)| {
                        (0.0..=if i == 2 { 1. } else { 1.023 }).contains(&(v - x[3 * j + i]))
                    })
            })
        })
        && (x[72] - x[73]).abs() <= 1.
        && x[72..74].iter().all(|v| (0.0..=1.023).contains(v))
        && x[74..].iter().all(|v| (0.0..=1.0).contains(v))
}
pub fn run(n: usize, seed: u64, ps: &[Pulse]) -> Meter {
    assert!(n.is_multiple_of(2) && (4..=256).contains(&n) && (1..=1024).contains(&ps.len()));
    assert!(ps
        .iter()
        .all(|p| p.duration > 0. && p.duration <= 1. && fresh(&p.baths)));
    let model = Model::new(n, seed);
    let mut x = model.initial();
    let len = x.len() as u64;
    let mut o = Meter {
        geometry: len,
        checks: len + 160 * ps.len() as u64,
        ..Meter::default()
    };
    for (j, p) in ps.iter().enumerate() {
        let full = steps(n, p);
        let dt = p.duration / full as f64;
        let mut k = full;
        let mut w = p.baths;
        let edges = (w.iter().flatten().count() * n * n / 4) as u64;
        let mut target = 0;
        if j + 1 == ps.len() && full >= 110 {
            let max_feed = w
                .iter()
                .flatten()
                .flat_map(|w| water(*w))
                .fold(0., f64::max);
            let estimate = if edges == 0 {
                0.04
            } else if max_feed == 0. {
                0.022
            } else {
                0.011
            };
            target = (full * 2 / 5).min((estimate / dt) as usize);
            if target < 24 {
                target = 0;
            }
        }
        let checkpoint = if target > 0 {
            o.checks += len;
            Some(x.clone())
        } else {
            None
        };
        // Intermediate baths need not satisfy the fresh-input range.
        // If necessary replay this one pulse from its untouched checkpoint.
        let restart = |o: &mut Meter| {
            let mut z = checkpoint.clone().unwrap();
            let r = model.advance(&mut z, p);
            o.updates += len * full as u64;
            o.faces += edges * full as u64;
            o.checks += 5 * len + 160;
            o.rows.push(observe(p, &r.spent, r.inventory));
        };
        loop {
            if !fresh(&w) {
                restart(&mut o);
                break;
            }
            let paid = k - target;
            let part = Pulse {
                duration: length(n, dt, paid),
                baths: w,
            };
            let r = model.advance(&mut x, &part);
            assert_eq!(r.substeps, paid);
            w = r.spent;
            let base = observe(p, &w, r.inventory);
            o.updates += paid as u64 * len;
            o.faces += paid as u64 * edges;
            o.checks += 4 * len;
            k = target;
            if k == 0 {
                o.rows.push(base);
                break;
            }
            if !fresh(&w) {
                restart(&mut o);
                break;
            }
            let mut y = x.clone();
            let next = model.advance(
                &mut y,
                &Pulse {
                    duration: length(n, dt, 1),
                    baths: w,
                },
            );
            assert_eq!(next.substeps, 1);
            let endpoint = observe(p, &next.spent, next.inventory);
            let mut predicted: Row =
                std::array::from_fn(|i| base[i] + k as f64 * (endpoint[i] - base[i]));
            // Compute the means through conserved totals, avoiding k times
            // roundoff in two sums of millions of separate concentrations.
            let dm = x.iter().zip(&y).map(|(a, b)| b.m - a.m).sum::<f64>() / len as f64;
            predicted[75] = base[75] + 4. * k as f64 * dm;
            for s in 0..3 {
                let change = (0..PATCHES)
                    .map(|j| predicted[3 * j + s] - base[3 * j + s])
                    .sum::<f64>();
                predicted[72 + s] =
                    base[72 + s] + 0.05 * change - if s < 2 { k as f64 * dm } else { 0. };
            }
            let (bound, scans, horizon) = Trial {
                n,
                model: &model,
                start: &x,
                end: &y,
                w0: &w,
                w1: &next.spent,
                dt,
                k,
            }
            .enclose();
            o.probes += 1;
            o.updates += 3 * len; // paid step plus the two directed edge stencils
            o.checks += 6 * len + 3 * (len + 24) + scans as u64 + 800;
            o.faces += 3 * edges;
            if (0.0..=0.00999).contains(&bound) && plausible(p, &predicted) {
                o.skipped = k - 1;
                o.bound = bound;
                o.rows.push(predicted);
                break;
            }
            x = y;
            w = next.spent;
            k -= 1;
            target = (horizon * 9 / 10).min(k * 4 / 5);
            if target < 24 {
                target = 0;
            }
        }
    }
    o
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn spent_and_fresh_ranges_are_different() {
        let mut p = Pulse::default();
        p.baths[0] = Some(Water {
            a: 1.01,
            b: 0.05,
            t: 1.,
        });
        assert!(!fresh(&p.baths));
        let mut x = [0.; 76];
        assert!(plausible(&p, &x));
        x[2] = -0.01;
        assert!(!plausible(&p, &x));
        x[2] = 0.;
        x[1] = 0.05;
        assert!(!plausible(&p, &x));
    }
    #[test]
    fn rounded_chunks() {
        for n in (4..=256).step_by(2) {
            for k in [1, 2, 15, 23, 178, 357] {
                let t = 1. / (10 * n * n + 256) as f64;
                let d = length(n, t, k);
                let p = Pulse {
                    duration: d,
                    ..Pulse::default()
                };
                assert_eq!(steps(n, &p), k);
                assert!((d / (k as f64 * t) - 1.).abs() < 1e-15);
            }
        }
    }
}
