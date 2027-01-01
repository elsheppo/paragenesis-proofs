//! Bounds between the fine solution and a reconstructed path.
use super::stage::{Domain, V};
use causal_matter::mineral::Pulse;
#[derive(Default, Clone, Copy, Debug)]
pub struct Tube {
    pub e: f64,
    pub t: f64,
    pub gain: f64,
    pub space: f64,
    pub reaction: f64,
    pub defect: f64,
    pub peak: f64,
}
#[derive(Default, Clone, Copy)]
struct Point {
    d0: f64,
    d1: f64,
    alo: f64,
    ahi: f64,
    dlo: f64,
    dhi: f64,
    curve: f64,
    slope: f64,
    free: f64,
    lo: f64,
    hi: f64,
}
fn diff(g: f64, u: f64) -> f64 {
    g * (0.01 + 0.99 * u * u * u)
}
fn sq(x: f64) -> f64 {
    x * x
}
impl Point {
    fn new(g: f64, m0: f64, m1: f64, b: f64, reach: f64) -> Self {
        let u0 = 1. - 4. * m0;
        let u1 = 1. - 4. * m1;
        let lo = (u0.min(u1) - b.max(0.)).max(0.);
        let hi = (u0.max(u1) - b.min(0.)).min(1.);
        let (x0, x1) = ((lo - 4. * reach).max(0.), (hi + 4. * reach).min(1.));
        let d0 = diff(g, u0);
        let d1 = diff(g, u1);
        let alo = diff(g, lo);
        let ahi = diff(g, hi);
        let dlo = diff(g, x0);
        let dhi = diff(g, x1);
        let curve = g * (11.88 * hi * hi * b.abs() + 47.52 * u0.max(u1) * sq(m1 - m0));
        // squared secant of D(m), divided by the true D and nominal D^2
        // On each interval the numerator increases, and so does the denominator.
        let mut fac = 0f64;
        for j in 0..4 {
            let z = x0 + (x1 - x0) * 0.25 * j as f64;
            let w = x0 + (x1 - x0) * 0.25 * (j + 1) as f64;
            fac = fac.max(sq(w * w + w * hi + hi * hi) / diff(g, z));
        }
        let slope = sq(3.96 * g / alo) * fac;
        Self {
            d0,
            d1,
            alo,
            ahi,
            dlo,
            dhi,
            curve,
            slope,
            free: hi.max(1. - lo),
            lo,
            hi,
        }
    }
    fn wall(n: usize) -> Self {
        let d = 4. / n as f64;
        Self {
            d0: d,
            d1: d,
            alo: d,
            ahi: d,
            dlo: d,
            dhi: d,
            ..Self::default()
        }
    }
}
#[derive(Default, Clone, Copy)]
struct Node {
    pt: Point,
    b: V,
    feed: f64,
    dye: f64,
}
#[inline]
fn hm(x: f64, y: f64) -> f64 {
    2. * x * y / (x + y)
}
pub struct TubeWork {
    nodes: Vec<Node>,
    weights: Vec<f64>,
    pub end: Vec<V>,
}
impl TubeWork {
    pub fn reset(&mut self) {
        self.weights.fill(0.);
    }
    pub fn new(n: usize) -> Self {
        Self {
            weights: vec![0.; n * n * n],
            nodes: vec![Node::default(); n * n * n + 24],
            end: vec![[0.; 4]; n * n * n + 24],
        }
    }
    #[allow(clippy::too_many_arguments)]
    pub fn measure(
        &mut self,
        grid: &mut Domain,
        p: &Pulse,
        dt: f64,
        x: &[V],
        f: &[V],
        y: &[V],
        count: usize,
        acc: &mut Tube,
        weight: f64,
        trial: f64,
    ) {
        let n = grid.n;
        let l = n * n * n;
        let vol = l as f64;
        let k = count as f64;
        let time = dt * k;
        let r = dt * (n * n) as f64;
        grid.eval(y, p, dt, &mut self.end);
        let radius = trial * vol.sqrt();
        for (i, t) in self.nodes.iter_mut().enumerate() {
            let mut b = std::array::from_fn(|s| 0.5 * k * (f[i][s] - self.end[i][s]));
            if i < l {
                let mean = x[i][3] + y[i][3];
                b[3] = b[3].clamp(-mean, 0.5 - mean);
            }
            let pt = if i < l {
                Point::new(
                    grid.g[i],
                    x[i][3],
                    y[i][3],
                    b[3],
                    radius / self.weights[i].max(weight).sqrt(),
                )
            } else {
                Point::wall(n)
            };
            *t = Node {
                pt,
                b,
                ..Node::default()
            };
        }
        let mut space = [0f64; 2];
        let mut edge = |i: usize, j: usize| {
            let a = self.nodes[i];
            let b = self.nodes[j];
            let (u, v) = (a.pt, b.pt);
            let h0 = hm(u.d0, v.d0);
            let h1 = hm(u.d1, v.d1);
            let top = hm(u.ahi, v.ahi);
            let bottom = hm(u.dlo, v.dlo);
            let aa = 2. * sq(u.d0 * v.d1 - v.d0 * u.d1)
                / ((u.d0 + v.d0) * (u.d1 + v.d1) * (u.d0 + v.d0).min(u.d1 + v.d1));
            let ah = 2.
                * (sq(v.ahi / (u.alo + v.ahi)) * u.curve + sq(u.ahi / (v.alo + u.ahi)) * v.curve)
                + aa;
            let mut force = [0.; 2];
            for s in 0..3 {
                let t = usize::from(s == 2);
                let a0 = x[i][s] - x[j][s];
                let a1 = y[i][s] - y[j][s];
                let peak = a0.abs().max(a1.abs());
                let curve = (a.b[s] - b.b[s]).abs();
                space[t] +=
                    sq(top * curve + ah * peak + (h1 - h0).abs() * (a1 - a0).abs()) / bottom;
                force[t] += sq(top * (peak + 0.25 * curve));
            }
            let price = 1.
                / (2.
                    - 12.
                        * r
                        * (u.dhi / (1. + u.dhi)
                            + if j >= l {
                                4. / (n * n) as f64
                            } else {
                                v.dhi / (1. + v.dhi)
                            }));
            let share = if j >= l { v.d0 / (u.dlo + v.d0) } else { 1. };
            self.nodes[i].feed += price * share * force[0];
            self.nodes[i].dye += price * share * force[1];
            self.nodes[j].feed += price * force[0];
            self.nodes[j].dye += price * force[1];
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
        for (b, ids) in grid.sides.iter().enumerate() {
            if p.baths[b].is_some() {
                for &i in ids {
                    edge(i, l + b)
                }
            }
        }
        let mut g = 0f64;
        let mut dye = 0f64;
        let mut def = 0.;
        let mut td = 0.;
        let mut react = 0.;
        let mut worst = 0f64;
        for i in 0..l {
            let a = self.nodes[i].pt;
            let beta = 0.5 * (n * n) as f64 * a.slope * self.nodes[i].feed;

            worst = worst.max(beta / self.weights[i].max(weight));
        }
        // bound on each pre-reaction liquid in this block
        let sf = space[0] * 0.0625 * (n * n) as f64 / (vol * (2. - 12. * r));
        let st = space[1] * 0.0625 * (n * n) as f64 / (vol * (2. - 12. * r));
        let lim = (vol * (trial * trial + dt * sq(worst.sqrt() * trial + sf.sqrt()))).sqrt();
        for (i, node) in self.nodes.iter().enumerate() {
            let h = self.end[i];
            let mut e2 = 0.;
            let mut dm = 0.;
            let mut ed = 0.;
            for s in 0..4 {
                let v =
                    (y[i][s] - x[i][s]) / k - 0.5 * (f[i][s] + h[s]) + (h[s] - f[i][s]) / (2. * k);
                if s == 2 {
                    ed = v * v;
                } else if s == 3 {
                    dm = v.abs()
                        + (node.b[3] - 0.5 * k * (f[i][3] - h[3])).abs() * (1. - 1. / k) / k;
                } else {
                    e2 += v * v;
                }
            }
            if i >= l {
                def += 0.05 * e2;
                td += 0.05 * ed;
                continue;
            }
            def += e2 / vol;
            td += ed / vol;
            let u = node.pt;
            let a = x[i][0] + f[i][0] + f[i][3];
            let b = x[i][1] + f[i][1] + f[i][3];
            let c = y[i][0] + h[0] + h[3];
            let d = y[i][1] + h[1] + h[3];
            let p0 = a * b - 0.0225;
            let p1 = c * d - 0.0225;
            let he = node.b;
            let bx = 0.25 * he[0].abs();
            let by = 0.25 * he[1].abs();
            let high = a.abs().max(c.abs()) * by
                + b.abs().max(d.abs()) * bx
                + bx * by
                + 0.25 * ((c - a) * (d - b)).abs();
            let kink = if p0 * p1 < 0. {
                (p0 * p1 / (p1 - p0)).abs()
                    * (1. - 8. * x[i][3]).abs().max((1. - 8. * y[i][3]).abs())
            } else {
                0.
            };
            let excess = p0.abs().max(p1.abs()) + high;
            let bnd = 32.
                * (if p0.min(p1) > high {
                    u.hi
                } else if p0.max(p1) < -high {
                    1. - u.lo
                } else {
                    u.free
                } * high
                    + he[3].abs() * excess
                    + ((y[i][3] - x[i][3]) * (p1 - p0)).abs()
                    + kink);

            let ceiling = 128. * excess;
            let floor = 128.
                * (if p0 * p1 <= 0. {
                    0.
                } else {
                    p0.abs().min(p1.abs()) - high
                })
                .max(0.);
            let lipid = (sq(a.abs().max(c.abs()) + bx) + sq(b.abs().max(d.abs()) + by)).sqrt();
            let change = lim * (lipid + 0.5 * lim);
            let prev = self.weights[i];
            let reach = radius / prev.max(weight).sqrt();
            let ratio = if p0.min(p1) > high + change {
                u.hi + 4. * reach
            } else if p0.max(p1) < -high - change {
                1. - u.lo + 4. * reach
            } else {
                u.free + 4. * reach
            }
            .min(1.);
            let rho = 32. * ratio * (lipid + 0.5 * lim);
            let skew = 32. * ratio * ((a - b).abs().max((c - d).abs()) + bx + by + 0.71 * lim);
            let beta = 0.5 * (n * n) as f64 * u.slope * node.feed;
            let w = if prev == 0. {
                (1.2 * (beta / (rho + 0.2)).powf(2. / 3.) + ceiling / (rho + 0.5))
                    .clamp(weight, 2000.)
            } else {
                prev
            };
            self.weights[i] = w;
            dye = dye.max(0.5 * (n * n) as f64 * u.slope * node.dye / w);
            react += (2. + w) * bnd * bnd / vol;
            def += w * sq(dm) / vol;
            let add = ((bx - a.min(c)).max(by - b.min(d))).max(0.);
            let ll = (2f64.sqrt() - 1.) * skew + 64. * add + dt * (2. + w) * rho * rho;
            let cross = 2f64.sqrt() * ceiling + w.max(dt * (2. + w) * ceiling - w) * rho;
            let mm = (1.25 * beta + dt * (2. + w) * ceiling * ceiling) / w - 2. * floor;
            let off = cross / w.sqrt();
            let coeff = 0.5 * (ll + mm + ((ll - mm).powi(2) + 4. * off * off).sqrt());
            let amp = coeff / (1. - dt * 1.25 * beta / w);
            if dt * 1.25 * beta >= w || !amp.is_finite() {
                acc.e = f64::INFINITY;
                return;
            }
            if amp > g {
                let pair = (
                    (a + b).min(c + d) - bx - by - 0.71 * lim,
                    (a + b).max(c + d) + bx + by + 0.71 * lim,
                );
                let minratio = (if p0.min(p1) > high + change {
                    u.lo
                } else if p0.max(p1) < -high - change {
                    1. - u.hi
                } else {
                    u.lo.min(1. - u.hi)
                } - 4. * reach)
                    .max(0.);
                let small = 32. * if pair.0 < 0. { ratio } else { minratio } * pair.0;
                let large = 32. * ratio * pair.1.max(0.);
                let ok = |s: f64| {
                    let z = 1. + dt * s;
                    for c in [floor, ceiling] {
                        let gap = w * s - 1.25 * z * beta + 2. * w * c - dt * (2. + w) * c * c;
                        if gap <= 0. {
                            return false;
                        }
                        let r = w - dt * (2. + w) * c;
                        let h = 0.5 * (dt * (2. + w) + r * r / gap);
                        let j = c * r / gap - 1.;
                        let v = s - h * skew * skew;
                        if v < 0. {
                            return false;
                        }
                        for a in [small, large] {
                            let u = s - h * a * a - 2. * j * a - 2. * c * c / gap;
                            let t = skew * (h * a + j);
                            if u < 0. || u * v < t * t {
                                return false;
                            }
                        }
                    }
                    true
                };
                if !ok(g) {
                    let mut upper = amp;
                    let mut lower = g;
                    for _ in 0..8 {
                        let s = 0.5 * (upper + lower);
                        if ok(s) {
                            upper = s
                        } else {
                            lower = s
                        }
                    }
                    g = upper;
                }
            }
        }
        let multiplier = (1. + dt * g).sqrt();
        let rate = multiplier.powi(count as i32);
        let em = if multiplier > 1. {
            (rate - 1.) / (multiplier - 1.)
        } else {
            k
        };
        let reaction = if count > 1 { react.sqrt() } else { 0. };
        let average = (8. / 15.) * (1. - k.powi(-4));
        let es = rate * rate * dt * k * 5. * average * sf;
        acc.e = (sq(rate * acc.e) + es).sqrt() + em * (def.sqrt() + dt * reaction);
        acc.t = (sq(acc.t) + time * sq(dye.sqrt() * acc.e + (average * st).sqrt())).sqrt()
            + k * td.sqrt();
        acc.space += (time * sf).sqrt();
        acc.reaction += reaction * time;
        acc.defect += def.sqrt() * k;
        acc.gain += rate.ln();
        acc.peak = acc.peak.max(g * 0.5);
    }
}
