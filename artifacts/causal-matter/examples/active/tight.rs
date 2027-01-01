//! Signed polynomial remainders and face-specific damping.
//! Condition the liquid sum and difference on the same kinetic slope.
#[path = "kinetic.rs"]
mod kinetic;
#[derive(Debug, Default, Clone, Copy)]
struct Range(f64, f64);
impl Range {
    fn hull(a: f64, b: f64) -> Self {
        Self(a.min(b), a.max(b))
    }
    fn add(self, b: Self) -> Self {
        Self(self.0 + b.0, self.1 + b.1)
    }
    fn shift(self, b: f64) -> Self {
        Self(self.0 + b, self.1 + b)
    }
    fn times(self, b: f64) -> Self {
        Self::hull(self.0 * b, self.1 * b)
    }
    fn mul(self, b: Self) -> Self {
        let a = self.times(b.0);
        let c = self.times(b.1);
        Self(a.0.min(c.0), a.1.max(c.1))
    }
    fn mag(self) -> f64 {
        self.0.abs().max(self.1.abs())
    }
}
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
    hat: Range,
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
        // Bound the ratio in the same Bernstein basis on each half.
        let mut fac = 0f64;
        let middle = (x0 + x1) * 0.5;
        for (a, z) in [(x0, middle), (middle, x1)] {
            let p = a * a + a * hi + hi * hi;
            let q = a * z + (a + z) * hi * 0.5 + hi * hi;
            let r = z * z + z * hi + hi * hi;
            let num = [p * p, p * q, (p * r + 2. * q * q) / 3., q * r, r * r];
            let den = [
                a * a * a,
                a * a * (a + 3. * z) / 4.,
                a * z * (a + z) * 0.5,
                z * z * (3. * a + z) / 4.,
                z * z * z,
            ];
            for (v, d) in num.into_iter().zip(den) {
                fac = fac.max(v / (g * (0.01 + 0.99 * d)));
            }
        }
        let slope = sq(3.96 * g / alo) * fac;
        let chord = Range::hull(u0, u1);
        let sec = Range(
            sq(lo) + lo * chord.0 + sq(chord.0),
            sq(hi) + hi * chord.1 + sq(chord.1),
        );
        let hat = chord
            .shift(u0 + u1)
            .times(sq(u1 - u0))
            .add(sec.times(4. * b))
            .times(-0.99 * g);
        Self {
            d0,
            d1,
            alo,
            ahi,
            dlo,
            dhi,
            curve,
            hat,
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
            let ratio = |a: Point, b: Point| {
                let true_ratio = Range(b.alo / (a.ahi + b.alo), b.ahi / (a.alo + b.ahi));
                let chord_ratio = Range::hull(b.d0 / (a.d0 + b.d0), b.d1 / (a.d1 + b.d1));
                true_ratio.mul(chord_ratio)
            };
            let sums = Range::hull(u.d0 + v.d0, u.d1 + v.d1);
            let hat = ratio(u, v)
                .mul(u.hat)
                .add(ratio(v, u).mul(v.hat))
                .times(2.)
                .add(Range(aa * sums.0 / sums.1, aa));
            let face = Range(hm(u.alo, v.alo), top);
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
            let mut force = [0.; 2];
            for s in 0..3 {
                let t = usize::from(s == 2);
                let a0 = x[i][s] - x[j][s];
                let a1 = y[i][s] - y[j][s];
                let peak = a0.abs().max(a1.abs());
                let curve = (a.b[s] - b.b[s]).abs();
                let signed = face
                    .times(a.b[s] - b.b[s])
                    .add(hat.mul(Range::hull(a0, a1)))
                    .shift(-(h1 - h0) * (a1 - a0))
                    .mag();
                let absolute = top * curve + ah * peak + (h1 - h0).abs() * (a1 - a0).abs();
                space[t] += price * sq(absolute.min(signed)) / bottom;
                force[t] += sq(top * (peak + 0.25 * curve));
            }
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
        let mut joint = 0.;
        let mut td = 0.;
        let mut react = 0.;
        let mut worst = 0f64;
        for i in 0..l {
            let a = self.nodes[i].pt;
            let beta = 0.5 * (n * n) as f64 * a.slope * self.nodes[i].feed;

            worst = worst.max(beta / self.weights[i].max(weight));
        }
        // bound on each pre-reaction liquid in this block
        let sf = space[0] * 0.0625 * (n * n) as f64 / vol;
        let st = space[1] * 0.0625 * (n * n) as f64 / vol;
        let lim = (vol * (trial * trial + dt * sq(worst.sqrt() * trial + sf.sqrt()))).sqrt();
        for (i, node) in self.nodes.iter().enumerate() {
            let h = self.end[i];
            let mut e2 = 0.;
            let mut defects = [0.; 4];
            let mut dm = 0.;
            let mut ed = 0.;
            for s in 0..4 {
                let v =
                    (y[i][s] - x[i][s]) / k - 0.5 * (f[i][s] + h[s]) + (h[s] - f[i][s]) / (2. * k);
                defects[s] = v;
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
                joint += 0.05 * e2;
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
            let cap = 2f64.sqrt() * 1.023;
            let lim = lim.min(lipid + cap);
            let mid = (lipid + 0.5 * lim).min(0.5 * (lipid + cap));
            let change = lim * mid;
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
            let rho = 32. * ratio * mid;
            let diff = (a - b).abs().max((c - d).abs()) + bx + by;
            let skew0 = (diff + 0.71 * lim).min((diff + 1.) * 0.5);
            let skew = 32. * ratio * skew0;
            let beta = 0.5 * (n * n) as f64 * u.slope * node.feed;
            let w = if prev == 0. {
                (1.2 * (beta / (rho + 0.2)).powf(2. / 3.) + ceiling / (rho + 0.5))
                    .clamp(weight, 2000.)
            } else {
                prev
            };
            self.weights[i] = w;
            joint += kinetic::Kinetic {
                k,
                dt,
                w,
                a,
                b,
                c,
                d,
                m: x[i][3],
                end: y[i][3],
                ba: he[0],
                bb: he[1],
                bm: he[3],
                raw: 0.5 * k * (f[i][3] - h[3]),
                p: p0,
                q: p1,
                lo: u.lo,
                hi: u.hi,
                high,
                def: defects,
            }
            .mean()
                / vol;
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
                let small = (a + b).min(c + d) - bx - by;
                let large = (a + b).max(c + d) + bx + by;
                let pair = (
                    (small - 0.71 * lim).max(small / 2.),
                    (large + 0.71 * lim).min(large / 2. + 1.023),
                );
                let minratio = (if p0.min(p1) > high + change {
                    u.lo
                } else if p0.max(p1) < -high - change {
                    1. - u.hi
                } else {
                    u.lo.min(1. - u.hi)
                } - 4. * reach)
                    .max(0.);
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
                        for q in [minratio, ratio] {
                            let skew = 32. * q * skew0;
                            let v = s - h * skew * skew;
                            if v < 0. {
                                return false;
                            }
                            for a in [32. * q * pair.0, 32. * q * pair.1] {
                                let u = s - h * a * a - 2. * j * a - 2. * c * c / gap;
                                let t = skew * (h * a + j);
                                if u < 0. || u * v < t * t {
                                    return false;
                                }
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
        let spatial = 5. * dt * average * sf;
        let es = (rate + sq(rate - 1.) / 14.) * k * spatial;
        let geometric = em * (rate + 1.) / (multiplier + 1.);
        let linear = em * (def.sqrt() + dt * reaction);
        let square = (k * joint * geometric).sqrt();
        // Average the bounds on the old states twice, before and after
        // carrying the prefix to the terminal time. Both are upper bounds.
        let direct = (geometric / k * sq(acc.e) + spatial * (geometric * 0.5 - 1.).max(0.)).sqrt()
            + (linear * ((k - 1.) * (2. * k - 1.) / (6. * k * k)).sqrt())
                .min(square * ((k - 1.) / (2. * k)).sqrt());
        acc.e = (sq(rate * acc.e) + es).sqrt() + linear.min(square);
        let carried = (geometric / k).sqrt() / rate * acc.e;
        let rms = carried.min(direct);
        acc.t = (sq(acc.t) + time * sq(dye.sqrt() * rms + (average * st).sqrt())).sqrt()
            + k * td.sqrt();
        acc.space += (time * sf).sqrt();
        acc.reaction += reaction * time;
        acc.defect += def.sqrt() * k;
        acc.gain += rate.ln();
        acc.peak = acc.peak.max(g * 0.5);
    }
}

#[cfg(test)]
mod test {
    use super::*;
    #[test]
    fn signed_face_encloses_interior_fluxes() {
        let mut seed = 975381u64;
        let mut draw = || {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (seed >> 11) as f64 / (1u64 << 53) as f64
        };
        for index in 0..20000 {
            let mut point = || {
                let g = 0.15 + 0.85 * draw();
                let x = 0.25 * draw();
                let y = 0.25 * draw();
                let b = 0.5 * draw() - x - y;
                (Point::new(g, x, y, b, 0.), [g, x, y, b])
            };
            let (u, t) = point();
            let (mut v, z) = point();
            let wall = index % 7 == 0;
            if wall {
                v = Point::wall(64)
            }
            let jump0 = 2. * draw() - 1.;
            let jump1 = 2. * draw() - 1.;
            let bend = 2. * draw() - 1.;
            let chord = Range::hull(u.d0 + v.d0, u.d1 + v.d1);
            let delta = hm(u.d1, v.d1) - hm(u.d0, v.d0);
            let ratio = |a: Point, b: Point| {
                Range(b.alo / (a.ahi + b.alo), b.ahi / (a.alo + b.ahi))
                    .mul(Range::hull(b.d0 / (a.d0 + b.d0), b.d1 / (a.d1 + b.d1)))
            };
            let scale = 2. * sq(u.d0 * v.d1 - u.d1 * v.d0) / (chord.0 * chord.1);
            let hat = ratio(u, v)
                .mul(u.hat)
                .add(ratio(v, u).mul(v.hat))
                .times(2.)
                .add(Range(scale / chord.1, scale / chord.0));
            let h = Range(hm(u.alo, v.alo), hm(u.ahi, v.ahi));
            let bound = h
                .times(bend)
                .add(hat.mul(Range::hull(jump0, jump1)))
                .shift(-delta * (jump1 - jump0));
            for i in 1..16 {
                let p = i as f64 / 16.;
                let q = p * (1. - p);
                let chord = |x: f64, y: f64| (1. - p) * x + p * y;
                let now = |[g, x, y, b]: [f64; 4]| diff(g, 1. - 4. * (chord(x, y) + q * b));
                let real =
                    hm(now(t), if wall { v.d0 } else { now(z) }) * (chord(jump0, jump1) + q * bend);
                let e = real - chord(hm(u.d0, v.d0) * jump0, hm(u.d1, v.d1) * jump1);
                assert!(e >= q * bound.0 - 2e-14 && e <= q * bound.1 + 2e-14)
            }
        }
    }
}

#[cfg(test)]
mod path_attack {
    use super::*;
    use crate::stage::{filled, install, recurrence, steps, Scratch};
    use causal_matter::mineral::Water;

    // Deliberately pay for every missing fine state. Attack the interior
    // inequalities, including the scaled prefix and a nonzero entry error.
    #[test]
    fn expose_every_omitted_state() {
        let mut blocks = 0;
        let mut affected = 0;
        let mut prefixes = 0;
        let mut changing = [0; 2];
        for trial in 0..42 {
            let n = [8, 12, 16][trial % 3];
            let cells = n * n * n;
            let mut grid = Domain::new(n, (trial * 17289 + 53) as u64);
            let mut work = TubeWork::new(n);
            let mut scratch = Scratch::new(n);
            let mut truth = filled(n);
            let mut inc = filled(n);
            let mut x = filled(n);
            let mut acc = Tube::default();
            for pulse in 0..2 {
                let baths = std::array::from_fn(|i| {
                    let [a, b, t] = match (trial % 3, pulse, i % 3) {
                        (0, 0, _) => [0.95, 0.95, 0.25],
                        (1, 0, 0) => [1., 0., 1.],
                        (1, 0, _) => [0., 1., 0.],
                        (_, 0, _) => [0.43, 0.38, 0.6],
                        (_, _, 0) if trial % 2 == 0 => return None,
                        (_, _, 1) => [0., 0., 1.],
                        _ => [0.22, 0.17, 0.13],
                    };
                    Some(Water { a, b, t })
                });
                let p = Pulse {
                    duration: 0.12,
                    baths,
                };
                let dt = p.duration / steps(n, &p) as f64;
                install(&mut truth, &p);
                let advance = |grid: &mut Domain, prev: &mut [V], inc: &mut [V]| {
                    grid.eval(prev, &p, dt, inc);
                    for (v, q) in prev.iter_mut().zip(inc) {
                        for (s, t) in v.iter_mut().zip(q) {
                            *s += *t;
                        }
                    }
                };
                let k = if pulse == 0 {
                    2 + trial % 14
                } else {
                    1 + trial % 4
                };
                if pulse == 0 {
                    for _ in 0..steps(n, &p) - k {
                        advance(&mut grid, &mut truth, &mut inc);
                    }
                    x.clone_from_slice(&truth);
                } else {
                    install(&mut x, &p);
                }
                scratch.advance(&mut grid, &p, dt, &x, &recurrence(k));
                for v in &mut scratch.prev {
                    let shift = v[3] - v[3].clamp(0., 0.25);
                    v[3] = v[3].clamp(0., 0.25);
                    v[0] += shift;
                    v[1] += shift;
                }
                let mut b = acc;
                work.measure(
                    &mut grid,
                    &p,
                    dt,
                    &x,
                    &scratch.initial,
                    &scratch.prev,
                    k,
                    &mut b,
                    2.,
                    0.0022,
                );
                if !(b.e <= 0.0022 && b.t <= 0.0022) {
                    break;
                }
                blocks += 1;
                affected += usize::from(acc.e > 0.);
                for j in 0..=k {
                    let u = j as f64 / k as f64;
                    let mut sum = [0.; 2];
                    for (i, v) in truth.iter().enumerate() {
                        let residual = |s: usize| {
                            v[s] - (x[i][s] * (1. - u)
                                + u * scratch.prev[i][s]
                                + u * (1. - u) * work.nodes[i].b[s])
                        };
                        let mu = if i < cells { 1. / cells as f64 } else { 0.05 };
                        sum[0] += mu * (sq(residual(0)) + sq(residual(1)));
                        sum[1] += mu * sq(residual(2));
                        if i < cells {
                            sum[0] += mu * work.weights[i] * sq(residual(3));
                            if j == k {
                                let dm = v[3] - x[i][3];
                                if dm.abs() > 1e-7 {
                                    changing[usize::from(dm > 0.)] += 1;
                                }
                            }
                        }
                    }
                    let scaled = b.e * ((b.gain - acc.gain) * (u - 1.)).exp();
                    assert!(sum[0].sqrt() <= scaled + 2e-13 && sum[1].sqrt() <= b.t + 2e-13);
                    prefixes += 1;
                    if j < k {
                        advance(&mut grid, &mut truth, &mut inc);
                    }
                }
                acc = b;
                x.clone_from_slice(&scratch.prev);
            }
        }
        eprintln!("{blocks} blocks, {prefixes} prefixes, {affected} with incoming error, changes {changing:?}");
        assert!(
            blocks >= 35 && affected >= 5 && prefixes >= 150 && changing.iter().all(|&v| v > 0)
        );
    }
}

#[cfg(test)]
mod refinements {
    use super::*;
    #[test]
    fn bernstein_covers_cubic_secants() {
        for i in 0..4000 {
            let g = 0.15 + 0.85 * (i * 541 % 801) as f64 / 800.;
            let m0 = (i * 11 % 439) as f64 / 1752.;
            let m1 = (i * 17 % 377) as f64 / 1504.;
            let b = (0.5 * (i * 71 % 359) as f64 / 358.) - m0 - m1;
            let reach = (i % 49) as f64 / 196.;
            let p = Point::new(g, m0, m1, b, reach);
            let lo = (p.lo - 4. * reach).max(0.);
            let hi = (p.hi + 4. * reach).min(1.);
            for j in 0..65 {
                let z = lo + (hi - lo) * j as f64 / 64.;
                let v = sq(3.96 * g * (z * z + z * p.hi + p.hi * p.hi) / p.alo) / diff(g, z);
                assert!(v <= p.slope * (1. + 2e-14));
            }
        }
    }

    #[test]
    fn weighted_time_inequalities_against_sums() {
        for k in (1..=150).chain([300, 401, 512, 1024, 2000, 10000]) {
            let n = k as f64;
            for a in [0., 0.001, 0.01, 0.3, 1., 3., 10., 55.] {
                let m = (a / n).exp();
                let mut s = 0.;
                let mut rms = 0.;
                let mut h = 0.;
                let mut g = 0.;
                let mut h2 = 0.;
                let mut g1 = 0.;
                for j in 0..k {
                    let u = j as f64 / n;
                    rms += s;
                    h2 += sq(h);
                    g1 += g;
                    s = m * m * (s + sq(4. * u * (1. - u)));
                    h = 1. + h * m;
                    g = 1. + g * m * m;
                }
                let q = m.powi(k);
                let av = 8. / 15. * (1. - n.powi(-4));
                let le = |x: f64, y: f64| {
                    assert!(
                        x <= y.max(0.) * (1. + 2e-11) + 1e-12,
                        "k={k}, a={a}, {x}>{y}"
                    )
                };
                le(s, n * av * (q + sq(q - 1.) / 14.));
                le(rms, n * av * (g * 0.5 - 1.));
                le(h2, h * h * (n - 1.) * (2. * n - 1.) / (6. * n));
                le(g1, g * (n - 1.) * 0.5);
            }
        }
    }
}
