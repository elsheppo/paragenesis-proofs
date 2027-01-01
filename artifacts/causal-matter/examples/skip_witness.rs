//! Interval witness for the loss of a small deposit's address.
//! Starting clean, a single equal-reactant patch is followed by an identical
//! tracer read in each specimen. All constants below refer to MINERAL.md.
use causal_matter::mineral::{Model, Pulse, Water};
use std::ops::{Add, Div, Mul, Sub};
#[derive(Default, Clone, Copy, Debug)]
struct I(f64, f64);
const ZERO: I = I(0., 0.);
const ONE: I = I(1., 1.);
fn p(x: f64) -> I {
    I(x, x)
}
fn decimal(x: f64) -> I {
    I(x.next_down(), x.next_up())
}
impl Add for I {
    type Output = I;
    fn add(self, b: I) -> I {
        I((self.0 + b.0).next_down(), (self.1 + b.1).next_up())
    }
}
impl Sub for I {
    type Output = I;
    fn sub(self, b: I) -> I {
        I((self.0 - b.1).next_down(), (self.1 - b.0).next_up())
    }
}
impl Mul for I {
    type Output = I;
    fn mul(self, b: I) -> I {
        if self.0 >= 0. && b.0 >= 0. {
            return I((self.0 * b.0).next_down(), (self.1 * b.1).next_up());
        }
        let a = self.0 * b.0;
        let d = self.1 * b.1;
        let e = self.0 * b.1;
        let f = self.1 * b.0;
        I(
            a.min(d).min(e).min(f).next_down(),
            a.max(d).max(e).max(f).next_up(),
        )
    }
}
impl Div for I {
    type Output = I;
    fn div(self, b: I) -> I {
        assert!(self.0 >= 0. && b.0 > 0.);
        I((self.0 / b.1).next_down(), (self.1 / b.0).next_up())
    }
}
impl I {
    fn clip(self, m: f64) -> Self {
        assert!(self.0 <= self.1 && self.1 >= 0. && self.0 <= m);
        I(self.0.max(0.), self.1.min(m))
    }
    fn contains(self, x: f64) -> bool {
        self.0 <= x && x <= self.1
    }
    fn width(self) -> f64 {
        (self.1 - self.0).next_up()
    }
    fn sep(self, b: I) -> f64 {
        (self.0 - b.1)
            .next_down()
            .max((b.0 - self.1).next_down())
            .max(0.)
    }
}
fn sample(seed: u64, pos: [I; 3]) -> I {
    let mut key = seed;
    let mut draw = || {
        key = key.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = key;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        decimal(0.03) * (p(((z ^ (z >> 31)) >> 11) as f64) / p((1u64 << 52) as f64) - ONE)
    };
    let mut warp = |u: I, v: I, w: I| {
        u + p(4.)
            * u
            * (ONE - u)
            * (draw() + draw() * (p(2.) * v - ONE) + draw() * (p(2.) * w - ONE))
    };
    let [x, y, z] = pos;
    let (x, y, z) = (warp(x, y, z), warp(y, z, x), warp(z, x, y));
    let outside = |a: I, b: I| {
        let r = (a * a + b * b).clip(100.) / (decimal(0.12) * decimal(0.12));
        ONE - ONE / (ONE + r * r)
    };
    let mut q = outside(y - p(0.25), z - decimal(0.35)) * outside(y - p(0.75), z - decimal(0.65));
    for c in [p(0.25), p(0.75)] {
        q = q * outside(x - c, z - (decimal(0.2) + decimal(0.6) * y)) * outside(x - c, y - p(0.5));
    }
    ONE - decimal(0.85) * q
}

#[derive(Default, Clone, Copy)]
struct Site {
    a: I,
    t: I,
    m: I,
}
fn react(a: f64, m: f64, dt: I) -> (I, I) {
    let e = p(a) * p(a) - decimal(0.0225);
    let pos = I(e.0.max(0.), e.1.max(0.));
    let neg = I(e.0.min(0.), e.1.min(0.));
    let r = dt * p(32.) * (pos * (ONE - p(4.) * p(m)) + neg * p(4.) * p(m));
    (p(a) - r, p(m) + r)
}
// Given fixed old coefficients, each row is monotone in the whole dissolved
// field. Evaluate the row at the low vector and the high vector separately.
fn flow(a: I, b: I, w: I) -> I {
    let l = (b.0 - a.0).next_down();
    let h = (b.1 - a.1).next_up();
    I(
        (l * if l < 0. { w.1 } else { w.0 }).next_down(),
        (h * if h < 0. { w.0 } else { w.1 }).next_up(),
    )
}
fn add_edge(x: Site, y: Site, d: &mut Site, w: I) {
    d.a = d.a + flow(x.a, y.a, w);
    d.t = d.t + flow(x.t, y.t, w);
}
struct Graph {
    n: usize,
    g: Vec<I>,
    connections: Vec<(usize, usize)>,
    baths: [Vec<usize>; 24],
}
impl Graph {
    fn new(n: usize, seed: u64, model: &Model) -> Self {
        let mut g = vec![];
        let mut connections = vec![];
        let mut baths: [Vec<usize>; 24] = Default::default();
        for i in 0..n.pow(3) {
            let position = [1, n, n * n].map(|s| p((i / s % n) as f64 + 0.5) / p(n as f64));
            let v = sample(seed, position);
            assert!(v.contains(model.diffusivity(i, 0.)) && v.0 > 0.);
            g.push(v);
            for (j, s) in [1, n, n * n].into_iter().enumerate() {
                let q = i / s % n;
                if q + 1 < n {
                    connections.push((i, i + s));
                }
                if q == 0 || q + 1 == n {
                    let [a, b] = [[n, n * n], [1, n * n], [1, n]][j];
                    let port = j * 8
                        + usize::from(q > 0) * 4
                        + (i / a % n) / (n / 2)
                        + 2 * ((i / b % n) / (n / 2));
                    baths[port].push(i);
                }
            }
        }
        Self {
            n,
            g,
            connections,
            baths,
        }
    }
    fn advance(&self, x: &mut [Site], which: Option<usize>, millis: usize) -> [Site; 24] {
        let n = self.n;
        let k = (millis * (10 * n * n + 256)).div_ceil(1000);
        let dt = p(millis as f64) / p((1000 * k) as f64);
        let rate = p((n * n) as f64) * dt;
        let inv = p(20.) / p(n.pow(3) as f64);
        let offset = p(0.5) / p(n as f64);
        let mut w = [Site::default(); 24];
        if let Some(j) = which {
            w[j].a = ONE;
        } else {
            for c in &mut w {
                c.t = ONE;
            }
        }
        let mut d = vec![ZERO; x.len()];
        let mut y = vec![Site::default(); x.len()];
        for _ in 0..k {
            for i in 0..x.len() {
                let f = (ONE - p(4.) * x[i].m).clip(1.);
                d[i] = self.g[i] * (decimal(0.01) + decimal(0.99) * f * f * f);
                y[i] = x[i];
            }
            for &(i, j) in &self.connections {
                // The harmonic mean increases in each input.
                let hm = |a: f64, b: f64| rate * p(2.) * p(a) * p(b) / (p(a) + p(b));
                let h = I(hm(d[i].0, d[j].0).0, hm(d[i].1, d[j].1).1);
                add_edge(x[i], x[j], &mut y[i], h);
                add_edge(x[j], x[i], &mut y[j], h);
            }
            for (port, bath) in w.iter_mut().enumerate() {
                if which.is_some_and(|a| a != port) {
                    continue;
                }
                let old = *bath;
                for &i in &self.baths[port] {
                    let h = dt * p(n as f64) / (p(0.125) + offset / d[i]);
                    add_edge(x[i], old, &mut y[i], h);
                    add_edge(old, x[i], bath, h * inv);
                }
                bath.a = bath.a.clip(1.);
                bath.t = bath.t.clip(1.);
            }
            for (c, z) in x.iter_mut().zip(&y) {
                let a = z.a.clip(1.);
                let low = react(a.0, c.m.0, dt);
                let high = react(a.1, c.m.1, dt);
                c.a = I(low.0 .0, high.0 .1).clip(1.);
                c.m = I(low.1 .0, high.1 .1).clip(0.25);
                c.t = z.t.clip(1.);
            }
        }
        w
    }
}
struct ResultRow {
    mean: I,
    solid: I,
    flux: [I; 24],
    at: usize,
}
fn measure(graph: &Graph, model: &Model, at: usize, time: usize) -> ResultRow {
    let l = graph.g.len();
    let mut x = vec![Site::default(); l];
    graph.advance(&mut x, Some(at), time);
    let mean = x.iter().fold(ZERO, |s, x| s + x.a).clip(l as f64) / p(l as f64);
    let solid = x.iter().fold(ZERO, |s, x| s + x.m).clip(l as f64 / 4.) / p(l as f64 / 4.);
    let mut actual = model.initial();
    let mut load = Pulse {
        duration: time as f64 / 1000.,
        ..Pulse::default()
    };
    load.baths[at] = Some(Water {
        a: 1.,
        b: 1.,
        t: 0.,
    });
    let ref1 = model.advance(&mut actual, &load);
    assert!(mean.contains(ref1.inventory.a) && solid.contains(4. * ref1.inventory.m));
    let w = graph.advance(&mut x, None, 40);
    let ref2 = model.advance(
        &mut actual,
        &Pulse {
            duration: 0.04,
            baths: [Some(Water {
                a: 0.,
                b: 0.,
                t: 1.,
            }); 24],
        },
    );
    let flux = std::array::from_fn(|j| ONE - w[j].t);
    for (v, u) in flux.iter().zip(ref2.spent) {
        assert!(v.contains(1. - u.unwrap().t));
    }
    ResultRow {
        mean,
        solid,
        flux,
        at,
    }
}
fn main() {
    println!("n\tseed\twrite_thousandths\tports\tmin_a\tmax_a\tmin_m4\tmax_m4\tgap\tfrom\tto\tprobe_port\twidest_read_interval\tpairs\tdiameter_upper\tclean_upper\tclean_inventory_upper");
    for a in std::env::args().skip(1) {
        let params: Vec<_> = a.split(',').map(|s| s.parse::<usize>().unwrap()).collect();
        let n = params[0];
        let seed = params[1] as u64;
        let time = params[2];
        let count = params[3];
        assert!(
            n.is_power_of_two()
                && (4..=64).contains(&n)
                && (2..=24).contains(&count)
                && (1..=100).contains(&time)
        );
        let model = Model::new(n, seed);
        let graph = Graph::new(n, seed, &model);
        let v: Vec<_> = (0..count)
            .map(|j| measure(&graph, &model, j, time))
            .collect();
        let clean = graph
            .advance(&mut vec![Site::default(); n.pow(3)], None, 40)
            .map(|y| ONE - y.t);
        let upper = |a: I, b: I| (a.1 - b.0).max(b.1 - a.0).next_up();
        let mut diameter = 0f64;
        let mut empty = 0f64;
        let mut inventory = 0f64;
        let mut sep = 1.;
        let mut ij = (0, 0, 0);
        let mut width = 0f64;
        let (mut al, mut ah, mut ml, mut mh) = (1f64, 0f64, 1f64, 0f64);
        for r in &v {
            al = al.min(r.mean.0);
            ah = ah.max(r.mean.1);
            ml = ml.min(r.solid.0);
            mh = mh.max(r.solid.1);
            for x in r.flux {
                width = width.max(x.width());
            }
            let gap = r
                .flux
                .iter()
                .zip(clean)
                .fold(ZERO, |s, (u, c)| s + (*u - c))
                * decimal(0.05);
            inventory = inventory.max(upper(gap, ZERO));
            for (a, b) in r.flux.iter().zip(clean) {
                empty = empty.max(upper(*a, b));
            }
            for s in &v[..r.at] {
                for (a, b) in r.flux.iter().zip(s.flux) {
                    diameter = diameter.max(upper(*a, b));
                }
                let (j, d) = (0..24)
                    .map(|j| (j, r.flux[j].sep(s.flux[j])))
                    .max_by(|a, b| a.1.total_cmp(&b.1))
                    .unwrap();
                if d < sep {
                    sep = d;
                    ij = (r.at, s.at, j);
                }
            }
        }
        if seed == 17 && count == 24 && time == 16 && matches!(n, 8 | 16 | 32) {
            assert!(al > decimal(0.005).1 && ah < decimal(0.015).0);
            assert!(ml > 0. && mh < decimal(0.005).0);
            if n == 8 {
                assert!(
                    empty < decimal(0.01).0
                        && inventory < decimal(0.01).0
                        && diameter < decimal(0.01).0
                );
            } else {
                assert!(sep > decimal(0.02).1);
            }
        }
        println!("{n}\t{seed}\t{time}\t{count}\t{al:.17e}\t{ah:.17e}\t{ml:.17e}\t{mh:.17e}\t{sep:.17e}\t{}\t{}\t{}\t{width:.17e}\t{}\t{diameter:.17e}\t{empty:.17e}\t{inventory:.17e}",ij.0,ij.1,ij.2,count*(count-1)/2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn first_exposure_can_have_exactly_zero_solid() {
        let model = Model::new(4, 17);
        let g = Graph::new(4, 17, &model);
        let v = measure(&g, &model, 0, 1);
        assert!(v.solid.contains(0.) && v.solid.width() < 1e-14);
        let clean = g
            .advance(&mut vec![Site::default(); 64], None, 40)
            .map(|w| ONE - w.t);
        for (actual, z) in v.flux.into_iter().zip(clean) {
            assert_eq!(actual.sep(z), 0.);
            assert!(actual.width() < 1e-11);
        }
    }

    #[test]
    fn a_cell_on_three_faces_participates_in_three_separate_baths() {
        let n = 8;
        let model = Model::new(n, 17);
        let graph = Graph::new(n, 17, &model);
        let mut seen = vec![0u32; n.pow(3)];
        for (j, face) in graph.baths.iter().enumerate() {
            assert_eq!(face.len(), n * n / 4);
            for &i in face {
                assert_eq!(seen[i] & (1 << j), 0);
                seen[i] |= 1 << j;
            }
        }
        assert_eq!(seen[0], 1 | (1 << 8) | (1 << 16));
        assert_eq!(seen[n.pow(3) - 1], (1 << 7) | (1 << 15) | (1 << 23));
        assert_eq!(seen[1 + n + n * n], 0);
        assert_eq!(graph.connections.len(), 3 * n * n * (n - 1));
    }

    #[test]
    fn sign_sensitive_flow_encloses_the_row_even_across_a_gradient_reversal() {
        let a = I(0.2, 0.8);
        let b = I(0.1, 0.9);
        let w = I(0.05, 0.8);
        let row = a + flow(a, b, w);
        for x in [a.0, 0.5, a.1] {
            for y in [b.0, 0.5, b.1] {
                for weight in [w.0, 0.5, w.1] {
                    assert!(row.contains(x + weight * (y - x)));
                }
            }
        }
    }
}
