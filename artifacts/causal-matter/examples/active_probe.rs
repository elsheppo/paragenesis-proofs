//! Diagnostics on opened examples only. No skip decisions use these fields.
#[path = "active/drives.rs"]
mod drives;
use causal_matter::mineral::{Cell, Model, Pulse};
fn probe(n: usize, model: &Model, x: &[Cell], p: &Pulse) -> [f64; 8] {
    let h = 1. / n as f64;
    let dt = p.duration / (p.duration * (10 * n * n + 256) as f64).ceil();
    let mut z = [0f64; 8];
    for (i, c) in x.iter().enumerate() {
        let d = model.diffusivity(i, c.m);
        let mut b = 0.;
        let mut t = 0.;
        let mut skew = 0.;
        let mut a = 0.;
        let mut s = 0.;
        let mut w = 0.;
        for (axis, step) in [1, n, n * n].into_iter().enumerate() {
            for side in [0, 1] {
                let q = i / step % n;
                let (k, l, r, y) = if q == side * (n - 1) {
                    let [v, u] = [[n, n * n], [1, n * n], [1, n]][axis];
                    let patch =
                        axis * 8 + 4 * side + (i / v % n) / (n / 2) + 2 * ((i / u % n) / (n / 2));
                    if let Some(b) = p.baths[patch] {
                        (2. * d / (1. + 0.25 * n as f64 * d), b.a, b.b, b.t)
                    } else {
                        continue;
                    }
                } else {
                    let j = if side == 0 { i - step } else { i + step };
                    let g = model.diffusivity(j, x[j].m);
                    (2. * d * g / (d + g), x[j].a, x[j].b, x[j].t)
                };
                let u = k * (l - c.a);
                let v = k * (r - c.b);
                b += u * u + v * v;
                skew += (u - v) * (u - v);
                t += (k * (y - c.t)).powi(2);
                a += u;
                s += v;
                w += k;
            }
        }
        let pref = 11.88 * model.diffusivity(i, 0.) * (1. - 4. * c.m).powi(2) / d;
        let scale = pref.powi(2) / (2. * d * h * h * (2. - 12. * dt / (h * h)));
        let ax = c.a + dt * a / (h * h);
        let bx = c.b + dt * s / (h * h);
        let f = ax * bx - 0.0225;
        let k = 32. * if f >= 0. { 1. - 4. * c.m } else { 4. * c.m };
        let aa = k * (ax + bx);
        let bb = k * (ax - bx);
        let cc = 128. * f.abs();
        z[0] = z[0].max(scale * b);
        z[1] = z[1].max(scale * t);
        z[2] = z[2].max(aa);
        z[3] = z[3].max(cc);
        let factor = pref.powi(2) / (2. * d * h * h * (1.4 - w * dt / (h * h)));
        for j in 0..3 {
            let lambda = [1., 2., 5.][j];
            let beta = (0.5 * b + 0.25 * (lambda * lambda - 1.) * skew) * factor;
            let r = aa.hypot(bb / lambda);
            let mut lo = 0.;
            let mut hi = 5000.;
            for _ in 0..25 {
                let g = (lo + hi) / 2.;
                let c2 = (beta / (cc + g) + cc / (r + 1e-9)).max(1.);
                let diff = 2. * g - ((1. + c2) * (r * r + cc * cc / c2)).sqrt() + aa + cc;
                if diff >= beta / c2 {
                    hi = g
                } else {
                    lo = g
                }
            }
            z[4 + j] = z[4 + j].max(hi);
        }
        z[7] += (k * f).abs() / (x.len() as f64);
    }
    z
}
fn main() {
    println!("n\tcase\tpulse\ttime\tfrac\tmax_feed\tmax_tracer\tmax_sum\tmax_solid\tlocal1\tlocal2\tlocal5\tturnover");
    for key in std::env::args().skip(1) {
        let (n, c) = key.split_once(':').unwrap();
        let n: usize = n.parse().unwrap();
        let c: usize = c.parse().unwrap();
        let (seed, ps) = drives::protocol(c);
        let model = Model::new(n, seed);
        let mut x = model.initial();
        let mut time = 0.;
        for (j, p) in ps.iter().enumerate() {
            let rate = (10 * n * n + 256) as f64;
            let k = (rate * p.duration).ceil() as usize;
            let mut old = 0;
            let mut q = *p;
            for f in 0..=10 {
                let curr = k * f / 10;
                if curr > old {
                    q.duration = (curr - old) as f64 * (p.duration / k as f64);
                    let r = model.advance(&mut x, &q);
                    assert_eq!(r.substeps, curr - old);
                    q.baths = r.spent;
                }
                q.duration = p.duration;
                let z = probe(n, &model, &x, &q);
                print!(
                    "{n}\t{c}\t{j}\t{:.6}\t{f}",
                    time + p.duration * curr as f64 / k as f64
                );
                for v in z {
                    print!("\t{v:.6e}");
                }
                println!();
                old = curr;
            }
            time += p.duration;
        }
    }
}
