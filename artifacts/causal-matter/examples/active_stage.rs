//! Development comparator. No error certificate or fallback.
#[path = "active/drives.rs"]
mod drives;
#[path = "active/stage.rs"]
mod stage;
use causal_matter::mineral::{Model, Pulse};
use stage::*;
pub fn reference(n: usize, seed: u64, ps: &[Pulse]) -> Vec<Row> {
    let model = Model::new(n, seed);
    let mut x = model.initial();
    ps.iter()
        .map(|p| {
            let a = model.advance(&mut x, p);
            let mut r = [0.; 76];
            for (i, b) in a.flux.iter().enumerate() {
                r[3 * i..3 * i + 3].copy_from_slice(&[b.a / 0.05, b.b / 0.05, b.t / 0.05]);
            }
            let c = a.inventory;
            r[72..].copy_from_slice(&[c.a, c.b, c.t, 4. * c.m]);
            r
        })
        .collect()
}
fn main() {
    println!("n\tcase\tspan\tfull\tstages\tmin\tmax_m\terror\tbalance");
    for key in std::env::args().skip(1) {
        let (n, id) = key.split_once(':').unwrap();
        let n = n.parse::<usize>().unwrap();
        let id = id.parse::<usize>().unwrap();
        let (seed, ps) = drives::protocol(id);
        let truth = reference(n, seed, &ps);
        for h in [0.001, 0.002, 0.004, 0.008] {
            let mut grid = Domain::new(n, seed);
            let mut x = filled(n);
            let mut w = Scratch::new(n);
            let mut err = 0f64;
            let mut drift = 0f64;
            let mut low = 0f64;
            let mut peak = 0f64;
            let mut mass = [0.; 3];
            let mut stages = 0;
            let mut full = 0;
            for (p, r) in ps.iter().zip(&truth) {
                install(&mut x, p);
                let k = steps(n, p);
                let dt = p.duration / k as f64;
                full += k;
                let mut t = 0;
                while t < k {
                    let span = if t < 10 {
                        1
                    } else {
                        (t / 2 + 1).min((h / dt).ceil() as usize)
                    }
                    .min(k - t);
                    let mix = recurrence(span);
                    w.advance(&mut grid, p, dt, &x, &mix);
                    std::mem::swap(&mut x, &mut w.prev);
                    stages += mix.len() + 1;
                    t += span;
                    for c in &x {
                        for &v in c {
                            assert!(v.is_finite());
                            low = low.min(v)
                        }
                        peak = peak.max(c[3]);
                    }
                }
                let y = observe(&x, p);
                for j in 0..76 {
                    err = err.max((r[j] - y[j]).abs());
                    if j < 72 {
                        mass[j % 3] += 0.05 * y[j];
                    }
                }
                for j in 0..3 {
                    drift = drift
                        .max((mass[j] - y[72 + j] - if j < 2 { 0.25 * y[75] } else { 0. }).abs());
                }
            }
            println!(
                "{n}\t{id}\t{h}\t{full}\t{stages}\t{low:.5e}\t{peak:.5e}\t{err:.6e}\t{drift:.4e}"
            );
        }
    }
}
