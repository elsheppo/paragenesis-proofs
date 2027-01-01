//! Exploratory error decomposition. Diagnostics only.
#[path = "active/drives.rs"]
mod drives;
#[allow(dead_code)]
#[path = "active/stage.rs"]
mod stage;
#[path = "active/tube.rs"]
mod tube;
use stage::*;
use tube::*;
fn main() {
    println!("n case t k gain space reaction defect peak error dye attempt");
    for key in std::env::args().skip(1) {
        let v: Vec<_> = key.split(':').collect();
        let n = v[0].parse::<usize>().unwrap();
        let id = v[1].parse::<usize>().unwrap();
        let h = v[2].parse::<f64>().unwrap();
        let tail = v[3].parse::<f64>().unwrap();
        let weight = v[4].parse::<f64>().unwrap();
        let trial = v[5].parse::<f64>().unwrap();
        let (seed, ps) = drives::protocol(id);
        let mut grid = Domain::new(n, seed);
        let mut x = filled(n);
        let mut w = Scratch::new(n);
        let mut work = TubeWork::new(n);
        work.reset();
        let mut acc = Tube::default();
        let mut left = ps.iter().map(|p| p.duration).sum::<f64>();
        for p in &ps {
            install(&mut x, p);
            let k = steps(n, p);
            let dt = p.duration / k as f64;
            let mut t = 0;
            while t < k {
                let span = if left > tail || t < 10 {
                    1
                } else {
                    (t / 2 + 1).min((h / dt).ceil() as usize)
                }
                .min(k - t);
                let mix = recurrence(span);
                w.advance(&mut grid, p, dt, &x, &mix);
                if left <= tail {
                    let mut local = Tube {
                        e: acc.e,
                        t: acc.t,
                        ..Tube::default()
                    };
                    work.measure(
                        &mut grid, p, dt, &x, &w.initial, &w.prev, span, &mut local, weight, trial,
                    );
                    acc.e = local.e;
                    acc.t = local.t;
                    acc.gain += local.gain;
                    println!("{n} {id} {left:.6} {span} {:.3} {:.3e} {:.3e} {:.3e} {:.1} {:.3e} {:.3e} {:.2}",local.gain,local.space,local.reaction,local.defect,local.peak,acc.e,acc.t,acc.gain);
                }
                std::mem::swap(&mut x, &mut w.prev);
                t += span;
                left -= span as f64 * dt;
            }
        }
    }
}
