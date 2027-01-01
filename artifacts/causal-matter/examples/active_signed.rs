//! Diagnostic horizons. Reuse a dense start among attempts on open inputs only.
#[path = "active/long.rs"]
mod drives;
#[allow(dead_code)]
#[path = "active/stage.rs"]
mod stage;
#[path = "active/signed.rs"]
mod tube;
use stage::*;
use tube::*;
fn main() {
    println!("n\tcase\tspan\ttail\tcoverage\tstages\tblocks\tgain\tspace\treaction\tdefect\tpeak\terror\tdye\taccept");
    for key in std::env::args().skip(1) {
        let v: Vec<_> = key.split(':').collect();
        let n = v[0].parse::<usize>().unwrap();
        let id = v[1].parse::<usize>().unwrap();
        let (seed, ps) = drives::protocol(id);
        let mut grid = Domain::new(n, seed);
        let mut x = filled(n);
        let mut w = Scratch::new(n);
        let mut work = TubeWork::new(n);
        let hs = v[2]
            .split(',')
            .map(|s| s.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        let mut tails = v[3]
            .split(',')
            .map(|s| s.parse::<f64>().unwrap())
            .collect::<Vec<_>>();
        tails.sort_by(|a, b| b.total_cmp(a));
        let fast = v.get(4) == Some(&"fast");
        let mut left = ps.iter().map(|p| p.duration).sum::<f64>();
        let mut index = 0;
        for (pulse, p) in ps.iter().enumerate() {
            if index >= tails.len() {
                break;
            }
            install(&mut x, p);
            let k = steps(n, p);
            let dt = p.duration / k as f64;
            let mut j = 0;
            while j < k && index < tails.len() {
                if left <= tails[index] {
                    for &h in &hs {
                        let mut acc = Tube::default();
                        let mut stages = 0;
                        let mut blocks = 0;
                        let mut covered = 0.0f64;
                        let mut ok = true;
                        let mut z = x.clone();
                        work.reset();
                        'run: for (q, p) in ps.iter().enumerate().skip(pulse) {
                            let mut t = if q == pulse {
                                j
                            } else {
                                install(&mut z, p);
                                0
                            };
                            let k = steps(n, p);
                            let dt = p.duration / k as f64;
                            while t < k {
                                let size = h * (1. + 5. * (covered / left) * (covered / left));
                                let span = (t / 6 + 1).min((size / dt).ceil() as usize).min(k - t);
                                let mix = recurrence(span);
                                w.advance(&mut grid, p, dt, &z, &mix);
                                for a in &mut w.prev {
                                    let mn = a[3].clamp(0., 0.25);
                                    a[0] += a[3] - mn;
                                    a[1] += a[3] - mn;
                                    a[3] = mn;
                                }
                                stages += mix.len() + 1;
                                blocks += 1;
                                let mut goal = acc.e * 1.35 + 0.00001 * (32. / n as f64);
                                let mut local = acc;
                                for attempt in 0..4 {
                                    local = acc;
                                    work.measure(
                                        &mut grid, p, dt, &z, &w.initial, &w.prev, span,
                                        &mut local, 2., goal,
                                    );
                                    if local.e <= goal
                                        || !local.e.is_finite()
                                        || local.e > 0.0022
                                        || attempt == 3
                                    {
                                        break;
                                    }
                                    goal = local.e * 1.12;
                                    blocks += 1;
                                }
                                acc = local;
                                if !(acc.e <= goal
                                    && acc.e.max(acc.t) < 0.0022
                                    && acc.t.is_finite())
                                {
                                    ok = false;
                                    break 'run;
                                }
                                covered += dt * span as f64;
                                std::mem::swap(&mut z, &mut w.prev);
                                t += span;
                            }
                        }
                        println!("{n}\t{id}\t{h}\t{left:.6}\t{covered:.6}\t{stages}\t{blocks}\t{:.3}\t{:.3e}\t{:.3e}\t{:.3e}\t{:.1}\t{:.3e}\t{:.3e}\t{ok}",acc.gain,acc.space,acc.reaction,acc.defect,acc.peak,acc.e,acc.t);
                    }
                    index += 1;
                    continue;
                }
                let span = if fast && j > 16 {
                    (j / 3 + 1)
                        .min((0.002 / dt).ceil() as usize)
                        .min(((left - tails[index]) / dt).ceil() as usize)
                        .min(k - j)
                } else {
                    1
                };
                w.advance(&mut grid, p, dt, &x, &recurrence(span));
                std::mem::swap(&mut x, &mut w.prev);
                left -= span as f64 * dt;
                j += span;
            }
        }
    }
}
