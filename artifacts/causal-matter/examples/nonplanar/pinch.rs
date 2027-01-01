//! Stop at first geometric loss of an inlet. Never assemble a degenerate port.
use super::*;
#[derive(Debug)]
struct Contact {
    t: f64,
    b: f64,
    feed: f64,
    wall: f64,
    bypass: f64,
    tip: f64,
    dt: f64,
    profiles: Vec<Vec<f64>>,
}
#[derive(Clone, Copy)]
struct Mesh {
    n: usize,
    steps: usize,
    grade: f64,
    pinned: bool,
}
fn until_contact(mesh: Mesh, classes: &[(usize, f64)]) -> Contact {
    let Mesh {
        n,
        steps,
        grade,
        pinned,
    } = mesh;
    let x = nodes(n, grade);

    let eval = |lanes: &[Lane]| {
        let mut result = rates(&x, lanes);
        if pinned {
            // Inflow edge, assuming a flat extension into the reservoir.
            // Enforce the port trace at the endpoint. The paired node
            // inherits the remaining panel mass under trapezoidal weights.
            for (v, l) in result.speed.iter_mut().zip(lanes) {
                let inlet = result.ca / l.ell;
                v[1] -= (inlet - v[0]) * (x[1] - x[0]) / (x[2] - x[0]);
                v[0] = inlet;
            }
        }
        result
    };
    let mut lanes: Vec<Lane> = classes
        .iter()
        .map(|&(j, depth)| Lane {
            ell: REACTION[j],
            depth,
            h: vec![0.5 * WIDTH; n + 1],
        })
        .collect();
    let (mut t, mut b, mut feed) = (0., 0., 0.);
    let dt = 12. / steps as f64;
    assert!(dt / REACTION[0] < 0.54 * x[1]);
    let mut tip = f64::INFINITY;
    let time_left = |lanes: &[Lane], r: &Rates| {
        lanes
            .iter()
            .zip(&r.speed)
            .flat_map(|(lane, v)| lane.h.iter().zip(v))
            .map(|(&h, &v)| {
                assert!(h > 0. && v > 0.);
                h / v
            })
            .fold(f64::INFINITY, f64::min)
    };
    for _ in 0..steps * 6 {
        let first = eval(&lanes);
        let mut trial = lanes.clone();
        let step = dt.min(time_left(&lanes, &first));
        advance(&mut trial, step * 0.5, &first);
        let mid = eval(&trial);
        let remaining = time_left(&lanes, &mid);
        let stop = remaining <= dt;
        // Dense output of the final linear segment. The midpoint of the
        // trial stays in the open domain. Clip exactly at the first root.
        let h = remaining.min(dt);
        for (lane, speed) in lanes.iter_mut().zip(&mid.speed) {
            for (y, &v) in lane.h.iter_mut().zip(speed) {
                *y = if *y / v == h { 0. } else { *y - h * v };
                assert!(*y >= 0.);
            }
        }
        t += h;
        b += h * mid.b;
        feed += h * mid.feed;
        if stop {
            let mut bypass = f64::INFINITY;
            for lane in &lanes {
                let w = 2. * lane.h.iter().copied().fold(f64::INFINITY, f64::min);
                if lane.ell == REACTION[0] {
                    assert!(w < 1e-9 && lane.h[0] < 1e-9);
                } else {
                    bypass = bypass.min(w);
                }
            }
            assert!(bypass > 0. && bypass.is_finite());
            let wall = lanes
                .iter()
                .map(|l| l.depth * (WIDTH * LENGTH - area(&x, &l.h)))
                .sum();
            return Contact {
                t,
                b,
                feed,
                wall,
                bypass,
                tip,
                dt: h,
                profiles: lanes.into_iter().map(|l| l.h).collect(),
            };
        }
        for l in &lanes {
            tip = tip.min(2. * l.h[0]);
        }
    }
    panic!("no first contact")
}
fn run(mesh: Mesh, seed: u64, full: bool) -> Contact {
    let Mesh {
        n,
        steps,
        grade,
        pinned,
    } = mesh;
    assert!(n >= 16 && n.is_multiple_of(4) && (0.0..1.0).contains(&grade));
    let k = bridge::birth(seed, 0, LANES);
    assert!(k > 0 && k < LANES, "this control requires both kinetics");
    let j = bridge::prefix(seed, 0, LANES, k, LANES / 2);
    let share = (k + 2 * j) as f64 / (2 * LANES) as f64;
    let c = until_contact(mesh, &[(0, share), (1, 1. - share)]);
    let defect = (c.feed - c.wall - c.b).abs() / c.feed;
    println!(
        "{seed}\t{n}\t{steps}\t{grade}\t{pinned}\t{share}\t{:.9}\t{:.9}\t{:.9}\t{:.9}\t{:.9}\t{:.6e}\t{:.6e}\t{:.6e}",
        c.t, c.b, c.feed, c.wall, c.bypass, defect, c.tip, c.dt
    );
    if pinned {
        // Integrating ca from the supplied volume gives the common drive
        // at the first closure. This check is independent of the root finder.
        let limit = 0.5 * WIDTH * REACTION[0];
        assert!((c.t - c.feed / SUPPLY - limit).abs() < 1e-9);
        assert!((c.bypass - (WIDTH - 2. * limit / REACTION[1])).abs() < 1e-9);
    }
    if full {
        let classes: Vec<_> = bridge::reveal(seed, 0, LANES, k)
            .into_iter()
            .enumerate()
            .map(|(lane, f)| (usize::from(!f), if lane < 4 { 3. / 16. } else { 1. / 16. }))
            .collect();
        let direct = until_contact(mesh, &classes);
        let mut max = 0_f64;
        for l in (0..LANES).rev() {
            let kind = usize::from(!bridge::fast(seed, 0, LANES, k, l));
            for (&x, &y) in c.profiles[kind].iter().zip(&direct.profiles[l]) {
                max = max.max((x - y).abs() * 2.);
            }
        }
        eprintln!(
            "seed={seed} n={n} paired contact differences time={:.3e} B={:.3e} width={max:.3e}",
            (c.t - direct.t).abs(),
            (c.b - direct.b).abs()
        );
        assert!(max < 1e-8 && (c.t - direct.t).abs() < 1e-8 && (c.b - direct.b).abs() < 1e-8);
    }
    c
}
pub(super) fn main(mut args: impl Iterator<Item = String>) {
    println!("seed\tn\tsteps_per_12\tgrade\ttrace\tshare\tfirst_contact\tB\tfeed\twall\tbypass_um\trelative_mass_defect\tlast_positive_um\tlast_dt");
    if let Some(size) = args.next() {
        let n = size.parse().unwrap();
        let steps = args.next().map_or(n, |s| s.parse().unwrap());
        let seed = args.next().map_or(0, |s| s.parse().unwrap());
        let grade = args.next().map_or(0.75, |v| v.parse().unwrap());
        let pinned = match args.next().as_deref() {
            None | Some("trace") => true,
            Some("average") => false,
            _ => panic!("expected trace or average"),
        };
        run(
            Mesh {
                n,
                steps,
                grade,
                pinned,
            },
            seed,
            false,
        );
        return;
    }
    for seed in [0, 5] {
        let mesh = |n, steps, grade| Mesh {
            n,
            steps,
            grade,
            pinned: true,
        };
        let a = run(mesh(64, 64, 0.75), seed, true);
        let b = run(mesh(128, 128, 0.75), seed, false);
        let c = run(mesh(128, 256, 0.75), seed, false);
        let d = run(mesh(128, 512, 0.9375), seed, false);
        let diagnostic = |name: &str, x: &Contact, y: &Contact| {
            eprintln!(
                "seed={seed} {name}: time {:.3e}, B {:.3e}",
                (x.t / y.t - 1.).abs(),
                (x.b / y.b - 1.).abs()
            );
            assert!((x.t / y.t - 1.).abs() < 0.003 && (x.b / y.b - 1.).abs() < 0.003);
        };
        diagnostic("boundary", &a, &b);
        diagnostic("step", &b, &c);
        diagnostic("grading", &c, &d);
        assert!((d.feed - d.wall - d.b).abs() / d.feed < 1e-4);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn first_closure_keeps_a_bypass() {
        let c = run(
            Mesh {
                n: 32,
                steps: 48,
                grade: 0.75,
                pinned: true,
            },
            0,
            true,
        );
        assert!(c.t > 30. && c.t < 34. && c.b > 0.6 && c.b < 0.7);
        assert!(c.bypass > 13.);
    }
}
