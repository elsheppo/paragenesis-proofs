//! Local Robin growth in a mirror-symmetric reactive slit. See NONPLANAR.md.
use causal_matter::{bridge, reference, transport::slit};
use std::f64::consts::TAU;

const LENGTH: f64 = 30.;
const WIDTH: f64 = 15.;

#[derive(Clone, Copy)]
struct Panel {
    x: f64,
    y: f64,
    nx: f64,
    ny: f64,
    ds: f64,
}
impl Panel {
    fn reflect(self) -> Self {
        Self {
            y: -self.y,
            ny: -self.ny,
            ..self
        }
    }

    // Integrals of G = log(4L/r)/(2pi) and its outward source derivative.
    // Integrate in tangential coordinates [a,b], signed normal offset v.
    fn kernels(self, target: Self, same: bool) -> (f64, f64) {
        let scale = 4. * LENGTH;
        if same {
            return (self.ds * (1. + (2. * scale / self.ds).ln()) / TAU, 0.);
        }
        let (x, y) = (self.x - target.x, self.y - target.y);
        let (u, v) = (x * self.ny - y * self.nx, x * self.nx + y * self.ny);
        let (a, b) = (u - 0.5 * self.ds, u + 0.5 * self.ds);
        let angle = (v * self.ds).atan2(a * b + v * v);
        let primitive = |s: f64| s * (1. + 0.5 * (scale * scale / (s * s + v * v)).ln());
        (
            (primitive(b) - primitive(a) - v * angle) / TAU,
            -angle / TAU,
        )
    }
}

// Dense partial-pivot elimination on an augmented collocation matrix.
fn solve(mut rows: Vec<Vec<f64>>) -> [Vec<f64>; 2] {
    let n = rows.len();
    for i in 0..n {
        let pivot = (i..n)
            .max_by(|&j, &k| rows[j][i].abs().total_cmp(&rows[k][i].abs()))
            .unwrap();
        rows.swap(i, pivot);
        let (lead, rest) = rows.split_at_mut(i + 1);
        let row = &lead[i];
        assert!(row[i].abs() > 1e-14);
        for other in rest {
            let factor = other[i] / row[i];
            for (entry, &x) in other[i + 1..].iter_mut().zip(&row[i + 1..]) {
                *entry -= factor * x;
            }
        }
    }
    std::array::from_fn(|port| {
        let mut x = vec![0.; n];
        for (i, row) in rows.iter().enumerate().rev() {
            let known: f64 = row[i + 1..n]
                .iter()
                .zip(&x[i + 1..])
                .map(|(a, b)| a * b)
                .sum();
            x[i] = (row[n + port] - known) / row[i];
        }
        x
    })
}

struct Field {
    inlet: f64,
    out: f64,
    wall: f64,
    c: Vec<f64>,
    speed: Vec<f64>,
}
impl Field {
    fn balance(&self) -> f64 {
        ((self.out + self.wall) / self.inlet - 1.).abs()
    }
}

// h is the half-aperture at the wall vertices.
fn traces(x: &[f64], h: &[f64], ell: f64, ports: usize) -> (Vec<Panel>, [Vec<f64>; 2]) {
    let n = h.len() - 1;

    let mut panels = Vec::new();
    for (i, edge) in h.windows(2).enumerate() {
        let dx = x[i + 1] - x[i];
        let dy = edge[1] - edge[0];
        let ds = dx.hypot(dy);
        panels.push(Panel {
            x: x[i] + 0.5 * dx,
            y: 0.5 * (edge[0] + edge[1]),
            nx: -dy / ds,
            ny: dx / ds,
            ds,
        });
    }
    // Concentrate port panels at the mixed corners to resolve the singular derivative.
    for (x, height, nx) in [(0., h[0], -1.), (LENGTH, h[n], 1.)] {
        let y = |j: usize| height * (1. - (1. - j as f64 / ports as f64).powi(2));
        for j in 0..ports {
            panels.push(Panel {
                x,
                y: 0.5 * (y(j) + y(j + 1)),
                nx,
                ny: 0.,
                ds: y(j + 1) - y(j),
            });
        }
    }
    let m = panels.len();
    let mut rows = vec![vec![0.; m + 2]; m];
    for (i, (&target, row)) in panels.iter().zip(&mut rows).enumerate() {
        for (j, &source) in panels.iter().enumerate() {
            let (s, d) = source.kernels(target, i == j);
            let (ms, md) = source.reflect().kernels(target, false);
            let single = s + ms;
            let double = d + md + if i == j { 0.5 } else { 0. };
            // (I/2 + D)c = S q, q = outward derivative.
            if j < n {
                row[j] = double + single / ell;
            } else {
                row[j] = -single;
                row[m + usize::from(j >= n + ports)] -= double;
            }
        }
    }
    (panels, solve(rows))
}

fn fields(x: &[f64], h: &[f64], ell: f64, ports: usize, upwind: bool) -> [Field; 2] {
    let n = h.len() - 1;
    let (panels, solutions) = traces(x, h, ell, ports);
    let m = panels.len();
    std::array::from_fn(|side| {
        let u = &solutions[side];
        let integrated = |start: usize, end: usize| -> f64 {
            (start..end).map(|j| 2. * panels[j].ds * u[j]).sum()
        };
        // Each panel loses twice ds*c per unit normalized time on the mirror pair.
        // Split the projected length equally, assigning any excess arc length to
        // the downstream node of the graph equation (or split it for a control).
        let mut speed = vec![0.; n + 1];
        for i in 0..n {
            let ds = panels[i].ds;
            let excess = if upwind {
                (ds - (x[i + 1] - x[i])) * (h[i + 1] - h[i]).signum()
            } else {
                0.
            };
            speed[i] += (ds - excess) * u[i];
            speed[i + 1] += (ds + excess) * u[i];
        }
        for (i, v) in speed.iter_mut().enumerate() {
            *v /= x[(i + 1).min(n)] - x[i.saturating_sub(1)];
        }
        Field {
            inlet: if side == 0 {
                integrated(n, n + ports)
            } else {
                integrated(n + ports, m)
            },
            out: if side == 0 {
                -integrated(n + ports, m)
            } else {
                -integrated(n, n + ports)
            },
            wall: integrated(0, n) / ell,
            c: u[..n].to_vec(),
            speed,
        }
    })
}

fn field(x: &[f64], h: &[f64], ell: f64, ports: usize, upwind: bool) -> Field {
    let [left, _] = fields(x, h, ell, ports, upwind);
    left
}

fn area(x: &[f64], h: &[f64]) -> f64 {
    h.windows(2)
        .zip(x.windows(2))
        .map(|(s, edge)| (s[0] + s[1]) * (edge[1] - edge[0]))
        .sum()
}

fn nodes(n: usize, grade: f64) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            let u = i as f64 / n as f64;
            LENGTH * (u - grade * (TAU * u).sin() / TAU)
        })
        .collect()
}

struct Check {
    out: f64,
    delivered: f64,
    reverse_error: f64,
    inlet_width: f64,
}

fn run(ell: f64, n: usize, steps: usize, upwind: bool) -> Check {
    let x = nodes(n, 0.75);
    let mut h = vec![WIDTH / 2.; n + 1];
    let mut uniform = WIDTH;
    let ds = 3.75 / steps as f64;
    let dt = ell * ds;
    assert!(ds <= 0.501 * x[1] && steps.is_multiple_of(4));
    let mut balance = 0.0_f64;
    let mut volume_error = 0.0_f64;
    let (mut delivered, mut spent, mut planar) = (0., 0., 0.);
    let mut init_err = 0.;
    let r = reference::refined(LENGTH, WIDTH, ell, 512);
    let flat = slit(LENGTH, WIDTH, ell, 128);
    assert!((flat.g - r.g).abs() < 1e-9 && (flat.a - r.wall).abs() < 1e-7);
    for i in 0..=steps {
        let f = field(&x, &h, ell, n / 4, upwind);
        balance = balance.max(f.balance());
        if i == 0 {
            init_err = (f.out / r.g - 1.).abs().max((f.wall / r.wall - 1.).abs());
        } else if i == steps || (n == 256 && i % (steps / 4) == 0) {
            // Symmetry requires reciprocal throughput even after the shape changes.
            let reversed: Vec<_> = h.iter().copied().rev().collect();
            let rev = field(&x, &reversed, ell, n / 4, upwind);
            let reverse_error = (rev.out / f.out - 1.).abs();
            let p = slit(LENGTH, uniform, ell, 128);
            let mean = area(&x, &h) / LENGTH;
            let matched = slit(LENGTH, mean, ell, 128);
            let j = x.partition_point(|&z| z < LENGTH / 4.);
            let h25 = h[j - 1] + (h[j] - h[j - 1]) * (LENGTH / 4. - x[j - 1]) / (x[j] - x[j - 1]);
            let method = if upwind { "upwind" } else { "centered" };
            let distance = ds * i as f64;
            println!("{ell}\t{method}\t{n}\t{steps}\t{distance}\t{init_err:.4e}\t{balance:.4e}\t{volume_error:.2e}\t{:.6}\t{:.6}\t{:.6}\t{mean:.6}\t{uniform:.6}\t{:.8}\t{:.8}\t{:.8}\t{delivered:.8}\t{planar:.8}\t{:.6}\t{:.6}\t{:.6}\t{reverse_error:.3e}",
              2.*h[0],2.*h25,2.*h[n/2],f.out,p.g,matched.g,planar/delivered-1., f.wall,rev.wall);
            if i == steps {
                assert!(volume_error < 1e-12 && balance < 2e-3 && init_err < 0.005);
                assert!(delivered < planar && f.out < p.g && f.out < matched.g);
                assert!(h.windows(2).all(|v| v[0] > 0. && v[0] <= v[1]));
                return Check {
                    out: f.out,
                    delivered,
                    reverse_error,
                    inlet_width: 2. * h[0],
                };
            }
        }
        let mid: Vec<_> = h
            .iter()
            .zip(&f.speed)
            .map(|(x, v)| x - 0.5 * ds * v)
            .collect();
        let m = field(&x, &mid, ell, n / 4, upwind);
        for (x, v) in h.iter_mut().zip(&m.speed) {
            *x -= ds * v;
        }
        for state in [&f, &m] {
            assert!(state.out > 0. && state.c.iter().all(|c| (0.0..=1.).contains(c)));
            balance = balance.max(state.balance());
        }
        delivered += dt * m.out;
        spent += dt * m.wall;
        volume_error = volume_error.max(((area(&x, &h) + spent) / (WIDTH * LENGTH) - 1.).abs());
        let half = uniform - 0.5 * dt * slit(LENGTH, uniform, ell, 128).a / LENGTH;
        let p = slit(LENGTH, half, ell, 128);
        uniform -= dt * p.a / LENGTH;
        planar += dt * p.g;
    }
    unreachable!()
}

#[path = "nonplanar/corner.rs"]
mod corner;
#[path = "nonplanar/pinch.rs"]
mod pinch;

fn main() {
    let mut args = std::env::args().skip(1);
    match args.next().as_deref() {
        Some("--live") => return live(),
        Some("--pinch") => return pinch::main(args),
        Some("--corner") => return corner::main(),
        Some("--profile") => {
            return profile(
                args.next()
                    .map_or(256, |s| s.parse().expect("expected panel count")),
            )
        }
        None => (),
        _ => panic!("expected --live, --pinch, --corner or --profile [128|256]"),
    }
    println!("ell\tmethod\tn\tsteps\tdistance\tflat_error\tbalance\tvolume_error\tw0\tw25\tw50\tw_mean\tw_uniform\tg\tg_uniform\tg_matched\tdelivered\tplanar\tplanar_error\ta\tb\treciprocity");
    for ell in [3., 35.] {
        let medium = run(ell, 128, 128, true);
        let temporal = run(ell, 128, 256, true);
        let centered = run(ell, 128, 128, false);
        let fine = run(ell, 256, 256, true);
        let compare = |a: &Check, b: &Check| {
            [
                (a.delivered / b.delivered - 1.).abs(),
                (a.out / b.out - 1.).abs(),
                (a.inlet_width - b.inlet_width).abs(),
            ]
        };
        let time = compare(&medium, &temporal);
        let boundary = compare(&temporal, &fine);
        let front = compare(&medium, &centered);
        eprintln!("ell={ell} [relative dose, relative g, absolute inlet width] time={time:.9?} boundary={boundary:.9?} front={front:.9?}");
        assert!(time[0] < 1e-4 && boundary[0] < 0.005 && front[0] < 0.005);
        assert!(fine.reverse_error < 0.005);
    }
}

// Eight hydraulically independent lanes of total unit depth share both reservoirs.
const LANES: usize = 8;
const SUPPLY: f64 = 4.;
const SINK: f64 = 2.;
const REACTION: [f64; 2] = [3., 35.];

#[derive(Clone)]
struct Lane {
    ell: f64,
    depth: f64,
    h: Vec<f64>,
}

struct Rates {
    feed: f64,
    b: f64,
    ca: f64,
    cb: f64,
    speed: Vec<Vec<f64>>,
}

fn rates(x: &[f64], lanes: &[Lane]) -> Rates {
    let pairs: Vec<_> = lanes
        .iter()
        .map(|lane| fields(x, &lane.h, lane.ell, (x.len() - 1) / 4, true))
        .collect();
    // Use the two measured currents, leaving collocation imbalance visible.
    let (mut ia, mut ib, mut ab, mut ba) = (0., 0., 0., 0.);
    for (lane, [a, b]) in lanes.iter().zip(&pairs) {
        ia += lane.depth * a.inlet;
        ib += lane.depth * b.inlet;
        ab += lane.depth * a.out;
        ba += lane.depth * b.out;
    }
    let cb_per_ca = ab / (SINK + ib);
    let ca = SUPPLY / (SUPPLY + ia - ba * cb_per_ca);
    let cb = ca * cb_per_ca;
    assert!(0. < cb && cb < ca && ca < 1.);
    let speed = lanes
        .iter()
        .zip(pairs)
        .map(|(lane, [a, b])| {
            a.speed
                .iter()
                .zip(b.speed)
                .map(|(va, vb)| (ca * va + cb * vb) / lane.ell)
                .collect()
        })
        .collect();
    Rates {
        feed: SUPPLY * (1. - ca),
        b: SINK * cb,
        ca,
        cb,
        speed,
    }
}

fn advance(lanes: &mut [Lane], dt: f64, r: &Rates) {
    for (lane, speed) in lanes.iter_mut().zip(&r.speed) {
        for (h, &v) in lane.h.iter_mut().zip(speed) {
            assert!(v >= 0.);
            *h -= dt * v;
            assert!(*h > 0.);
        }
    }
}

struct Snapshot {
    feed: f64,
    b: f64,
    wall: f64,
    ca: f64,
    cb: f64,
    profiles: Vec<Vec<f64>>,
}

fn grow(n: usize, steps: usize, classes: &[(usize, f64)]) -> Vec<Snapshot> {
    assert!(steps.is_multiple_of(4));
    let x = nodes(n, 0.75);
    let mut lanes: Vec<_> = classes
        .iter()
        .map(|&(kind, depth)| Lane {
            ell: REACTION[kind],
            depth,
            h: vec![WIDTH / 2.; n + 1],
        })
        .collect();
    let dt = 12. / steps as f64;
    assert!(dt / REACTION[0] < 0.54 * x[1]);
    let (mut feed, mut b) = (0., 0.);
    let mut samples = Vec::new();
    for step in 0..=steps {
        let f = rates(&x, &lanes);
        if step % (steps / 4) == 0 {
            let wall = lanes
                .iter()
                .map(|l| l.depth * (WIDTH * LENGTH - area(&x, &l.h)))
                .sum();
            samples.push(Snapshot {
                feed,
                b,
                wall,
                ca: f.ca,
                cb: f.cb,
                profiles: lanes.iter().map(|lane| lane.h.clone()).collect(),
            });
        }
        if step == steps {
            break;
        }
        let mut trial = lanes.clone();
        advance(&mut trial, dt / 2., &f);
        let mid = rates(&x, &trial);
        advance(&mut lanes, dt, &mid);
        feed += dt * mid.feed;
        b += dt * mid.b;
    }
    samples
}

fn paired(seed: u64, n: usize, steps: usize, explicit: bool, unequal: bool) -> Vec<Snapshot> {
    let k = bridge::birth(seed, 0, LANES);
    assert!(k > 0 && k < LANES);
    let start = std::time::Instant::now();
    // Equal depths require K alone. Unequal depths require the root split.
    let share = if unequal {
        let left = bridge::prefix(seed, 0, LANES, k, LANES / 2);
        (k + 2 * left) as f64 / (2 * LANES) as f64
    } else {
        k as f64 / LANES as f64
    };
    let reduced = grow(n, steps, &[(0, share), (1, 1. - share)]);
    let elapsed = start.elapsed().as_secs_f64();
    let factorizations = 2 * (2 * steps + 1);
    for (i, v) in reduced.iter().enumerate() {
        println!("{seed}\t{k}\t{unequal}\t{share}\t{n}\t{steps}\t{}\t{:.8}\t{:.8}\t{:.8}\t{:.8}\t{:.8}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.4e}",3*i,v.ca,v.cb,v.b,v.feed,v.wall,
        2.*v.profiles[0][0],2.*v.profiles[0][n/2],2.*v.profiles[0][n],
        2.*v.profiles[1][0],2.*v.profiles[1][n/2],2.*v.profiles[1][n],
        (v.feed-v.b-v.wall).abs());
        assert!((v.feed - v.b - v.wall).abs() < 0.02);
    }
    if explicit {
        // Only now materialize lane identities. No location was required by grow.
        let kind = |lane| usize::from(!bridge::fast(seed, 0, LANES, k, lane));
        let all: Vec<_> = bridge::reveal(seed, 0, LANES, k)
            .into_iter()
            .enumerate()
            .map(|(j, fast)| {
                let weight = if !unequal {
                    1.
                } else if j < LANES / 2 {
                    1.5
                } else {
                    0.5
                };
                (usize::from(!fast), weight / LANES as f64)
            })
            .collect();
        assert_eq!(all.iter().filter(|x| x.0 == 0).count(), k);
        let start = std::time::Instant::now();
        let full = grow(n, steps, &all);
        let full_elapsed = start.elapsed().as_secs_f64();
        let (mut b, mut wall, mut width) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (a, z) in reduced.iter().zip(&full).rev() {
            b = b.max((a.b - z.b).abs());
            wall = wall.max((a.wall - z.wall).abs());
            for j in 0..LANES {
                let lane = (5 * j + 3) % LANES;
                let lazy = &a.profiles[kind(lane)];
                for (h, t) in lazy.iter().zip(&z.profiles[lane]) {
                    width = width.max(2. * (h - t).abs());
                }
            }
        }
        eprintln!("seed={seed} unequal={unequal} n={n} explicit comparison |B|={b:.4e} |volume|={wall:.4e} |width|={width:.4e} factorizations {factorizations} vs {} elapsed {elapsed:.4}s vs {full_elapsed:.4}s",factorizations*LANES/2);
        assert!(b < 1e-10 && wall < 1e-10 && width < 1e-10);
    }
    reduced
}

fn live() {
    println!("seed\tfast\tunequal\tfast_depth\tn\tsteps\tt\tca\tcb\tB\tfeed\twall\tfast_in\tfast_mid\tfast_out\tslow_in\tslow_mid\tslow_out\tmass_defect");
    let a = paired(0, 64, 64, true, false);
    let b = paired(0, 128, 128, true, false);
    let c = paired(0, 128, 256, false, false);
    let d = paired(0, 256, 256, false, false);
    let weighted = paired(0, 64, 64, true, true);
    let permuted = paired(5, 64, 64, true, true);
    let bias = permuted[4].b / weighted[4].b - 1.;
    eprintln!("equal K, unequal lane depths: count-only B error={bias:.6}");
    assert!(bias.abs() > 0.05 && (permuted[4].b - a[4].b).abs() < 1e-12);
    for (name, p, q) in [("coarse", &a, &b), ("time", &b, &c), ("space", &c, &d)] {
        let (mut dose, mut wall, mut width) = (0.0_f64, 0.0_f64, 0.0_f64);
        for (v, w) in p.iter().zip(q) {
            dose = dose.max((v.b - w.b).abs());
            wall = wall.max((v.wall - w.wall).abs());
            for (l, r) in v.profiles.iter().zip(&w.profiles) {
                for (i, h) in l.iter().enumerate() {
                    width = width.max(2. * (h - r[i * (r.len() - 1) / (l.len() - 1)]).abs());
                }
            }
        }
        assert!(dose < 1e-4 && wall < 0.02 && width < 0.2);
        eprintln!("{name} |B|={dose:.6e} |wall|={wall:.6e} |width|={width:.6e}");
    }
}

const PROBES: [(f64, f64); 5] = [(2., 0.), (7.5, 3.), (15., 0.), (22.5, -3.), (28., 0.)];

// Evaluate the Green representation S q - D c strictly inside the fluid.
// u stores the wall trace followed by the two port normal derivatives.
fn concentration(
    panels: &[Panel],
    u: &[f64],
    ell: f64,
    n: usize,
    ports: [f64; 2],
    point: (f64, f64),
) -> f64 {
    let target = Panel {
        x: point.0,
        y: point.1,
        ..panels[0]
    };
    let split = n + (panels.len() - n) / 2;
    panels
        .iter()
        .enumerate()
        .map(|(i, &p)| {
            let (c, q) = if i < n {
                (u[i], -u[i] / ell)
            } else {
                (ports[usize::from(i >= split)], u[i])
            };
            let (s, d) = p.kernels(target, false);
            let (ms, md) = p.reflect().kernels(target, false);
            (s + ms) * q - (d + md) * c
        })
        .sum()
}

fn profile(n: usize) {
    assert!(matches!(n, 128 | 256));
    let share = bridge::birth(0, 0, LANES) as f64 / LANES as f64;
    let v = grow(n, 256, &[(0, share), (1, 1. - share)]).pop().unwrap();
    let (ca, cb) = (v.ca, v.cb);
    let x = nodes(n, 0.75);
    println!("kind\tclass\tn\tindex\tx\ty\tell\tca\tcb\tc");
    for (j, class) in ["fast", "slow"].into_iter().enumerate() {
        let ell = REACTION[j];
        let h = &v.profiles[j];
        let (panels, [a, b]) = traces(&x, h, ell, n / 4);
        let mixed: Vec<_> = a.iter().zip(b).map(|(a, b)| ca * a + cb * b).collect();
        let row = |kind: &str, i: usize, x: f64, y: f64, c: f64| {
            println!("{kind}\t{class}\t{n}\t{i}\t{x}\t{y}\t{ell}\t{ca}\t{cb}\t{c}");
        };
        for i in 0..=n {
            row("vertex", i, x[i], h[i], f64::NAN);
        }
        for (i, p) in panels[..n].iter().enumerate() {
            row("wall", i, p.x, p.y, mixed[i]);
        }
        for (i, point) in PROBES.into_iter().enumerate() {
            assert!(h.iter().all(|&height| height > point.1.abs()));
            let c = concentration(&panels, &mixed, ell, n, [ca, cb], point);
            assert!((0.0..=ca).contains(&c));
            row("probe", i, point.0, point.1, c);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unequal_depths_need_the_prefix_even_for_equal_counts() {
        let a = paired(0, 32, 32, true, true);
        let b = paired(5, 32, 32, true, true);
        assert!(a[4].b < b[4].b * 0.90);
        assert!(a[4].profiles[0][32] < WIDTH / 2.);
    }

    #[test]
    fn layer_potential_matches_flat_reference_and_mirror() {
        for ell in [3., 35., f64::INFINITY] {
            let n = 128;
            let x = nodes(n, 0.75);
            let (panels, [a, b]) = traces(&x, &vec![WIDTH / 2.; n + 1], ell, n / 4);
            let expected = reference::refined(LENGTH, WIDTH, ell, 512).center;
            let center = concentration(&panels, &a, ell, n, [1., 0.], (15., 0.));
            eprintln!(
                "ell={ell} layer center={center} absolute error={:.3e}",
                (center - expected).abs()
            );
            assert!((center - expected).abs() < 0.0002);
            for (px, py) in PROBES {
                let f = concentration(&panels, &a, ell, n, [1., 0.], (px, py));
                let r = concentration(&panels, &b, ell, n, [0., 1.], (LENGTH - px, -py));
                assert!((f - r).abs() < 1e-10);
                if ell.is_infinite() {
                    assert!((f + px / LENGTH - 1.).abs() < 1e-4);
                }
            }
        }
    }

    #[test]
    fn reflecting_slit_is_linear() {
        let x = nodes(96, 0.75);
        let f = field(&x, &[WIDTH / 2.; 97], f64::INFINITY, 24, true);
        let worst =
            f.c.iter()
                .zip(x.windows(2))
                .map(|(c, t)| (c - 1. + 0.5 * (t[0] + t[1]) / LENGTH).abs())
                .fold(0., f64::max);
        eprintln!("reflecting wall max error={worst:.4e} outlet={:.8}", f.out);
        assert!(worst < 1e-3 && (f.out - WIDTH / LENGTH).abs() < 1e-3 && f.wall == 0.);
    }

    // Independent separated solution for the flat wall trace at x.
    fn exact_wall(x: f64, ell: f64) -> f64 {
        let h = 0.5 * WIDTH;
        let mut c = 0.;
        for j in 0..2048 {
            let base = 0.5 * TAU * j as f64;
            let (mut low, mut high) = (0., TAU / 4.);
            for _ in 0..54 {
                let mid = (low + high) / 2.;
                if (base + mid) * mid.tan() < h / ell {
                    low = mid;
                } else {
                    high = mid;
                }
            }
            let s = base + low;
            let p = low.sin() * low.cos();
            let lambda = s / h;
            c += 2. * p / (s + p) * (-lambda * x).exp() * (-2. * lambda * (LENGTH - x)).exp_m1()
                / (-2. * lambda * LENGTH).exp_m1();
            if lambda * x > 40. {
                break;
            }
        }
        c
    }

    #[test]
    fn local_wall_trace_at_corners_and_interior() {
        for ell in [3., 35.] {
            let mut previous = (0.006, 0.0003);
            for n in [64, 128, 256] {
                let x = nodes(n, 0.75);
                let f = field(&x, &vec![WIDTH / 2.; n + 1], ell, n / 4, true);
                let err = |j: usize| (f.c[j] - exact_wall(0.5 * (x[j] + x[j + 1]), ell)).abs();
                let interior = [n / 4, n / 2, 3 * n / 4]
                    .map(err)
                    .into_iter()
                    .fold(0., f64::max);
                let corner = err(0).max(err(n - 1));
                eprintln!("ell={ell} n={n} corner={corner:.4e} interior={interior:.4e}");
                assert!(corner < previous.0 && interior < previous.1);
                previous = (corner, interior);
            }
        }
    }

    #[test]
    fn conservative_motion_and_reciprocity() {
        let check = run(3., 64, 64, true);
        assert!(check.reverse_error < 0.001);
        assert!(check.inlet_width < 8.5 && check.delivered < 0.44);
    }
}
