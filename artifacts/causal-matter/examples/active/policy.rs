//! A protected suffix and a separate unverified physical control.
use super::{stage::*, tube::*};
use causal_matter::mineral::{Cell, Model, Pulse};
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Mode {
    Protected,
    Probe,
    Reject,
}
#[derive(Default)]
pub struct Stats {
    pub rows: Vec<Row>,
    pub full: usize,
    pub exact: usize,
    pub attempted: usize,
    pub skipped: usize,
    pub stages: usize,
    pub blocks: usize,
    pub monitors: usize,
    pub checks: usize,
    pub bound: f64,
    pub failed: bool,
    pub growth: f64,
    pub uneven: f64,
    pub change: f64,
}
impl Stats {
    pub fn charge(&self, n: usize) -> usize {
        let l = n * n * n;
        // Extra vector pass per stage, endpoint projection, one monitor endpoint
        // stencil, and four further scans per proof, two if a directed implementation
        // recomputes a shared edge. Include the 24 bath vertices in vector charges.
        self.exact * l
            + (l + 24) * (2 * self.stages + 2 * self.blocks + 6 * self.monitors + self.checks)
            + 256 * (self.stages + self.monitors + self.rows.len())
    }
}
pub fn cutoff(n: usize, p: &Pulse) -> usize {
    let k = steps(n, p);
    if n < 32 || p.duration < 0.046 {
        return k;
    }
    let span = (0.455 * p.duration - 0.004).min(0.088);
    k - ((span * k as f64 / p.duration).floor() as usize)
}
pub fn packet(n: usize, seed: u64, ps: &[Pulse], activity: bool) {
    println!("{n} {seed} {}", ps.len());
    for (j, p) in ps.iter().enumerate() {
        let start = if j + 1 == ps.len() {
            cutoff(n, p)
        } else {
            steps(n, p)
        };
        print!("{:.17e}", p.duration);
        if activity {
            print!(" {start}")
        }
        for q in &p.baths {
            if let Some(w) = q {
                print!(" {:.17e} {:.17e} {:.17e}", w.a, w.b, w.t)
            } else {
                print!(" -1 -1 -1")
            }
        }
        println!()
    }
}
fn valid(x: &[V]) -> bool {
    x.iter().all(|y| {
        y[..3].iter().all(|v| (-1e-12..=1.023).contains(v)) && (0.0..=0.25).contains(&y[3])
    })
}
fn part(model: &Model, x: &mut [Cell], p: &mut Pulse, k: usize, dt: f64, n: usize) {
    p.duration = k as f64 * dt;
    for _ in 0..8 {
        let est = steps(n, p);
        if est == k {
            break;
        }
        p.duration = if est > k {
            p.duration.next_down()
        } else {
            p.duration.next_up()
        };
    }
    assert_eq!(steps(n, p), k);
    let r = model.advance(x, p);
    p.baths = r.spent;
}
fn row(x: Cell, q: &Pulse, p: &Pulse) -> Row {
    let mut y = [0.; 76];
    for (i, (a, b)) in q.baths.iter().zip(&p.baths).enumerate() {
        if let (Some(a), Some(b)) = (a, b) {
            y[3 * i..3 * i + 3].copy_from_slice(&[b.a - a.a, b.b - a.b, b.t - a.t]);
        }
    }
    y[72..].copy_from_slice(&[x.a, x.b, x.t, x.m * 4.]);
    y
}
pub fn run(n: usize, seed: u64, ps: &[Pulse], mode: Mode) -> Stats {
    assert!((4..=256).contains(&n) && n.is_multiple_of(2) && !ps.is_empty() && ps.len() <= 1024);
    for p in ps {
        assert!(
            p.duration > 0.
                && p.duration <= 1.
                && p.baths
                    .iter()
                    .flatten()
                    .all(|w| [w.a, w.b, w.t].iter().all(|v| (0.0..=1.).contains(v)))
        )
    }
    let mut out = Stats {
        full: ps.iter().map(|p| steps(n, p)).sum(),
        checks: 3,
        ..Stats::default()
    };
    let model = Model::new(n, seed);
    let mut cells = model.initial();
    let mut engine = None;
    for (idx, p) in ps.iter().enumerate() {
        let k = steps(n, p);
        let dt = p.duration / k as f64;
        let start = if mode == Mode::Probe {
            0
        } else if idx + 1 == ps.len() {
            cutoff(n, p)
        } else {
            k
        };
        let mut q = *p;
        if start == k {
            let r = model.advance(&mut cells, p);
            q.baths = r.spent;
            out.rows.push(row(r.inventory, &q, p));
            out.exact += k;
            out.checks += 4;
            continue;
        }
        // Charged within the five setup scans. A spent bath can be
        // supersaturated relative to the fresh-feed validation range.
        let entry = (mode != Mode::Probe).then(|| cells.clone());
        if start > 0 {
            part(&model, &mut cells, &mut q, start, dt, n);
            out.exact += start;
            out.checks += 4;
        }
        let (grid, w, work) = engine.get_or_insert_with(|| {
            out.checks += 16;
            (Domain::new(n, seed), Scratch::new(n), TubeWork::new(n))
        });
        work.reset();
        out.checks += 5;
        let mut x = filled(n);
        for (a, c) in x.iter_mut().zip(cells.iter()) {
            *a = [c.a, c.b, c.t, c.m];
        }
        install(&mut x, &q);
        let mut t = start;
        let mut acc = Tube::default();
        while t < k {
            let left = (k - t) as f64 / (k - start) as f64;
            let h = if n >= 64 {
                0.0009 + 0.00165 * (1. - left).powi(2)
            } else {
                0.0025 + 0.002 * (1. - left).powi(2)
            };
            let span = if mode == Mode::Probe {
                if t < 10 {
                    1
                } else {
                    (t / 2 + 1).min((0.003 / dt).ceil() as usize)
                }
            } else {
                (h / dt).ceil() as usize
            }
            .min(k - t);
            let mix = recurrence(span);
            w.advance(grid, p, dt, &x, &mix);
            for c in &mut w.prev {
                let m = c[3].clamp(0., 0.25);
                c[0] += c[3] - m;
                c[1] += c[3] - m;
                c[3] = m;
            }
            out.stages += mix.len() + 1;
            out.blocks += 1;
            out.attempted += span;
            if mode != Mode::Probe {
                if !valid(&w.prev) {
                    break;
                }
                let mut goal = 1.30 * acc.e + 0.000012 * (32. / n as f64);
                let mut candidate = acc;
                for i in 0..4 {
                    candidate = acc;
                    work.measure(
                        grid,
                        p,
                        dt,
                        &x,
                        &w.initial,
                        &w.prev,
                        span,
                        &mut candidate,
                        2.,
                        goal,
                    );
                    out.monitors += 1;
                    if candidate.e <= goal || !(0.0..=0.0022).contains(&candidate.e) || i == 3 {
                        break;
                    }
                    goal = candidate.e * 1.10;
                }
                if !(candidate.e <= goal
                    && candidate.e.max(candidate.t) < 0.0022
                    && candidate.t.is_finite())
                    || mode == Mode::Reject
                {
                    break;
                }
                acc = candidate;
            }
            t += span;
            std::mem::swap(&mut x, &mut w.prev);
        }
        if t < k {
            out.failed = true;
            if q.baths
                .iter()
                .flatten()
                .all(|w| [w.a, w.b, w.t].iter().all(|v| (0.0..=1.0).contains(v)))
            {
                part(&model, &mut cells, &mut q, k - start, dt, n);
                out.exact += k - start;
            } else {
                cells = entry.expect("protected checkpoint");
                q.baths = model.advance(&mut cells, p).spent;
                out.exact += k;
            }
            out.rows.push(row(model.inventory(&cells), &q, p));
            out.checks += 5;
        } else {
            out.skipped += k - start;
            out.rows.push(observe(&x, p));
            out.checks += 1;
            if mode == Mode::Probe {
                for (c, v) in cells.iter_mut().zip(x) {
                    *c = Cell {
                        a: v[0],
                        b: v[1],
                        t: v[2],
                        m: v[3],
                    };
                }
                out.checks += 1;
            } else {
                out.bound = 20f64.sqrt() * acc.e.max(acc.t);
            }
        }
    }
    out
}
pub fn dense(n: usize, seed: u64, ps: &[Pulse], out: &mut Stats) -> Vec<Row> {
    let model = Model::new(n, seed);
    let mut x = model.initial();
    let mut rows = vec![];
    for (idx, p) in ps.iter().enumerate() {
        let k = steps(n, p);
        let mut q = *p;
        let start = if idx + 1 == ps.len() { cutoff(n, p) } else { k };
        let mut witness = x.clone();
        if start > 0 && start < k {
            let mut pp = *p;
            part(
                &model,
                &mut witness,
                &mut pp,
                start,
                p.duration / k as f64,
                n,
            );
        }
        let r = model.advance(&mut x, p);
        q.baths = r.spent;
        rows.push(row(r.inventory, &q, p));
        if start < k && !out.failed {
            let mut m = 0.;
            let mut u = 0.;
            for (a, b) in witness.iter().zip(&x) {
                let z = 4. * (b.m - a.m);
                m += z;
                u += z.abs();
            }
            let v = 1. / x.len() as f64;
            out.change = m * v;
            out.growth = u * v;
            out.uneven = 0.5
                * v
                * witness
                    .iter()
                    .zip(&x)
                    .map(|(a, b)| (4. * (b.m - a.m) - m * v).abs())
                    .sum::<f64>();
        }
    }
    rows
}
pub fn validate(r: &[Row], s: &Stats, mode: Mode) -> (f64, f64) {
    assert_eq!(r.len(), s.rows.len());
    let mut err = 0f64;
    let mut drift = 0f64;
    let mut mass = [0.; 3];
    for (x, y) in r.iter().zip(&s.rows) {
        for j in 0..76 {
            assert!(x[j].is_finite() && y[j].is_finite());
            err = err.max((x[j] - y[j]).abs());
            if j < 72 {
                mass[j % 3] += 0.05 * y[j];
            }
        }
        for j in 0..3 {
            drift = drift.max((mass[j] - y[72 + j] - if j < 2 { 0.25 * y[75] } else { 0. }).abs());
        }
    }
    if mode != Mode::Probe {
        assert!(s.bound <= 0.01 && err <= s.bound + 1e-9 && drift < 1e-9);
    }
    (err, drift)
}
#[cfg(test)]
mod tests {
    use super::*;
    use causal_matter::mineral::Water;
    #[test]
    fn decline_short_pulses() {
        let p = Pulse {
            duration: 0.001,
            baths: [Some(Water {
                a: 1.,
                b: 1.,
                t: 0.8,
            }); 24],
        };
        let mut a = run(32, 1, &[p], Mode::Protected);
        let d = dense(32, 1, &[p], &mut a);
        let (e, _) = validate(&d, &a, Mode::Protected);
        assert!(e < 1e-13 && a.skipped == 0 && !a.failed);
    }
    #[test]
    fn rejected_attempt_retains_baths_and_charges_itself() {
        let p = Pulse {
            duration: 0.065,
            baths: [Some(Water {
                a: 0.65,
                b: 0.55,
                t: 0.2,
            }); 24],
        };
        let mut a = run(32, 11, &[p], Mode::Reject);
        let d = dense(32, 11, &[p], &mut a);
        let (e, _) = validate(&d, &a, Mode::Reject);
        assert!(e < 1e-12 && a.failed && a.attempted > 0 && a.charge(32) > a.full * 32usize.pow(3));
    }
}
