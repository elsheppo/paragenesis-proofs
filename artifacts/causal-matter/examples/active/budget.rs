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
// First accelerated pulse and step. Every later pulse must carry the
// incoming material, weights and error radii. Never reuse a spent bath.
pub fn plan(n: usize, ps: &[Pulse]) -> Vec<usize> {
    let mut cuts: Vec<_> = ps.iter().map(|p| steps(n, p)).collect();
    if n < 32 {
        return cuts;
    }
    let j = ps.len() - 1;
    let p = &ps[j];
    let k = cuts[j];
    if p.duration >= 0.25 {
        // A single outlying port need not dominate all later supply.
        let mut skew = 0.;
        let mut live = 0;
        for b in p.baths.iter().flatten() {
            skew += (b.a - b.b).powi(2);
            live += 1;
        }
        let share = if live >= 14 && skew <= 0.1156 * live as f64 {
            0.485
        } else if live >= 14 && skew <= 0.2809 * live as f64 {
            0.418
        } else if j > 0 {
            0.36
        } else {
            0.37
        };
        cuts[j] = k - (share * k as f64).floor() as usize;
    } else if j > 0
        && ps[j - 1].duration >= 0.105
        && (p.duration <= 1e-5
            || (p.duration <= 0.020 && p.baths.iter().flatten().all(|v| v.a.max(v.b) <= 0.39)))
    {
        cuts[j - 1] -= (0.32 * cuts[j - 1] as f64).floor() as usize;
        cuts[j] = 0;
    } else if p.duration >= 0.06 {
        cuts[j] -= (0.39 * k as f64).floor() as usize;
    }
    cuts
}
fn interval(n: usize, dt: f64, t: usize, k: usize, start: usize, p: &Pulse, acc: Tube) -> usize {
    let z = (t - start) as f64 / (k - start) as f64;
    let size = if p.duration >= 0.25 {
        // Forecast how expensive the observed error will be at the last
        // observation. This changes only the next proposed interval.
        let horizon = (k - start) as f64 * dt;
        let history = acc.gain / (z + 0.04);
        let growth = (0.8 * history + 0.2 * acc.peak * horizon).min(9.);
        let projected = acc.e.max(0.35 * acc.t) * ((1. - z) * growth).exp() / (z + 0.02).sqrt();
        let hazard = acc.peak * horizon;
        // The first few blocks cannot predict a narrow front's amplification.
        // Constrain the extrapolation until those gradients have been measured.
        let base = (0.00152 - 0.000086 * hazard).clamp(0.00089, 0.00136)
            * (1.70 - 0.17 * hazard).clamp(0.54, 1.4);
        let limit = if hazard > 4.8 {
            1.01 + 0.85 * z
        } else {
            1.22 + 0.75 * z
        };
        let rate = (0.000145 / projected.max(1e-15))
            .sqrt()
            .sqrt()
            .clamp(0.81, limit.min(1.68));
        let h = if t == start {
            0.001
        } else {
            base * rate * (1. + 7. * z * z)
        };
        h * if n >= 64 { 1. } else { 1.6 }
    } else if start == 0 {
        (if n >= 64 { 0.00033 } else { 0.00065 }) * (1. + 3. * z)
    } else {
        (if n >= 64 { 0.001 } else { 0.00155 }) * (1. + 2. * z * z)
    };
    (t / 6 + 1).min((size / dt).ceil() as usize).min(k - t)
}
pub fn packet(n: usize, seed: u64, ps: &[Pulse], activity: bool) {
    println!("{n} {seed} {}", ps.len());
    for (p, start) in ps.iter().zip(plan(n, ps)) {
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
    let mut cuts = plan(n, ps);
    if mode == Mode::Probe {
        cuts.fill(0)
    }
    let lead = cuts
        .iter()
        .zip(ps)
        .take_while(|(t, p)| **t == steps(n, p))
        .count();
    for p in &ps[..lead] {
        let r = model.advance(&mut cells, p);
        let mut q = *p;
        q.baths = r.spent;
        out.rows.push(row(r.inventory, &q, p));
        out.exact += steps(n, p);
        out.checks += 4;
    }
    if lead == ps.len() {
        return out;
    }
    let mut saved = ps[lead];
    let first_k = steps(n, &saved);
    let first_dt = saved.duration / first_k as f64;
    let start = cuts[lead];
    let entry = cells.clone();
    if start > 0 {
        part(&model, &mut cells, &mut saved, start, first_dt, n);
        out.exact += start;
        out.checks += 4;
    }
    let mut grid = Domain::new(n, seed);
    let mut w = Scratch::new(n);
    let mut work = TubeWork::new(n);
    work.reset();
    let mut acc = Tube::default();
    let mut x = filled(n);
    out.checks += 16;
    for (a, c) in x.iter_mut().zip(&cells) {
        *a = [c.a, c.b, c.t, c.m]
    }
    'pulse: for idx in lead..ps.len() {
        let p = &ps[idx];
        let k = steps(n, p);
        let dt = p.duration / k as f64;
        let mut t = cuts[idx];
        out.checks += 5;
        install(&mut x, if idx == lead { &saved } else { p });
        while t < k {
            let span = if mode == Mode::Probe {
                (if t < 10 {
                    1
                } else {
                    (t / 2 + 1).min((0.003 / dt).ceil() as usize)
                })
                .min(k - t)
            } else {
                interval(n, dt, t, k, cuts[idx], p, acc)
            };
            let mix = recurrence(span);
            w.advance(&mut grid, p, dt, &x, &mix);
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
                    #[cfg(test)]
                    eprintln!("invalid at pulse {idx}, step {t}/{k}");
                    out.failed = true;
                    break 'pulse;
                }
                let mut trial = 1.21 * acc.e + 0.000009 * (32. / n as f64);
                let mut cand = acc;
                for j in 0..4 {
                    cand = acc;
                    work.measure(
                        &mut grid, p, dt, &x, &w.initial, &w.prev, span, &mut cand, 2., trial,
                    );
                    out.monitors += 1;
                    out.checks += 1; // price the extra signed kinetic arithmetic
                    if cand.e <= trial || !(0.0..=0.0022).contains(&cand.e) || j == 3 {
                        break;
                    }
                    trial = cand.e * 1.06;
                }
                if !(cand.e <= trial && cand.e < 0.0022 && cand.t < 0.0022)
                    || (mode == Mode::Reject && idx + 1 == ps.len())
                {
                    #[cfg(test)]
                    eprintln!(
                        "reject at pulse {idx}, step {t}/{k}, trial {trial:.4e}, estimate {cand:?}"
                    );
                    out.failed = true;
                    break 'pulse;
                }
                acc = cand;
            }
            std::mem::swap(&mut x, &mut w.prev);
            t += span;
        }
        out.skipped += k - cuts[idx];
        out.rows.push(observe(&x, p));
        out.checks += 1;
        out.bound = out.bound.max(20f64.sqrt() * acc.e.max(acc.t));
    }
    if out.failed {
        out.rows.truncate(lead);
        out.skipped = 0;
        out.bound = 0.;
        let mut q = saved;
        if q.baths
            .iter()
            .flatten()
            .all(|w| [w.a, w.b, w.t].iter().all(|v| (0.0..=1.).contains(v)))
        {
            part(&model, &mut cells, &mut q, first_k - start, first_dt, n);
            out.exact += first_k - start;
        } else {
            cells = entry;
            q.baths = model.advance(&mut cells, &ps[lead]).spent;
            out.exact += first_k;
        }
        out.rows.push(row(model.inventory(&cells), &q, &ps[lead]));
        out.checks += 5;
        for p in &ps[lead + 1..] {
            let r = model.advance(&mut cells, p);
            let mut q = *p;
            q.baths = r.spent;
            out.rows.push(row(r.inventory, &q, p));
            out.exact += steps(n, p);
            out.checks += 4;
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
        let start = plan(n, ps)[idx];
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
            out.change += m * v;
            out.growth += u * v;
            out.uneven += 0.5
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
    fn through_renewal_then_forced_recovery() {
        let cofeed = Pulse {
            duration: 0.149,
            baths: [Some(Water {
                a: 0.55,
                b: 0.59,
                t: 0.65,
            }); 24],
        };
        let closed = Pulse {
            duration: 0.011,
            baths: [None; 24],
        };
        let tiny = Pulse {
            duration: 1e-15,
            baths: [Some(Water {
                a: 0.,
                b: 1.,
                t: 1.,
            }); 24],
        };
        for next in [closed, tiny] {
            let ps = [cofeed, next];
            let c = plan(32, &ps);
            let first = steps(32, &cofeed) - c[0];
            assert!(first > 0 && c[1] == 0);
            let mut a = run(32, 511, &ps, Mode::Protected);
            let d = dense(32, 511, &ps, &mut a);
            let (e, _) = validate(&d, &a, Mode::Protected);
            assert!(!a.failed && a.skipped > first && a.bound > 0. && e < 0.01);
            let b = run(32, 511, &ps, Mode::Reject);
            let (e, _) = validate(&d, &b, Mode::Reject);
            assert!(
                b.failed
                    && b.attempted > first
                    && b.skipped == 0
                    && b.bound == 0.
                    && b.charge(32) > b.full * 32usize.pow(3)
                    && e < 1e-12
            );
        }
    }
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
