//! An aperture can feed in either direction. See EXCHANGE.md.
//! The first (monotone) measurement supplies the spatial weights.
//! All output checks propagate the full history with interval arithmetic.
use super::*;

pub mod profile;
pub mod residence;

const MAX: f64 = 2.25;
fn excess(a: R, b: R) -> R {
    R {
        lo: (a.lo - b.hi).next_down().max(0.),
        hi: if a.hi <= b.lo {
            0.
        } else {
            (a.hi - b.lo).next_up()
        },
    }
}

fn height(p: &Prefix) -> R {
    let d = (1u64 << (p.digits + 1)) as f64;
    R {
        lo: 0.5 + p.hi_word as f64 / d,
        hi: 0.5 + (p.hi_word + 1) as f64 / d,
    }
}

fn alpha(h: R) -> R {
    div(h, excess(R::point(4.), h))
}

struct Pair {
    h: R,
    c: R,
    fixed: f64,
}

// One row for each bank site, plus three terminal rows. Eliminate
// each satellite for a single tick only. Keep its inventory forever.
struct Patch {
    rows: Vec<Row>,
    pairs: Vec<Pair>,
    c: Vec<R>,
    u: Vec<R>,
    rhs: Vec<R>,
}
impl Patch {
    fn new(n: usize, radius: usize, read: &[Prefix], cost: &mut Cost, bytes: usize) -> Self {
        let side = n.min(radius);
        let id = |[a, x, y, z]: Tip| 3 + x + side * (y + side * (z + side * a));
        let mut rows = Vec::with_capacity(3 + read.len());
        let mut pairs = Vec::with_capacity(read.len());
        let mut b = Row::new(0, 4., TICKS);
        for a in 0..2 {
            b.link(1 + a, false);
        }
        rows.push(b);
        for a in 0..2 {
            let mut g = Row::new(1 + a, 4., TICKS);
            g.link(0, false);
            g.link(id([a, 0, 0, 0]), false);
            rows.push(g);
        }
        each(n, radius, |tip| {
            let [a, x, y, z] = tip;
            let mut r = Row::new(id(tip), 0., TICKS);
            if x + y + z == 0 {
                r.link(1 + a, false);
                r.link(id([1 - a, 0, 0, 0]), true);
            }
            for d in 1..4 {
                let mut v = tip;
                if tip[d] > 0 {
                    v[d] -= 1;
                    r.link(id(v), true);
                }
                if tip[d] + 1 < n {
                    v[d] = tip[d] + 1;
                    if x + y + z + 1 == radius {
                        r.exterior += 1;
                    } else {
                        r.link(id(v), true);
                    }
                }
            }
            let fixed = 4. + r.count[0] as f64 + (r.count[1] + r.exterior) as f64 * 0.125;
            pairs.push(Pair {
                h: height(&read[pairs.len()]),
                c: R::point((2 * ((a + x + y + z) % 2)) as f64),
                fixed,
            });
            rows.push(r);
        });
        assert_eq!(pairs.len(), read.len());
        let c = vec![R::point(1.); 3 + 2 * side.pow(3)];
        let u = vec![R::default(); c.len()];
        let rhs = u.clone();
        cost.bytes = cost.bytes.max(
            bytes
                + rows.capacity() * size_of::<Row>()
                + pairs.capacity() * size_of::<Pair>()
                + (c.capacity() + u.capacity() + rhs.capacity()) * size_of::<R>(),
        );
        Self {
            rows,
            pairs,
            c,
            u,
            rhs,
        }
    }

    // Ground the exterior on the adjoint. On the forward solve leave
    // its concentration free on [0,MAX] at every tick and retain the
    // conductance on the diagonal. Build the Schur system afresh.
    fn solve(&mut self, t: usize, release: R, adjoint: bool, cost: &mut Cost) {
        self.u.fill(R::default());
        self.rhs.fill(R::default());
        for (j, r) in self.rows.iter_mut().enumerate() {
            if r.live_through < t {
                continue;
            }
            let i = r.idx;
            self.u[i] = R {
                lo: 0.,
                hi: if adjoint { 1. } else { MAX },
            };
            let mut b = if adjoint {
                R::point(f64::from(i == 0))
            } else {
                self.c[i].add(release).add(R {
                    lo: 0.,
                    hi: r.exterior as f64 * 0.125 * MAX,
                })
            };
            if j >= 3 {
                let p = &self.pairs[j - 3];
                let a = alpha(p.h);
                r.diag = excess(R::point(p.fixed), a.scale(4.));
                if !adjoint {
                    b = b.add(a.times(p.c.add(release)));
                }
            }
            self.rhs[i] = b;
        }
        for _ in 0..SWEEPS {
            let mut tighter = false;
            for r in &self.rows {
                if r.live_through < t {
                    continue;
                }
                let i = r.idx;
                let y = r.next(self.rhs[i], &self.u);
                let lo = self.u[i].lo.max(y.lo);
                let hi = self.u[i].hi.min(y.hi);
                assert!(lo <= hi && hi.is_finite());
                tighter |= lo > self.u[i].lo || hi < self.u[i].hi;
                self.u[i] = R { lo, hi };
                cost.updates += 1;
                cost.adjoint += usize::from(adjoint);
            }
            if !tighter {
                break;
            }
        }
    }

    // Lower bound for ANY transcript on this input. Use an auxiliary
    // solve at the globally smallest aperture, independent of our reads.
    fn lower(&mut self, width: f64, cost: &mut Cost) -> usize {
        for p in &mut self.pairs {
            p.h = R::point(0.5);
        }
        let release = div(R::point(1.), R::point(36.));
        self.solve(1, release, false, cost);
        std::mem::swap(&mut self.c, &mut self.u);
        self.solve(1, R::default(), true, cost);
        let mut gains = Vec::with_capacity(32 * self.pairs.len());
        for (p, r) in self.pairs.iter().zip(&self.rows[3..]) {
            let cv = self.c[r.idx];
            let cw = div(p.c.add(release).add(p.h.times(cv)), R::point(3.5));
            let mut w = self.u[r.idx]
                .times(R::point(1.).add(alpha(p.h)))
                .times(cv.add(cw))
                .scale(0.5);
            for _ in 0..32 {
                w = w.scale(0.5);
                gains.push(w.lo);
            }
        }
        necessary(gains, width, cost)
    }

    fn predict(
        &mut self,
        thresholds: [f64; 2],
        theta: f64,
        speed: f64,
        cost: &mut Cost,
    ) -> Result<Prediction, Refusal> {
        let mut y = Prediction {
            gates: [NO_EVENT; 2],
            traps: [NO_EVENT; 2],
            decision_ticks: TICKS,
            mass: [R::default(); TICKS + 1],
            gate_mass: [[R::default(); TICKS + 1]; 2],
        };
        let mut p = R::point(0.25);
        for t in 1..=TICKS {
            p = div(p.scale(8.), R::point(9.));
            let release = p.scale(0.125);
            let sinks = 1 + y.gates.iter().filter(|&&g| g < t).count();
            if sinks == 3 {
                self.c[0] = self.c[0].add(release).scale(0.25);
                cost.updates += 1;
            } else {
                self.solve(t, release, false, cost);
                std::mem::swap(&mut self.c, &mut self.u);
                for (pair, r) in self.pairs.iter_mut().zip(&self.rows[3..]) {
                    let v = self.c[r.idx];
                    pair.c = div(
                        pair.c.add(release).add(pair.h.times(v)),
                        excess(R::point(4.), pair.h),
                    );
                    let s = v.add(pair.c);
                    let cap = R::point(0.125).add(excess(s, R::point(theta)).scale(20.));
                    let proposed = R {
                        lo: s.lo.min(cap.lo).min(1.),
                        hi: s.hi.min(cap.hi).min(1.),
                    };
                    if speed > 0. {
                        pair.h = excess(pair.h, proposed.scale(speed));
                    }
                    cost.front_updates += 1;
                }
            }
            y.mass[t] = y.mass[t - 1].add(self.c[0].scale(sinks as f64));
            for (a, &threshold) in thresholds.iter().enumerate() {
                let mut v = y.gate_mass[a][t - 1];
                if t <= y.gates[a] {
                    v = v.add(self.c[1 + a]);
                    if v.lo >= threshold {
                        y.gates[a] = t;
                        self.rows[1 + a].live_through = t;
                    } else if v.hi >= threshold {
                        return Err(Refusal::Gate {
                            index: a,
                            tick: t,
                            range: v,
                        });
                    }
                }
                y.gate_mass[a][t] = v;
            }
        }
        Ok(y)
    }
}

/// Digit d is the d-th binary digit of x (first private digit is 1).
/// No query reveals an event or the state of a satellite.
pub fn predict(
    n: usize,
    thresholds: [f64; 2],
    theta: f64,
    speed: f64,
    width: f64,
    read: impl FnMut(Tip, usize) -> bool,
) -> Audit {
    run(n, thresholds, theta, speed, width, false, read)
}

/// Estimate the time-dependent weight from the last gate test reached.
/// The oracle is identical to predict. Only acquisition changes.
pub fn weighted(
    n: usize,
    thresholds: [f64; 2],
    theta: f64,
    speed: f64,
    width: f64,
    read: impl FnMut(Tip, usize) -> bool,
) -> Audit {
    run(n, thresholds, theta, speed, width, true, read)
}

fn run(
    n: usize,
    thresholds: [f64; 2],
    theta: f64,
    speed: f64,
    width: f64,
    weighted: bool,
    mut read: impl FnMut(Tip, usize) -> bool,
) -> Audit {
    assert!((1..=1 << 20).contains(&n) && theta.is_finite() && theta >= 0.);
    assert!((0.0..=1.).contains(&speed));
    assert!(width > 0. && width.is_finite() && thresholds.iter().all(|v| v.is_finite() && *v > 0.));
    let mut cost = Cost::default();
    let mut prefixes = vec![];
    let l = (-width.log2()).clamp(1., 52.);
    let mut level = if weighted {
        l + 3. * (l / 5.).clamp(1., n as f64).log2()
    } else {
        l.ceil() + 3.
    };
    let mut through = 1;
    loop {
        let radius = (level as usize / 3 + 2).min(26).min(3 * (n - 1) + 1);
        cost.radius = radius;
        cost.passes += 1;
        let mut count = 0;
        each(n, radius, |_| count += 1);
        prefixes.resize(count, Prefix::default());
        let bytes = prefixes.capacity() * size_of::<Prefix>();
        let mut ball = Patch::new(n, radius, &prefixes, &mut cost, bytes);
        ball.solve(1, R::default(), true, &mut cost);
        let mut j = 0;
        each(n, radius, |tip| {
            let k = ball.u[ball.rows[3 + j].idx].hi;
            let r = tip[1..].iter().sum::<usize>() as f64;
            let extra = if weighted && through > 1 {
                (through - 1) as f64 * (1. + r.min(speed.recip() - 1.) / (20 * TICKS) as f64).log2()
            } else {
                0.
            };
            let goal = ((level + k.log2() + extra).ceil() as usize).min(52);
            let z = &mut prefixes[j];
            while z.digits < goal {
                z.digits += 1;
                z.hi_word = (z.hi_word << 1) | u64::from(read(tip, z.digits));
                cost.digits += 1;
            }
            ball.pairs[j].h = height(z);
            j += 1;
        });
        let result = match ball.predict(thresholds, theta, speed, &mut cost) {
            Ok(y) if y.width() > width => {
                through = y.cut().min(TICKS);
                Err(Refusal::Width(y.width()))
            }
            Err(Refusal::Gate { index, tick, range }) => {
                through = tick;
                Err(Refusal::Gate { index, tick, range })
            }
            other => other,
        };
        let exhausted =
            radius == 26.min(3 * (n - 1) + 1) && prefixes.iter().all(|p| p.digits == 52);
        if result.is_ok() || level >= 100. || exhausted {
            if result.is_ok() {
                drop(ball);
                let mut check = Patch::new(n, radius, &prefixes, &mut cost, bytes);
                cost.mandatory = check.lower(width, &mut cost);
                assert!(cost.mandatory <= cost.bits());
            }
            return Audit {
                cost,
                output: result,
            };
        }
        level += if weighted {
            match result {
                Err(Refusal::Width(w)) => (w / width).log2().clamp(0.5, 4.),
                _ => 2.,
            }
        } else {
            4.
        };
    }
}
