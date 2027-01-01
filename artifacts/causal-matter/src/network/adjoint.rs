//! Online output-specific digit requests for a growing ball.
//! A failed gate, a hidden capture or the largest B width picks the
//! backward forcing. Acceptance always goes through the forward box.
use super::*;

#[derive(Clone, Copy, Debug)]
pub enum Law {
    /// v and u may freeze on successive ticks at every present tip.
    Fast,
    /// Sites with odd arm+x+y+z keep absorbing, the others may freeze.
    Checkerboard,
    /// v has enough capacity to stay reactive throughout.
    Persistent,
    /// A unit wall loss at each present v advances an absorbing duct.
    /// Its width (1+x)/2 is reduced by every local wall deposit.
    Moving,
    /// As Checkerboard except both root v persist and their u have
    /// unit loss and unobserved first-dose captures at the given levels.
    /// Measure only intrinsic B uptake for 12 ticks (11 decision ticks).
    Hidden([f64; 2]),
}
impl Law {
    pub(super) fn moving(self) -> bool {
        matches!(self, Self::Moving)
    }
    pub(super) fn hidden(self) -> bool {
        matches!(self, Self::Hidden(_))
    }
    pub(super) fn persistent(self, tip: Tip) -> bool {
        match self {
            Self::Fast => false,
            Self::Persistent | Self::Moving => true,
            Self::Hidden(_) if tip[1..] == [0; 3] => true,
            _ => tip.iter().sum::<usize>() % 2 == 1,
        }
    }
}

pub(super) struct Sensitivity {
    // The first term encloses the sum of all local adjoints at v.
    // The second bounds the response to a simultaneous unit diagonal
    // increase from below when earlier decisions and presences agree.
    pub(super) tips: Vec<(R, R)>,
    exterior: R,
    max_exterior: f64,
}
impl Ball {
    pub(super) fn sensitivity(
        &mut self,
        slot: usize,
        tick: usize,
        point_b: bool,
        law: Law,
        cost: &mut Cost,
        bytes: usize,
    ) -> Sensitivity {
        let mut future = vec![R::default(); self.slots];
        let mut u = future.clone();
        let mut tips = vec![(R::default(), R::default()); (self.rows.len() - 3) / 3];
        let mut exterior = R::default();
        let mut max_exterior = 0f64;
        let bytes = bytes + self.fronts.capacity() * size_of::<[R; TICKS]>();
        cost.bytes = cost.bytes.max(
            bytes
                + self.rows.capacity() * size_of::<Row>()
                + (future.capacity() + u.capacity()) * size_of::<R>()
                + tips.capacity() * size_of::<(R, R)>(),
        );
        let mut minima = [R::default(); TICKS + 1];
        minima[1] = div(
            R::point(37.),
            R::point(if law.moving() { 108. } else { 72. }),
        );
        let mut p = R::point(0.25);
        for t in 1..=tick {
            p = div(p.scale(8.), R::point(9.));
            if t > 1 {
                minima[t] = minima[t - 1].add(p.scale(0.125)).scale(0.25);
            }
        }
        for t in (1..=tick).rev() {
            let count = self.rows[1..3]
                .iter()
                .filter(|r| r.live_through < t)
                .count();
            let gain = if point_b {
                usize::from(t == tick)
            } else if slot == 0 && !law.hidden() {
                1 + count
            } else {
                1
            };
            future[slot] = future[slot].add(R::point(gain as f64));
            // Once B is isolated the reverse suffix has only one entry.
            if count == 2 && slot == 0 {
                future[0] = future[0].scale(0.25);
                cost.adjoint += 1;
                cost.updates += 1;
                continue;
            }
            if law.moving() {
                for (site, h) in self.rows[3..].chunks_exact_mut(3).zip(&self.fronts) {
                    site[2].diag = h[t - 1];
                    cost.front_updates += 1;
                }
            }
            // Active inverse has row sums <=1. A common ceiling must
            // cover the ENCLOSED RHS, including its arithmetic slack.
            let hi = future.iter().map(|r| r.hi).fold(0., f64::max);
            for row in &self.rows {
                u[row.idx] = if t <= row.live_through {
                    R { lo: 0., hi }
                } else {
                    R::default()
                };
            }
            for _ in 0..SWEEPS {
                let mut changed = false;
                for row in &self.rows {
                    if row.live_through < t {
                        continue;
                    }
                    let i = row.idx;
                    let y = row.next(future[i], &u);
                    // For an unread fast pair, either site might already
                    // have disappeared. No strictly positive lower value
                    // is then available to the inverse comparison.
                    let lo = if t > row.certain_through {
                        0.
                    } else {
                        u[i].lo.max(y.lo)
                    };
                    let hi = u[i].hi.min(y.hi);
                    assert!(lo <= hi && hi.is_finite());
                    changed |= lo > u[i].lo || hi < u[i].hi;
                    u[i] = R { lo, hi };
                    cost.updates += 1;
                    cost.adjoint += 1;
                }
                if !changed {
                    break;
                }
            }
            for (link, (h, lower)) in self.rows[3..].chunks_exact(3).zip(&mut tips) {
                let v = u[link[2].idx];
                if !law.moving() || t == 1 {
                    *h = h.add(v);
                    *lower = lower.add(v.times(minima[t]));
                }
                let outer = u[link[0].idx].scale(link[0].exterior as f64 * 0.125 * LIMIT);
                max_exterior = max_exterior.max(outer.hi);
                exterior = exterior.add(outer);
            }
            std::mem::swap(&mut future, &mut u);
        }
        Sensitivity {
            tips,
            exterior,
            max_exterior,
        }
    }
}

// Hold the actual presences fixed on every completion. Even without
// a single read at an actual present tip, the admissible rate width
// is >=1/2. At 1 read it remains 1/2, at 2 reads it is >=1/6.
// Relax the first two marginal improvements to 1/6 each to permit
// sorting independently of prerequisites. All later gains decrease.
fn dose_required(read: &[Prefix], s: &Sensitivity, width: f64, cost: &mut Cost) -> usize {
    let mut gains = Vec::new();
    for (a, (_, k)) in read.iter().zip(&s.tips) {
        if !a.present {
            continue;
        }
        let half = div(*k, R::point(6.)).lo;
        gains.extend([half, half]);
        for b in 2..=30 {
            let h = R::point(1. / (1u64 << b) as f64);
            let product = R::point(2. - 2. * h.lo).times(R::point(2. - h.lo));
            gains.push(k.times(div(h, product)).lo);
        }
    }
    necessary(gains, width, cost)
}

fn finish(mut ball: Ball, r: &[Prefix], law: Law, width: f64, cost: &mut Cost, bytes: usize) {
    // The first solve never depends on the gate schedule. For later
    // observations use common gate schedules or the strict jump regime.
    if !law.hidden() || width < 9e-7 {
        let sensitivity = ball.sensitivity(0, TICKS, false, law, cost, bytes);
        cost.mandatory = dose_required(r, &sensitivity, width, cost);
    }
    let mut first = ball.column(cost, bytes);
    if law.moving() {
        // required() uses 1/2 as the minimal concentration. Relax to
        // 1/3 for v with both intrinsic loss and a separate passage.
        for x in &mut first {
            x.lo = div(R::point(x.lo).scale(2.), R::point(3.)).lo;
        }
    }
    cost.mandatory = cost.mandatory.max(required(r, &first, width, cost));
    assert!(cost.mandatory <= cost.bits());
}

/// Ask the oracle only through its declared prefix interface. Each
/// marked batch includes the largest contributions to the failing test.
/// An extra batch uses the enclosed lower sensitivities to skip straight
/// to a conservative equal budget for that test. The latter changes the
/// additive term, since every such charge has a matching true weight.
pub fn guided(
    n: usize,
    thresholds: [f64; 2],
    width: f64,
    max_radius: usize,
    law: Law,
    read: impl FnMut(Tip, usize) -> bool,
) -> Audit {
    solve(n, thresholds, width, max_radius, law, false, read)
}

/// Permit unresolved presences inside a local solve. Bit proposals
/// use a common per-site width cap. Only propagate() can certify.
pub fn sparse(
    n: usize,
    thresholds: [f64; 2],
    width: f64,
    max_radius: usize,
    law: Law,
    read: impl FnMut(Tip, usize) -> bool,
) -> Audit {
    solve(n, thresholds, width, max_radius, law, true, read)
}

fn solve(
    n: usize,
    thresholds: [f64; 2],
    width: f64,
    max_radius: usize,
    law: Law,
    selective: bool,
    mut read: impl FnMut(Tip, usize) -> bool,
) -> Audit {
    assert!(
        n > 0 && n <= 1 << 20 && width > 0. && width.is_finite() && (1..=26).contains(&max_radius)
    );
    let valid = |x: &f64| *x > 0. && x.is_finite();
    assert!(thresholds.iter().all(valid));
    if let Law::Hidden(h) = law {
        assert!(h.iter().all(valid));
    }
    let mut cost = Cost::default();
    let mut prefixes = Vec::new();
    let mut radius = 1;
    loop {
        cost.radius = radius;
        cost.passes += 1;
        let mut index = 0;
        each(n, radius, |tip| {
            if selective && index == prefixes.len() {
                prefixes.push(Prefix::default());
            } else if index == prefixes.len() {
                let present = read(tip, 0);
                prefixes.push(Prefix {
                    known: true,
                    present,
                    ..Prefix::default()
                });
                cost.presences += 1;
                cost.present += usize::from(present);
            }
            index += 1;
        });
        assert_eq!(prefixes.len(), index);
        let bytes = prefixes.capacity() * size_of::<Prefix>();
        let mut ball = Ball::build(n, radius, &prefixes, law);
        let forward = ball.propagate(thresholds, &mut cost, bytes, law);
        let (slot, tick, uncertainty, reason) = match forward {
            Ok(p) if p.width() <= width => {
                finish(ball, &prefixes, law, width, &mut cost, bytes);
                return Audit {
                    cost,
                    output: Ok(p),
                };
            }
            Ok(p) => {
                let t = (1..=TICKS)
                    .max_by(|&a, &b| p.mass[a].width().total_cmp(&p.mass[b].width()))
                    .unwrap();
                (0, t, p.width(), Refusal::Width(p.width()))
            }
            Err(e @ Refusal::Gate { index, tick, range }) => (1 + index, tick, range.width(), e),
            Err(e @ Refusal::Trap { index, tick, range }) => {
                (ball.rows[4 + 3 * index].idx, tick, range.width(), e)
            }
            Err(Refusal::Width(_)) => unreachable!(),
        };
        let s = ball.sensitivity(slot, tick, false, law, &mut cost, bytes);
        let input_width = |z: &Prefix| {
            if !z.known {
                if law.moving() {
                    2.
                } else {
                    1.
                }
            } else if law.moving() && z.present {
                (if selective { 0.5 } else { 1. }) / (1u64 << z.digits) as f64
            } else {
                z.sink().width()
            }
        };
        let mut highest: f64 = 0.;
        let mut sum = 0.;
        for (z, (k, _)) in prefixes.iter().zip(&s.tips) {
            let w = k.hi * input_width(z);
            highest = highest.max(w);
            sum += w;
        }
        let mut changed = false;
        let local = if selective {
            s.exterior.hi < 0.45 * uncertainty
        } else if law.moving() {
            highest >= s.max_exterior
        } else {
            sum >= s.exterior.hi
        };
        if highest > 0. && (local || radius == max_radius) {
            let mut j = 0;
            let count = prefixes.len() as f64;
            // Find a common cap such that even the sum of small terms
            // counts toward the proposed budget. These scalar decisions
            // affect cost, never the enclosure. Bound any jump by the
            // observed lower adjoint with a constant amount of slack.
            let limit = if selective {
                let target = if slot == 0 { width } else { uncertainty * 0.25 };
                let (mut lo, mut hi) = (0., highest);
                for _ in 0..32 {
                    let mid = (lo + hi) * 0.5;
                    let mass: f64 = prefixes
                        .iter()
                        .zip(&s.tips)
                        .map(|(z, (k, _))| (input_width(z) * k.hi).min(mid))
                        .sum();
                    if mass > target {
                        hi = mid;
                    } else {
                        lo = mid;
                    }
                }
                hi.min(0.75 * highest)
            } else {
                0.
            };
            each(n, radius, |tip| {
                let z = &mut prefixes[j];
                let k = s.tips[j].0;
                j += 1;
                let w = k.hi * input_width(z);
                if !z.known && w >= limit {
                    z.present = read(tip, 0);
                    z.known = true;
                    cost.presences += 1;
                    cost.present += usize::from(z.present);
                    changed = true;
                }
                if !z.present || w < limit {
                    return;
                }
                let mark = usize::from(w >= 0.75 * highest);
                let batch = if selective {
                    let admissible = if slot == 0 { width } else { uncertainty };
                    let price = (k.lo * count * 4. / admissible).log2().ceil() as usize;
                    let ideal =
                        z.digits + ((k.hi * input_width(z) / limit).log2().ceil() as usize).min(52);
                    ideal.min(price)
                } else {
                    (k.lo * count / uncertainty).log2().ceil() as usize
                };
                let goal = batch.max(z.digits + mark).min(52);
                while z.digits < goal {
                    z.digits += 1;
                    z.hi_word = (z.hi_word << 1) | u64::from(read(tip, z.digits));
                    cost.digits += 1;
                    changed = true;
                }
            });
        }
        if !changed {
            if radius == max_radius || s.exterior.hi == 0. {
                return Audit {
                    cost,
                    output: Err(reason),
                };
            }
            radius = (radius + if radius < 4 { 1 } else { 2 }).min(max_radius);
        }
    }
}
