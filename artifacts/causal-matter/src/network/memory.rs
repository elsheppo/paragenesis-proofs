//! A single post-isolation wall increment. See MEMORY.md.
//! Every presence and the first three x digits, 001, are public.
use super::*;

pub const CLOCKS: [f64; 2] = [13. / 16., 9. / 8.];
const BASE_DIGITS: usize = 3;
const MAX_DIGITS: usize = 52 - BASE_DIGITS;
#[derive(Debug)]
pub struct Reading {
    pub cost: Cost,
    pub increment: Result<R, Refusal>,
    /// Largest private prefix at any tip, excluding the public three bits.
    pub depth: usize,
}

// This angular estimate only chooses which bits to acquire. No transcendental
// function occurs in either the acceptance or the lower-bound test.
pub fn distance([_, x, y, z]: Tip) -> f64 {
    let d = [x as f64, y as f64, z as f64];
    if d == [0.; 3] {
        return 0.;
    }
    let (mut lo, mut hi) = (0., 10.);
    for _ in 0..44 {
        let a = (lo + hi) * 0.5;
        let sum: f64 = d.iter().map(|v| (1. + (a * v).powi(2)).sqrt()).sum();
        if sum < 9.5 {
            lo = a;
        } else {
            hi = a;
        }
    }
    d.iter().map(|v| v * (lo * v).asinh()).sum::<f64>() / std::f64::consts::LN_2
}

fn late(mut c: R, tick: usize) -> R {
    let mut p = R::point(0.25);
    for t in 1..=tick {
        p = div(p.scale(8.), R::point(9.));
        if t > 3 {
            c = c.add(p.scale(0.125)).scale(0.25);
        }
    }
    c.scale(3.)
}

fn required_late(ball: &mut Ball, tick: usize, width: f64, cost: &mut Cost, bytes: usize) -> usize {
    let normalized = div(
        R::point(width),
        R::point(3. * 0.25f64.powi((tick - 3) as i32)),
    );
    let response = ball.sensitivity(0, 3, true, Law::Moving, cost, bytes);
    // Simultaneous alternatives on every digit cylinder displace the
    // initial height by 2^-d / 16. At tick one all v >= 37/108.
    // Drop all reinforcing effects of turnover at later ticks.
    let mut gains = Vec::with_capacity(response.tips.len() * 32);
    for (_, lower) in response.tips {
        let mut q = lower.scale(1. / 16.);
        for _ in 0..32 {
            q = q.scale(0.5);
            gains.push(q.lo);
        }
    }
    necessary(gains, normalized.hi, cost)
}

/// Only the integer tick (4..=256), width and bank size are public inputs.
/// A coordinate's first requested private z digit is numbered one.
/// Arithmetic cutoffs may return a refusal, never a best estimate.
pub fn read_late(
    n: usize,
    tick: usize,
    width: f64,
    mut read: impl FnMut(Tip, usize) -> bool,
) -> Reading {
    assert!((1..=1 << 20).contains(&n) && (4..=256).contains(&tick));
    assert!(width.is_finite() && width > 0.);
    let mut cost = Cost::default();
    let trivial = late(R { lo: 0., hi: LIMIT }, tick);
    if trivial.width() <= width {
        return Reading {
            cost,
            depth: 0,
            increment: Ok(trivial),
        };
    }
    // The exact trivial spread is dyadic and normal for every supported
    // tick. If rounding alone defeated it, do not purchase geometry.
    if 3. * LIMIT * 0.25f64.powi((tick - 3) as i32) <= width {
        return Reading {
            cost,
            depth: 0,
            increment: Err(Refusal::Width(trivial.width())),
        };
    }
    let l = (3f64.log2() - width.log2() - 2. * (tick - 3) as f64).max(1.);
    let m = l.min(n as f64);
    let mut level = (l + 2. * m.log2() - 17.).floor().max(0.) as usize;
    let mut prefixes: Vec<Prefix> = vec![];
    let mut depth = 0;
    let mut radius = 3;
    loop {
        // f(y) >= (5/2)|y|_1. Grow enough extra layers to include
        // the unmeasured outer lattice load in the forward enclosure.
        radius = radius.max(level / 2 + 4).min(26).min(3 * (n - 1) + 1);
        let mut index = 0;
        each(n, radius, |tip| {
            if index == prefixes.len() {
                prefixes.push(Prefix {
                    known: true,
                    present: true,
                    digits: BASE_DIGITS,
                    hi_word: 1,
                });
            }
            let z = &mut prefixes[index];
            index += 1;
            let target = ((level as f64 - distance(tip)).ceil() as usize).min(MAX_DIGITS);
            while z.digits < BASE_DIGITS + target {
                z.digits += 1;
                let digit = z.digits - BASE_DIGITS;
                z.hi_word = (z.hi_word << 1) | u64::from(read(tip, digit));
                depth = depth.max(digit);
                cost.digits += 1;
            }
        });
        assert_eq!(prefixes.len(), index);
        cost.passes += 1;
        cost.radius = radius;
        let mut ball = Ball::build(n, radius, &prefixes, Law::Moving);
        let bytes = prefixes.capacity() * size_of::<Prefix>();
        let result = ball
            .propagate(CLOCKS, &mut cost, bytes, Law::Moving)
            .and_then(|p| {
                assert_eq!(p.gates, [2, 3]);
                let y = late(ball.third_solute, tick);
                if y.width() <= width {
                    Ok(y)
                } else {
                    Err(Refusal::Width(y.width()))
                }
            });
        let exhausted = radius == 26.min(3 * (n - 1) + 1)
            && prefixes
                .iter()
                .all(|tip| tip.digits == BASE_DIGITS + MAX_DIGITS);
        if result.is_ok() || exhausted || level >= MAX_DIGITS + 26 * 6 {
            if result.is_ok() {
                cost.mandatory = required_late(&mut ball, tick, width, &mut cost, bytes);
                assert!(cost.mandatory <= cost.bits());
            }
            return Reading {
                cost,
                increment: result,
                depth,
            };
        }
        level += 2;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn endpoint(z: [usize; 2]) -> R {
        // Numerators in quarters of a private height. Enclose the exact
        // dyadic endpoint, including z=1, at maximum internal precision.
        let prefixes = z.map(|j| Prefix {
            known: true,
            present: true,
            digits: 52,
            hi_word: (1u64 << 49) + ((j as u64) << 47).min((1u64 << 49) - 1),
        });
        let mut ball = Ball::build(1, 1, &prefixes, Law::Moving);
        let p = ball
            .propagate(CLOCKS, &mut Cost::default(), 0, Law::Moving)
            .unwrap();
        assert_eq!(p.gates, [2, 3]);
        ball.third_solute
    }
    #[test]
    fn arithmetic_exhaustion() {
        let width = 2f64.powi(-70);
        let late = read_late(1, 64, width, |_, _| panic!("geometry already irrelevant"));
        assert!(matches!(late.increment, Err(Refusal::Width(w)) if w > width));
        assert_eq!((late.cost.bits(), late.cost.passes), (0, 0));
        let early = read_late(1, 4, width, |_, _| false);
        assert!(matches!(early.increment, Err(Refusal::Width(w)) if w > width));
        assert_eq!((early.cost.bits(), early.cost.passes), (98, 1));
    }
    #[test]
    fn exact_minimax() {
        let mut boxes = 0;
        let mut easy = usize::MAX;
        let mut hard = usize::MAX;
        let threshold = 69. / 262144.;
        for d in 0..=2 {
            for e in 0..=2 {
                let step = [4 >> d, 4 >> e];
                let span = |i: usize, j: usize| {
                    let top = endpoint([i, j]);
                    let low = endpoint([i + step[0], j + step[1]]);
                    R {
                        lo: (top.lo - low.hi).next_down(),
                        hi: (top.hi - low.lo).next_up(),
                    }
                };
                let max = span(0, 0);
                let min = span(4 - step[0], 4 - step[1]);
                eprintln!("allocation ({d},{e}) easy={min:?} hard={max:?}");
                if min.hi <= threshold {
                    easy = easy.min(d + e)
                } else {
                    assert!(min.lo > threshold);
                }
                if max.hi <= threshold {
                    hard = hard.min(d + e)
                } else {
                    assert!(max.lo > threshold);
                }
                for i in (0..4).step_by(step[0]) {
                    for j in (0..4).step_by(step[1]) {
                        let s = span(i, j);
                        if i + j > 0 {
                            assert!(s.hi < max.lo);
                        }
                        if i + step[0] < 4 || j + step[1] < 4 {
                            assert!(s.lo > min.hi);
                        }
                        boxes += 1;
                    }
                }
            }
        }
        assert_eq!((boxes, easy, hard), (49, 1, 2));
    }
    #[test]
    fn identical_schedules() {
        for lower in [true, false] {
            let mut x = [R::point(1.); 5];
            let mut p = R::point(0.25);
            let mut height = R::point(if lower { 5. / 8. } else { 9. / 16. });
            let mut m = R::default();
            let mut v = R::default();
            for t in 1..=if lower { 3 } else { 2 } {
                p = div(p.scale(8.), R::point(9.));
                let l = x.map(|x| x.add(p.scale(0.125)));
                x = [R { lo: 0., hi: LIMIT }; 5];
                for _ in 0..96 {
                    let [f, u, a, g, b] = x;
                    let input = if lower && t < 3 { g } else { R::default() };
                    x = [
                        div(
                            l[0].add(u).add(input),
                            R::point(if lower { 3. } else { 2. }),
                        ),
                        div(l[1].add(f).add(a), R::point(3.)),
                        div(l[2].add(u), R::point(3.).add(height)),
                        div(l[3].add(f).add(b), R::point(4.)),
                        div(
                            l[4].add(g.scale(if t == 3 { 1. } else { 2. })),
                            R::point(4.),
                        ),
                    ];
                }
                v = v.add(x[2]);
                m = m.add(x[3]);
                assert!(x[0].lo > x[3].hi);
                eprintln!("lower={lower} tick={t} gate={m:?} v={v:?}");
                match (t, lower) {
                    (1, true) => assert!(m.lo >= 0.5954 && v.lo >= 0.4972),
                    (1, false) => assert!(m.hi <= 0.6317 && v.hi <= 0.5200),
                    (2, true) => assert!(m.lo >= 0.9852 && v.lo >= 0.8508),
                    (2, false) => assert!(m.hi <= 1.0967 && v.hi <= 0.9267),
                    (3, true) => assert!(m.lo >= 1.2101),
                    _ => unreachable!(),
                }
                height = R {
                    lo: (height.lo - x[2].hi).next_down().max(0.),
                    hi: (height.hi - x[2].lo).next_up().max(0.),
                };
            }
        }
    }
}
