//! A continuum connector class with a geometry oracle. See APERTURE.md.
//! Each input read reveals an initial opening. No duty to sample a tail.
use crate::certificate::Range as R;

pub const STEPS: usize = 16;
pub const MAIN: [f64; 2] = [0.4453125, 0.625];
pub const MAX_COUNT: usize = 1 << 48;

fn up(x: f64) -> f64 {
    if x == 0. {
        0.
    } else {
        x.next_up()
    }
}
fn sub(x: R, y: R) -> R {
    R {
        lo: (x.lo - y.hi).next_down().max(0.),
        hi: up(x.hi - y.lo).max(0.),
    }
}
fn div(x: R, y: R) -> R {
    assert!(y.lo > 0.);
    R {
        lo: (x.lo / y.hi).next_down().max(0.),
        hi: if x.hi == 0. {
            0.
        } else {
            (x.hi / y.lo).next_up()
        },
    }
}
fn point(x: f64) -> R {
    R::point(x)
}
fn inv(i: usize) -> R {
    div(point(1.), point(i as f64))
}

#[derive(Clone, Copy, Debug)]
pub struct Slit {
    /// Transverse span, in unit-length and unit-diffusivity connectors.
    pub span: R,
    /// Lower and upper heights of inscribed and circumscribed through prisms.
    pub height: R,
    pub alpha: f64,
    pub beta: f64,
}
impl Slit {
    pub fn main(height: f64) -> Self {
        Self {
            span: point(0.5),
            height: point(height),
            alpha: 0.5,
            beta: 0.46875,
        }
    }
    pub fn branch(i: usize, height: f64) -> Self {
        assert!((1..=MAX_COUNT).contains(&i));
        let b = inv(i);
        Self {
            span: b.times(b).scale(0.25),
            height: point(height),
            alpha: 0.75 + (i % 5) as f64 / 16.,
            beta: (i % 4) as f64 / 8.,
        }
    }
    fn conductance(self, total: R, difference: R) -> R {
        let a = point(self.alpha);
        let b = point(self.beta);
        let advance = a
            .add(b)
            .times(total)
            .add(sub(a, b).times(difference))
            .scale(0.5);
        self.span.times(sub(self.height, advance))
    }
}

#[derive(Clone, Debug)]
pub struct Trace {
    /// Post-step seal bracket, STEPS+1 denotes beyond the horizon.
    pub cut: [usize; 2],
    /// Cumulative B uptake at times 0..=STEPS.
    pub mass: [R; STEPS + 1],
    /// Total conductance at the start of each tick.
    pub conductance: [R; STEPS],
}
impl Trace {
    pub fn width(&self) -> f64 {
        self.mass.iter().map(|m| m.width()).fold(0., f64::max)
    }
    pub fn decided(&self, width: f64) -> bool {
        self.cut[0] == self.cut[1] && self.width() <= width
    }
}

fn enclose(read: &[Slit], tail_span: f64) -> Trace {
    let mut p = point(0.25);
    let mut s = point(1.125);
    let mut d = point(0.875);
    let mut total = R::default();
    let mut difference = R::default();
    let mut mass = [R::default(); STEPS + 1];
    let mut conductance = [R::default(); STEPS];
    let mut cut = [STEPS + 1; 2];
    let opening = |total: R, difference: R| {
        // All missing branches together. The narrowest admissible height
        // is zero. Advance is at least 3/8 of the total two-bank uptake.
        let band = sub(point(0.25), total.scale(0.375)).scale(tail_span);
        read.iter().fold(
            R {
                lo: 0.,
                hi: band.hi,
            },
            |g, &j| g.add(j.conductance(total, difference)),
        )
    };
    let mut g = opening(total, difference);
    for t in 1..=STEPS {
        conductance[t - 1] = g;
        p = div(p, point(1.125));
        s = div(s.add(p.scale(0.25)), point(1.25));
        d = div(d, point(1.25).add(g.scale(2.)));
        total = total.add(s.scale(0.25));
        difference = difference.add(d.scale(0.25));
        mass[t] = sub(total, difference).scale(0.5);
        g = opening(total, difference);
        if g.lo == 0. {
            cut[0] = cut[0].min(t);
        }
        if g.hi == 0. {
            cut[1] = cut[1].min(t);
        }
    }
    Trace {
        cut,
        mass,
        conductance,
    }
}

/// The caller supplies a guaranteed open initial route and conservative
/// through-prism bounds. Nonnegative advancing thickness, alpha >= beta.
pub fn envelope(slits: &[Slit]) -> Trace {
    let mut charge = R::default();
    for s in slits {
        for x in [s.span, s.height] {
            assert!(0. <= x.lo && x.lo <= x.hi && x.hi.is_finite());
        }
        assert!(s.alpha >= s.beta && s.beta >= 0. && s.alpha.is_finite());
        charge = charge.add(s.span.scale(s.alpha));
    }
    assert!(charge.hi <= 1., "uncertified wall mass allocation");
    let out = enclose(slits, 0.);
    assert!(out.conductance[0].lo > 0.);
    out
}

#[derive(Debug)]
pub struct Receipt {
    pub trace: Trace,
    pub queries: usize,
    pub passes: usize,
    pub evaluated_slits: usize,
}
fn tail(count: usize, read: usize) -> f64 {
    if count == read {
        return 0.;
    }
    let a = if read == 0 { point(2.) } else { inv(read) };
    sub(a, inv(count)).scale(0.25).hi
}
/// Only the main height and the inspected prefix are materialized. Width
/// applies to the entire B curve. Err signals a numerical refusal.
pub fn observe(
    count: usize,
    width: f64,
    mut read: impl FnMut(usize) -> f64,
) -> Result<Receipt, Box<Receipt>> {
    assert!(count <= MAX_COUNT && width > 0.);
    let main = read(0);
    assert!(MAIN.contains(&main));
    let mut slits = vec![Slit::main(main)];
    let (mut passes, mut evaluated) = (0, 0);
    loop {
        let n = slits.len() - 1;
        passes += 1;
        evaluated += slits.len();
        let trace = enclose(&slits, tail(count, n));
        let result = Receipt {
            trace,
            queries: slits.len(),
            passes,
            evaluated_slits: evaluated,
        };
        if result.trace.decided(width) {
            return Ok(result);
        }
        if n == count {
            return Err(Box::new(result));
        }
        for i in n + 1..=count.min(1.max(n * 2)) {
            let x = read(i);
            assert!((0. ..=0.25).contains(&x));
            slits.push(Slit::branch(i, x));
        }
    }
}
/// A necessary charge on *every* transcript. First tick contrast gives
/// a lower modulus, and the most informative k branch reads remove at
/// most the first k terms of the inverse-square series.
pub fn required(count: usize, width: f64) -> usize {
    assert!(count <= MAX_COUNT && width > 0.);
    let (mut lo, mut hi) = (0, count);
    while lo < hi {
        let k = lo + (hi - lo) / 2;
        // G0 <= 0.5, a+2G0 <= 2.25, r*d0 = 7/32.
        let gain = div(point(0.21875), point(2.25 * 2.25));
        let lower = inv(k + 1);
        let upper = inv(count + 1);
        let gap = gain.times(sub(lower, upper)).scale(0.0625).lo;
        if gap > width {
            lo = k + 1;
        } else {
            hi = k;
        }
    }
    1 + lo
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn a_vanishing_upper_contrast_still_encloses_positive_underflow() {
        let u = div(point(1e-200), point(1e200));
        assert_eq!(u.lo, 0.);
        assert!(u.hi > 0.);
    }
}

/// Critical fixed main height. Both cuts 6 and 7 are attainable for every N>0.
pub const CRITICAL: f64 = 31059. / 65536.;

#[derive(Debug)]
pub struct BitReceipt {
    pub trace: Trace,
    pub bits: usize,
    pub sites: usize,
    pub passes: usize,
    pub evaluated: usize,
    pub max_depth: usize,
}
/// Binary height expansion of 4*x_i with one unit-cost observation per
/// digit. Both expansions of a dyadic number are permitted. Stage j
/// observes indices i < 2^j down to 2(j−floor(log2 i)) digits each.
/// Passing a stage budget limits allocation. No hidden full-height calls.
pub fn bits(
    count: usize,
    main: f64,
    width: f64,
    max_stage: usize,
    mut query: impl FnMut(usize, usize) -> bool,
) -> Result<BitReceipt, Box<BitReceipt>> {
    assert!(count <= MAX_COUNT && max_stage <= 26 && width > 0. && (0.44..=0.625).contains(&main));
    let mut slits = vec![Slit::main(main)];
    let mut cost = 0;
    let mut evaluated = 0;
    for j in 0..=max_stage {
        let stop = count.min((1usize << j) - 1);
        for i in slits.len()..=stop {
            let mut s = Slit::branch(i, 0.);
            s.height.hi = 0.25;
            slits.push(s);
        }
        for (i, s) in slits.iter_mut().enumerate().skip(1) {
            let depth = 2 * (j - i.ilog2() as usize);
            for digit in depth - 1..=depth {
                // Both endpoints have at most 52 binary digits plus the
                // leading 1. The midpoint is exact at every allowed stage.
                let middle = (s.height.lo + s.height.hi) * 0.5;
                if query(i, digit) {
                    s.height.lo = middle;
                } else {
                    s.height.hi = middle;
                }
                cost += 1;
            }
        }
        let trace = enclose(&slits, tail(count, stop));
        evaluated += slits.len();
        let receipt = BitReceipt {
            trace,
            bits: cost,
            sites: stop,
            passes: j + 1,
            evaluated,
            max_depth: if stop > 0 { 2 * j } else { 0 },
        };
        if receipt.trace.decided(width) {
            return Ok(receipt);
        }
        if j == max_stage {
            return Err(Box::new(receipt));
        }
    }
    unreachable!()
}
