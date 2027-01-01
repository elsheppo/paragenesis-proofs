//! Response substitutions and a conservative round-robin query procedure.
//! Sharp formulas concern real arithmetic. Returned floating witnesses
//! approximate the constructions in ORDER.md.
use crate::aperture::{envelope, Slit, Trace};

/// Actual large height a, virtual small b, actual small y, virtual large x.
/// Heights and the allowed discrepancy of largest heights lie in [0,1].
#[derive(Clone, Copy, Debug)]
pub struct Swap {
    p: f64,
    sigma: f64,
    a: f64,
    pub b: f64,
}
impl Swap {
    pub fn new(p: f64, sigma: f64, a: f64) -> Self {
        assert!(p > 0. && p <= 1. && (0. ..=1.).contains(&sigma) && (0. ..=1.).contains(&a));
        let b = if p <= 1. / 3. && sigma >= 0.5 { 0.5 } else { a };
        Self { p, sigma, a, b }
    }
    /// Reply when the delayed coordinate is needed.
    pub fn reply(self, y: f64) -> f64 {
        assert!((0. ..=1.).contains(&y));
        let Self { p, sigma, a, .. } = self;
        if p <= 1. / 3. && sigma >= 0.5 {
            return a;
        }
        let q = if y >= a { p } else { 1. - p };
        let x = a.min(y) + 2. * q / (1. + q) * (y - a).abs();
        x.max(y - sigma).min(1.)
    }
    pub fn bound(self) -> f64 {
        let p = self.p;
        let unconstrained = p * 0.5f64.min((1. - p) / (1. + p.min(1. - p)));
        if self.sigma >= 0.5 {
            unconstrained
        } else {
            unconstrained.max(1. - p - self.sigma)
        }
    }
}
#[derive(Debug)]
pub struct Scan {
    pub receipt: Trace,
    pub calls: Vec<usize>,
    pub rounds: usize,
    pub solves: usize,
}
/// Admissible ordered chains of slits with common height endpoints per
/// chain. Chain membership and public response parameters are supplied.
/// A response is queried only if the outward certificate fails.
pub fn scan(
    known: &[Slit],
    choices: &[Slit],
    chains: &[Vec<usize>],
    eps: f64,
    mut query: impl FnMut(usize) -> f64,
) -> Scan {
    assert!(eps > 0.);
    let mut seen = vec![false; choices.len()];
    for chain in chains {
        for &i in chain {
            assert!(!seen[i]);
            seen[i] = true;
        }
        for pair in chain.windows(2) {
            let a = choices[pair[0]];
            let b = choices[pair[1]];
            assert!(
                a.span.lo >= b.span.hi
                    && a.alpha <= b.alpha
                    && a.beta <= b.beta
                    && a.height.lo == b.height.lo
                    && a.height.hi == b.height.hi,
                "unordered pair"
            );
        }
    }
    assert!(seen.iter().all(|&x| x));
    let mut slits = known.to_vec();
    slits.extend_from_slice(choices);
    let mut calls = vec![];
    let mut rounds = 0;
    loop {
        let trace = envelope(&slits);
        if trace.decided(eps) || calls.len() == choices.len() {
            return Scan {
                receipt: trace,
                calls,
                rounds,
                solves: rounds + 1,
            };
        }
        for chain in chains {
            if let Some(&i) = chain.get(rounds) {
                let x = query(i);
                let j = known.len() + i;
                assert!(slits[j].height.contains(x));
                slits[j].height.lo = x;
                slits[j].height.hi = x;
                calls.push(i);
            }
        }
        rounds += 1;
    }
}
