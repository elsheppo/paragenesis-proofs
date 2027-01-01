//! Pressure and finite-k diagnostics. The last columns freeze idealized
//! digital prices and a Poisson count. They are not finite optimal risks.
use causal_matter::branching::{live_price, Kernel, GAMMA};
use causal_matter::certificate::Range;
use std::time::Instant;

fn relative(k: &Kernel, a: Range, t: f64) -> Range {
    // Expand in one direction with both the signed shift and the full
    // endpoint error. This cancels the common pressure before bounding.
    let l = 21. / 64.;
    let (mut slope_error, mut curvature) = (0., 0.);
    for e in &k.error {
        let d = t.abs() / k.k() as f64 + e.hi;
        assert!(d < l);
        slope_error += e.hi / l;
        curvature += (d / (l - d)).powi(2);
    }
    let (u, v) = (-a.lo * t, -a.hi * t);
    Range {
        lo: (u.min(v) - slope_error - 0.5 * curvature).exp(),
        hi: (u.max(v) + slope_error).exp(),
    }
}
fn diff(positive: Range, negative: Range) -> (f64, f64) {
    (
        (-positive.hi).exp() - (-negative.lo).exp(),
        (-positive.lo).exp() - (-negative.hi).exp(),
    )
}
fn main() {
    println!("k\tp_lo\tp_hi\ta_lo\ta_hi\tp_subset_or_zero\ta_subset_or_zero\twidth_p_over_p\terror_l1\tC_frozen_lo\tC_frozen_hi\tA_frozen_lo\tA_frozen_hi\tus");
    for k in (2..=12).chain([16, 32, 64, 128, 256, 512]) {
        let now = Instant::now();
        let matrix = Kernel::new(k);
        let tilted = matrix.tilt(0., 0);
        let us = now.elapsed().as_micros();
        let (p, a) = (tilted.p, tilted.slope);
        let (p_ref, a_ref) = if k <= 12 {
            let exact = matrix.pressure(0., 0);
            assert!(p.contains(exact.p.mid()) && a.contains(exact.slope.mid()));
            (exact.p.mid(), exact.slope.mid())
        } else {
            (0., 0.)
        };
        let error = matrix.error.iter().map(|e| e.hi).sum::<f64>();
        let h = 0.21262302586768;
        let (cl, ch) = diff(
            relative(&matrix, a, GAMMA * h),
            relative(&matrix, a, -2. * GAMMA * h),
        );
        let mut low = 0.;
        let mut high = 0.;
        let steps = 8192;
        // Use right endpoints for lower integrals and left endpoints for upper.
        for t in 0..=steps {
            let s = t as f64 / steps as f64;
            let v = relative(&matrix, a, GAMMA * live_price(-2. * s));
            if t > 0 {
                low += v.lo;
            }
            if t < steps {
                high += v.hi;
            }
        }
        let (al, ah) = diff(
            Range {
                lo: low / steps as f64,
                hi: high / steps as f64,
            },
            relative(&matrix, a, -2. * GAMMA),
        );
        println!("{k}\t{:.16e}\t{:.16e}\t{:.12}\t{:.12}\t{p_ref:.12e}\t{a_ref:.12}\t{:.9}\t{error:.9}\t{cl:.9}\t{ch:.9}\t{al:.9}\t{ah:.9}\t{us}",p.lo,p.hi,a.lo,a.hi,p.width()/p.lo);
    }
}
