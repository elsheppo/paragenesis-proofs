//! Independent infinite-tube moments versus positive and rounded machines.
//! The high-order entries are ratios from recurrences, never small
//! differences of nearly equal floating-point fluxes.
use causal_matter::network::exchange::residence::history::{Chain, Channel::*, Measure::*};
fn spectrum() {
    println!("channel\tsigma\tj\tlog2_scale\tlog2_norm\tratio_to_asymptote\tbox_term_ratio\tpad_change\tlog2_capacity_tail\tnaive_tail_lower_bound");
    for ch in [Common, Differential] {
        for sigma in [1. / 1024., 1. / 8., 1.] {
            let a = Chain::new(ch, sigma, Flux, 97, 12);
            let b = Chain::new(ch, sigma, Flux, 97, 108);
            let c = Chain::new(ch, sigma, Capacity, 97, 36);
            for j in [0usize, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96] {
                let norm = b.log_norm(j);
                let scale = ch.log_scale(sigma, j);
                let diff = (norm - a.log_norm(j)).abs();
                let ratio = (norm - scale).exp2() * ch.determinant(sigma).powi(2);
                let box_ratio = (b.log_box_scale(j) - scale).exp2() * ch.determinant(2. * sigma);
                let err = c.log_residual(j);
                // First omitted mode alone, one pulse and first return.
                let freq = (2 * j + if ch == Common { 1 } else { 2 }) as f64 * std::f64::consts::PI;
                let r = sigma / (sigma + freq * freq);
                let naive = 4. * r * (1. - r);
                println!("{ch:?}\t{sigma}\t{j}\t{scale:.9}\t{norm:.9}\t{ratio:.10}\t{box_ratio:.10}\t{diff:.3e}\t{err:.9}\t{naive:.6e}");
                assert!(diff < 1e-8);
                assert!((0.8..1.3).contains(&ratio));
                assert!(err < scale + 1.);
                if j > 20 {
                    assert!((ratio - 1.).abs() < 0.0001);
                    assert!((box_ratio - 1.).abs() < 0.0001)
                }
            }
        }
    }
}
// Equal-boundary response. Current term and lag one from differentiation.
// Deeper lags via positive odd sine sums. No Legendre or Jacobi calls.
fn independent(s: f64) -> (f64, [f64; 20]) {
    let t = s.sqrt();
    let u = t * (0.5 * t).tanh();
    let mut a = [0.; 20];
    a[0] = 0.5 * u + s / (4. * (0.5 * t).cosh().powi(2));
    for j in (0..65536).rev() {
        let r = s / (s + (std::f64::consts::PI * (2 * j + 1) as f64).powi(2));
        let mut v = 4. * r * (1. - r);
        for m in &mut a[1..] {
            v *= r;
            *m += v;
        }
    }
    (u, a)
}
fn rolling() {
    println!("sigma\tL\tsteps\tbits\tactive\tmax_code_error\tmax_one_real_error\tmax_two_real_error\tmax_three_real_error\tmax_four_real_error\tmax_mass_drift");
    for s in [1. / 1024., 1. / 8., 1.] {
        let (u, h) = independent(s);
        assert!((u - h.iter().sum::<f64>()).abs() < 2e-15);
        for l in [8, 16, 24, 32, 40, 44] {
            let eps = 2f64.powi(-l);
            let mut machines =
                [1, 2, 3, 4].map(|j| Chain::new(Common, s, Capacity, j, 20).stream());
            let mut coder = Chain::new(Common, s, Flux, 12, 20).quantized(eps);
            let mut history = [0.; 20];
            let mut balance = [0.; 4];
            let mut drift: f64 = 0.;
            let mut error = [0f64; 4];
            let mut coding: f64 = 0.;
            let mut state = 13u64;
            let steps = 32768;
            for t in 0..steps {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                let x = match t / 512 % 5 {
                    0 => f64::from(t % 2 == 0),
                    1 => 1.,
                    2 => 0.,
                    3 => f64::from(state >> 63 != 0),
                    _ => (state >> 11) as f64 / (1u64 << 53) as f64,
                };
                let returned = h.iter().zip(history).map(|(u, v)| u * v).sum::<f64>();
                let y = coder.advance(x);
                coding = coding.max((returned - y).abs());
                let old = (steps - t) as f64 / steps as f64;
                let new = (steps - t - 1) as f64 / steps as f64;
                for (j, machine) in machines.iter_mut().enumerate() {
                    let [port, live, buried] = machine.advance(x, new);
                    drift = drift.max((live + buried - balance[j] - 2. * port).abs());
                    assert!(live >= -1e-13 && buried >= -1e-13 && live <= new * s + 1e-13);
                    balance[j] = live + buried;
                    error[j] = error[j].max((old * (u * x - returned) - port).abs());
                }
                history.rotate_right(1);
                history[0] = x;
            }
            println!("{s}\t{l}\t{steps}\t{}\t{}\t{coding:.6e}\t{:.6e}\t{:.6e}\t{:.6e}\t{:.6e}\t{drift:.3e}",coder.bits,coder.dimensions(),error[0],error[1],error[2],error[3]);
            assert!(drift < 2e-14 && coding < eps);
            assert!(error[3] < 1e-14);
        }
    }
}
#[allow(dead_code)]
fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("spectrum") => spectrum(),
        Some("rolling") => rolling(),
        _ => panic!("spectrum | rolling"),
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn high_orders() {
        spectrum()
    }
    #[test]
    fn streams() {
        rolling()
    }
}
