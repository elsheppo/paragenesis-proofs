//! Independent cell-centred finite-volume reference for a uniform slit.
//! See REFERENCE.md for the discrete equations and limits.
use std::f64::consts::{FRAC_PI_2, PI};

/// Unit diffusivity, unit depth. Each flux is integrated across a whole port
/// or both walls. Dirichlet data are 1 on the left and 0 on the right.
#[derive(Clone, Copy, Debug, Default)]
pub struct Reference {
    /// Flux exiting the right port.
    pub g: f64,
    /// Port loss, evaluated without subtracting nearly equal currents.
    pub a: f64,
    /// Concentration at (L/2, 0), averaging the four adjacent cell centres.
    pub center: f64,
    /// Flux entering the left port.
    pub inlet: f64,
    /// Independent sum of the Robin face fluxes.
    pub wall: f64,
    /// Concentration averaged along either reacting wall.
    pub mean_wall: f64,
}

// For the highest modes cos(z) is tiny. Form the complementary angle
// before division to keep the phase residual smooth to machine precision.
fn transverse(m: usize, ny: f64, d: f64) -> (f64, f64) {
    let index = m as f64;
    if index < 0.25 * ny {
        ((index * PI + d) / ny).sin_cos()
    } else {
        let (s, c) = (((0.5 * ny - index) * PI - d) / ny).sin_cos();
        (c, s)
    }
}

// The Robin ghost elimination gives tan(delta) tan(z) = eta, where
// z = (m pi + delta)/ny. Solve on (0,pi/2) without evaluating a tangent
// near its pole. Phase reduction also keeps sin(ny*z) accurate at high m.
fn phase(m: usize, ny: f64, eta: f64) -> f64 {
    let base = m as f64 * PI;
    let (mut low, mut high) = (0.0, FRAC_PI_2);
    let mut d = if m == 0 {
        (eta * ny).sqrt().atan()
    } else {
        (eta / ((base + FRAC_PI_2) / ny).tan()).atan()
    };
    for _ in 0..64 {
        let (sd, cd) = d.sin_cos();
        let (sz, cz) = transverse(m, ny, d);
        let residual = sd * sz - eta * cd * cz;
        let slope = (1.0 + eta / ny) * cd * sz + (eta + 1.0 / ny) * sd * cz;
        let next = d - residual / slope;
        if (next - d).abs() <= 4.0 * f64::EPSILON * d {
            return d;
        }
        if residual > 0.0 {
            high = d;
        } else {
            low = d;
        }
        d = if low < next && next < high {
            next
        } else {
            0.5 * (low + high)
        };
    }
    panic!("unresolved FV mode m={m}, ny={ny}, eta={eta}");
}

/// Solve the discrete five-point balance with n cells across the width.
/// Uses O(n) operations and O(1) storage even for very long, narrow slits.
/// All lengths use the same units. Positive infinity gives reflecting walls.
/// A sealed channel has no fluid domain and should be handled by the caller.
pub fn solve(length: f64, width: f64, ell: f64, n: usize) -> Reference {
    assert!(length.is_finite() && length > 0.0);
    assert!(width.is_finite() && width > 0.0);
    assert!(ell > 0.0 && n >= 2 && n.is_multiple_of(2));
    if ell.is_infinite() {
        return Reference {
            g: width / length,
            inlet: width / length,
            center: 0.5,
            mean_wall: 0.5,
            ..Reference::default()
        };
    }

    let ny = n as f64;
    let nx = ny * (length / width).ceil().max(1.0);
    let dx = length / nx;
    let dy = width / ny;
    let eta = 0.5 * dy / ell;
    let mut out = Reference::default();
    // Only even-parity transverse eigenvectors have nonzero port forcing.
    for m in 0..n / 2 {
        let d = phase(m, ny, eta);
        let z = (m as f64 * PI + d) / ny;
        let (sd, cd) = d.sin_cos();
        let (sz, cz) = transverse(m, ny, d);
        let sum_abs = sd / sz;
        let norm_sq = 0.5 * (ny + sd * cd / (sz * cz));
        let coeff_abs = sum_abs / norm_sq;

        // Exact longitudinal recurrence on the cell centres. Use decaying
        // exponentials so a tiny transmitted flux never comes from a difference
        // of the much larger inlet and wall fluxes.
        let s = (dx / dy) * sz;
        let root = (1.0 + s * s).sqrt();
        let u = 2.0 * nx * s.asinh();
        let e = (-u).exp();
        let den = -(-2.0 * u).exp_m1();
        let tanh_half = -(-u).exp_m1() / (1.0 + e);
        let scale = 2.0 * sz * sum_abs * coeff_abs / root;
        out.g += scale * (2.0 * e / den);
        out.inlet += scale * ((1.0 + e * e) / den);
        out.a += scale * tanh_half;
        let sign = if m % 2 == 0 { 1.0 } else { -1.0 };
        out.center += sign * coeff_abs * cz * (-0.5 * u).exp() / (1.0 + e);

        // Average across the row of cells adjacent to one wall, then use
        // the half-cell normal resistance in series with the Robin reaction.
        let row_mean = coeff_abs * (d - z).cos() * tanh_half / (nx * 2.0 * s * root);
        out.mean_wall += row_mean / (1.0 + eta);
        out.wall += 2.0 * length * row_mean / (ell + 0.5 * dy);
    }
    out
}

/// Three grids n/2, n, 2n. Applying second-order Richardson twice also
/// cancels the h² log(h) term from mixed-boundary corners. Compare with
/// another doubling for unresolved corners or very small transmission.
/// n must be a positive multiple of four.
pub fn refined(length: f64, width: f64, ell: f64, n: usize) -> Reference {
    assert!(n >= 4 && n.is_multiple_of(4));
    let coarse = solve(length, width, ell, n / 2);
    let mid = solve(length, width, ell, n);
    let fine = solve(length, width, ell, 2 * n);
    let extrapolate = |c: f64, m: f64, f: f64| f + (7.0 * (f - m) + (c - m)) / 9.0;
    Reference {
        g: extrapolate(coarse.g, mid.g, fine.g),
        a: extrapolate(coarse.a, mid.a, fine.a),
        inlet: extrapolate(coarse.inlet, mid.inlet, fine.inlet),
        wall: extrapolate(coarse.wall, mid.wall, fine.wall),
        center: extrapolate(coarse.center, mid.center, fine.center),
        mean_wall: extrapolate(coarse.mean_wall, mid.mean_wall, fine.mean_wall),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // Small explicit FV grid for checking the algebraic reduction itself.
    // Sweep local flux balances until convergence. No modes or root solves.
    fn relax(length: f64, width: f64, ell: f64, ny: usize) -> Reference {
        let nx = ny * (length / width).ceil() as usize;
        let dx = length / nx as f64;
        let dy = width / ny as f64;
        let kx = dy / dx;
        let ky = dx / dy;
        let kw = dx / (ell + 0.5 * dy);
        let mut c = vec![0.0; nx * ny];
        let mut converged = false;
        for _ in 0..50_000 {
            let mut change = 0.0_f64;
            for j in 0..ny {
                for i in 0..nx {
                    let p = j * nx + i;
                    let left = if i == 0 {
                        (2.0 * kx, 1.0)
                    } else {
                        (kx, c[p - 1])
                    };
                    let right = if i == nx - 1 {
                        (2.0 * kx, 0.0)
                    } else {
                        (kx, c[p + 1])
                    };
                    let lower = if j == 0 { (kw, 0.0) } else { (ky, c[p - nx]) };
                    let upper = if j == ny - 1 {
                        (kw, 0.0)
                    } else {
                        (ky, c[p + nx])
                    };
                    let (flux, weight) = [left, right, lower, upper]
                        .iter()
                        .fold((0.0, 0.0), |(s, t), &(k, v)| (s + k * v, t + k));
                    let next = flux / weight;
                    change = change.max((c[p] - next).abs());
                    c[p] = next;
                }
            }
            if change < 1e-15 {
                converged = true;
                break;
            }
        }
        assert!(converged);
        let inlet = 2.0 * kx * (0..ny).map(|j| 1.0 - c[j * nx]).sum::<f64>();
        let g = 2.0 * kx * (0..ny).map(|j| c[j * nx + nx - 1]).sum::<f64>();
        let wall = kw * (0..nx).map(|i| c[i] + c[(ny - 1) * nx + i]).sum::<f64>();
        let m = (ny / 2) * nx + nx / 2;
        let center = 0.25 * (c[m] + c[m - 1] + c[m - nx] + c[m - nx - 1]);
        Reference {
            g,
            a: inlet - g,
            inlet,
            center,
            wall,
            mean_wall: wall * ell / (2.0 * length),
        }
    }

    fn differences(a: Reference, b: Reference) -> [f64; 6] {
        [
            a.g - b.g,
            a.a - b.a,
            a.inlet - b.inlet,
            a.wall - b.wall,
            a.center - b.center,
            a.mean_wall - b.mean_wall,
        ]
        .map(f64::abs)
    }

    #[test]
    fn reduction_reproduces_full_discrete_balance() {
        let mut worst = 0.0_f64;
        for (length, width, ell, n) in [
            (30.0, 15.0, 2.0, 10),
            (30.0, 15.0, 15.0, 6),
            (30.0, 15.0, 100.0, 8),
            (13.0, 5.0, 3.0, 6),
            (1.0, 7.0, 5.0, 4),
        ] {
            let r = solve(length, width, ell, n);
            let c = relax(length, width, ell, n);
            for e in differences(r, c) {
                assert!(e < 5e-12, "{r:?} vs {c:?}");
                worst = worst.max(e);
            }
        }
        println!("maximum discrete error {worst:e}");
    }

    #[test]
    fn refinement_and_balance_over_aperture_range() {
        let mut max_error = [0.0_f64; 6];
        let mut imbalance = 0.0_f64;
        for ell in [2.0, 15.0, 100.0] {
            for w in [0.001, 0.01, 0.1, 1.0, 5.0, 9.9, 10.01, 14.99, 15.0] {
                let r = refined(30.0, w, ell, 256);
                let fine = refined(30.0, w, ell, 2048);
                for (m, e) in max_error.iter_mut().zip(differences(r, fine)) {
                    assert!(e < 5e-7, "{r:?} vs {fine:?}");
                    *m = m.max(e);
                }
                for a in [r, fine] {
                    assert!(a.g >= 0.0 && a.inlet >= a.g && a.wall > 0.0);
                    assert!((0.0..=0.5).contains(&a.center) && (0.0..=0.5).contains(&a.mean_wall));
                    assert!((a.wall - a.a).abs() < 1e-12);
                    assert!((a.wall * ell / 60.0 - a.mean_wall).abs() < 1e-12);
                    imbalance = imbalance.max((a.inlet - a.g - a.wall).abs());
                }
            }
        }
        println!("maximum absolute differences [g,a,inlet,wall,center,mean_wall] {max_error:?}");
        println!("maximum imbalance {imbalance:e}");
        assert!(imbalance < 1e-12);
    }

    #[test]
    fn highest_transverse_mode_has_resolved_phase() {
        // A sampled aperture where computing cos(z) near pi/2 caused
        // adjacent floating point phase values to straddle the root.
        let eta = 0.00713390336696744;
        let d = phase(31, 64.0, eta);
        let (s, c) = transverse(31, 64.0, d);
        assert!((d.tan() * s / c - eta).abs() < 1e-16);
    }

    #[test]
    fn length_scaling_and_reflecting_limit() {
        let r = solve(30.0, 15.0, 2.0, 64);
        let scaled = solve(0.030, 0.015, 0.002, 64);
        assert!(differences(r, scaled).iter().all(|&e| e < 1e-12));
        let insulated = solve(30.0, 15.0, f64::INFINITY, 64);
        let nearly = solve(30.0, 15.0, 1e14, 64);
        assert_eq!(
            (insulated.g, insulated.a, insulated.center),
            (0.5, 0.0, 0.5)
        );
        assert!(differences(insulated, nearly).iter().all(|&e| e < 1e-12));
    }
}
