//! The point comparator retains all mixed volumes and both wall unknowns.
//! No series, adjoints or Schur complement are used here.
use causal_matter::network::{
    exchange::residence::{curvature::*, Reset},
    Tip,
};
fn direct(n: usize, x: &[f64], sites: &[Site]) -> [f64; 2] {
    let a0 = 17f64 / 8.;
    let a = a0 / a0.tanh();
    let b = a0 / a0.sinh();
    let q = a - 2.;
    let j = b * b - q * q;
    let e = 4. + j / 16.;
    let w = (4. * q - j - q * j / 16.) / b;
    let m = x.len();
    let mut rhs = vec![2.; 3 + 2 * m];
    rhs[3..3 + m].fill(e);
    rhs[3 + m..].fill(w);
    let mut h: Vec<_> = x.iter().map(|v| 0.5 + v * 0.5).collect();
    let mut result = [0.; 2];
    for (t, value) in result.iter_mut().enumerate() {
        let mut diag = vec![4.; rhs.len()];
        let mut links = vec![];
        for (i, &height) in h.iter().enumerate() {
            let r = i + 3;
            let z = i / n / n % n;
            let y = i / n % n;
            let xx = i % n;
            diag[r] += q * height;
            diag[r + m] += q * height;
            links.push((r, r + m, b * height));
            for (coord, stride) in [(z, n * n), (y, n), (xx, 1)] {
                if coord + 1 < n {
                    diag[r] += 0.125;
                    diag[r + stride] += 0.125;
                    links.push((r, r + stride, 0.125));
                }
            }
        }
        for l in 0..2 {
            links.push((0, l + 1, 1.));
            let f = 3 + l * n.pow(3);
            links.push((l + 1, f, 1.));
            diag[f] += 1.125;
        }
        links.push((3, 3 + m / 2, 0.125));
        let mut c = vec![0.; rhs.len()];
        for _ in 0..96 {
            let mut v = rhs.clone();
            for &(i, j, u) in &links {
                v[i] += u * c[j];
                v[j] += u * c[i];
            }
            for (r, p) in v.iter_mut().zip(&diag) {
                *r /= p;
            }
            c = v;
        }
        *value = c[0];
        if t > 0 {
            break;
        }
        for (v, u) in rhs.iter_mut().zip(&c) {
            *v = u + 2. / 81.;
        }
        let near = (a - b * b) / 2.;
        let far = (a - 1.) * b / 2.;
        for (i, p) in sites.iter().enumerate() {
            let r = 3 + i;
            h[i] = p.height;
            if p.reset != Reset::Keep {
                rhs[r + m] = 2. / 81.;
            }
            if p.reset != Reset::Both {
                rhs[r] += h[i] * (near * c[r] + far * c[r + m]);
                rhs[r + m] += h[i] * (near * c[r + m] + far * c[r]);
            }
        }
    }
    result
}
fn disordered(i: usize, shift: usize) -> Site {
    Site {
        height: ((i + shift) % 5) as f64 / 16.,
        reset: [Reset::Keep, Reset::Satellite, Reset::Both][(7 * i + shift) % 3],
    }
}
fn index(n: usize, [a, i, j, k]: Tip) -> usize {
    i + n * (j + n * (k + n * a))
}
#[test]
fn gradients_and_global_remainders() {
    let n = 2;
    let mut neg = [0; 2];
    for seed in 0..40 {
        let mut x = [0.; 16];
        let mut alt = x;
        let sites: Vec<_> = (0..16).map(|j| disordered(j, seed)).collect();
        for i in 0..16 {
            x[i] = if (i + seed) % 3 == 0 {
                0.
            } else {
                ((7 * i + 17 * seed) % 31) as f64 / 32.
            };
            alt[i] = ((13 * i + 29 * seed) % 23) as f64 / 22.;
        }
        let a = at(n, &x, &sites);
        let base = direct(n, &x, &sites);
        let other = direct(n, &alt, &sites);
        for (s, v) in [a.first, a.second].into_iter().zip(base) {
            assert!((s.mid() - v).abs() < 1e-13)
        }
        for t in 0..2 {
            let mut tangent = 0.;
            let mut curvature = 0.;
            for (i, z) in a.jet.iter().enumerate() {
                let mut shifted = x;
                let d = 0.0001;
                shifted[i] += d;
                let right = direct(n, &shifted, &sites)[t];
                // Smooth algebraic continuation for the derivative only.
                shifted[i] -= 2. * d;
                let left = direct(n, &shifted, &sites)[t];
                let slope = [z.first, z.second][t];
                let (l, u) = slope.signed();
                let g = (l + u) / 2.;
                assert!((g - (right - left) / (2. * d)).abs() < 1e-10);
                neg[t] += usize::from(u < 0.);
                tangent += (alt[i] - x[i]) * g;
                let weight = [z.k_first, z.response][t].mid();
                curvature += 0.25 * weight * (alt[i] - x[i]).powi(2);
            }
            let ratio = (other[t] - base[t] - tangent) / curvature;
            assert!((0.041..0.070).contains(&ratio), "{ratio}");
        }
    }
    assert!(neg[0] > 0 && neg[1] > 0);
}
#[test]
fn joint_cylinders() {
    for n in [1usize, 2, 3] {
        let m = 2 * n.pow(3);
        for seed in 0..15 {
            let x: Vec<_> = (0..m)
                .map(|i| match seed {
                    0 => 0.,
                    1 => 1.,
                    _ => ((17 * i + 53 * seed) % 64) as f64 / 64.,
                })
                .collect();
            let sites: Vec<_> = (0..m).map(|j| disordered(j, seed)).collect();
            for late in [false, true] {
                let mut widths = vec![0usize; m];
                let mut word = vec![0usize; m];
                let eps = 2f64.powi(-30);
                let y = acquire(
                    n,
                    late,
                    eps,
                    |p| sites[index(n, p)],
                    |p, d| {
                        let j = index(n, p);
                        assert_eq!(d, widths[j] + 1);
                        let bit = x[j] == 1. || (x[j] * (1usize << d) as f64) as usize % 2 == 1;
                        word[j] = 2 * word[j] + usize::from(bit);
                        widths[j] = d;
                        bit
                    },
                );
                assert_eq!(widths.iter().sum::<usize>(), y.bits);
                let r = y.values.unwrap();
                for corner in 0..=4 {
                    let mut alt = x.clone();
                    if corner > 0 {
                        for i in 0..m {
                            let b = match corner {
                                1 => 0,
                                2 => 1,
                                3 => i % 2,
                                _ => 1 - i % 2,
                            };
                            alt[i] = (word[i] + b) as f64 / (1usize << widths[i]) as f64;
                        }
                    }
                    let u = direct(n, &alt, &sites);
                    for t in 0..=usize::from(late) {
                        assert!(
                            r[t].width() <= eps
                                && r[t].lo <= u[t] + 1e-13
                                && r[t].hi >= u[t] - 1e-13
                        );
                    }
                }
            }
        }
    }
}
#[test]
fn finite_reader_reports_precision_floor() {
    let p = acquire(1, true, 1e-24, |_| disordered(0, 0), |_, _| false);
    assert!(p.values.is_err() && p.bits <= 96);
}
