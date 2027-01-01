use super::*;
use crate::reference::refined;
use rayon::ThreadPoolBuilder;

const W: f64 = 0.015;
const N: usize = 16384;

fn check(e: Estimate, exact: f64, numerical_bias: f64) {
    // Statistical smoke test, allowing for simultaneous comparisons.
    assert!(e.stderr.is_finite() && e.stderr > 0.);
    assert!(
        (e.mean - exact).abs() <= 5.5 * e.stderr + numerical_bias,
        "{e:?}, exact {exact}"
    );
}

#[test]
fn reactive_slit_modes() {
    for dim in [Dimension::D2, Dimension::D3] {
        for (i, da) in [0.01, 0.1, 1., 10., 100.].into_iter().enumerate() {
            let s = Slit::new(6. * W, W, W / da, dim);
            for y in [0., 0.5 * W] {
                let p = [0.75 * W, y, 0.];
                let bias = s.mode_bias_bound(0);
                assert!(bias < 2e-5);
                check(
                    s.probe_mode(p, 0, N, 7519 + i as u64),
                    s.exact_mode(p, 0),
                    bias,
                );
            }
        }
    }
}

#[test]
fn nonconstant_depth_mode_reflects() {
    let depth = 1.2 * W;
    let s = Slit::new(4.0 * W, W, W, Dimension::D3).with_depth_mm(depth);
    for frac in [0., 0.23, 0.85, 1., 1.21] {
        let p = [0.3 * W, 0.3 * W, frac * depth];
        check(
            s.probe_mode(p, 1, N, 852),
            s.exact_mode(p, 1),
            s.mode_bias_bound(1),
        );
    }
}

#[test]
fn admissible_star_reflectance() {
    for dim in [Dimension::D2, Dimension::D3] {
        let s = Slit::new(4. * W, W, W, dim);
        for i in -10..=10 {
            let d = 0.25;
            let ell = d * 10f64.powi(i);
            let radius = s.radius(d, ell) * (1.0 - 64.0 * f64::EPSILON);
            for j in 0..=100 {
                let r = d + (radius - d) * (j as f64 / 100.);
                let rho = s.reflectance(r, radius, d / r, ell);
                assert!(
                    (0.0..=1.0).contains(&rho),
                    "{dim:?} ell={ell} r={r} rho={rho}"
                );
            }
        }
    }
}

#[test]
fn geometry_and_port_data_are_independent() {
    for dim in [Dimension::D2, Dimension::D3] {
        let s = Slit::new(4. * W, W, W, dim);
        let c = [W, 0., 0.];
        let cache = HarmonicCache::build(s, c, N, 1001);
        let q = [1.08 * W, 0.05 * W, 0.06 * W];
        for (i, (left, right)) in [(1., 0.), (0., 1.), (0.2, 0.6)].into_iter().enumerate() {
            let e = cache.evaluate(&s, q, left, right).unwrap();
            let direct = s.probe(q, left, right, N, 1002 + i as u64);
            assert!(
                (e.mean - direct.mean).abs()
                    <= 5.5 * e.stderr.hypot(direct.stderr) + e.truncation_bound
            );
            assert!(e.truncation_bound < 1.01e-4);
        }
        for changed in [
            s.with_width_mm(0.9 * W),
            s.with_depth_mm(2. * W),
            Slit::new(4. * W, W, W * 2., dim),
            s.with_tolerances(1e-4, 1e-8),
        ] {
            assert!(matches!(
                cache.evaluate(&changed, c, 1., 0.),
                Err(CacheMiss::GeometryChanged)
            ));
        }
        assert!(matches!(
            cache.evaluate(&s, [W, 0.14 * W, 0.], 1., 0.),
            Err(CacheMiss::OutsidePatch)
        ));
    }
}

#[test]
fn shrinking_aperture_vs_independent_finite_volumes() {
    let len = 2. * W;
    for dim in [Dimension::D2, Dimension::D3] {
        let s = Slit::new(len, W, W, dim);
        let mut prior = 1.0;
        for (i, w) in [W, 0.5 * W, 0.25 * W, 0.125 * W].into_iter().enumerate() {
            let current = s.with_width_mm(w);
            let fv = refined(len, w, W, 512);
            let e = current.probe([len / 2., 0., 0.], 1., 0., N, 5427 + i as u64);
            check(e, fv.center, 0.);
            assert!(e.mean < prior);
            prior = e.mean;
            check(
                current.mean_wall(1., 0., N, 2985 + i as u64),
                fv.mean_wall,
                0.,
            );
        }
    }
}

#[test]
fn deterministic_schedule_and_terminal_ports() {
    let s = Slit::new(W * 2., W, W, Dimension::D3);
    let run = |workers| {
        ThreadPoolBuilder::new()
            .num_threads(workers)
            .build()
            .unwrap()
            .install(|| {
                let p = [W, 0., 0.];
                let a = s.probe(p, 1., 0., 4113, 721);
                let b = HarmonicCache::build(s, p, 4096, 344)
                    .evaluate(&s, p, 1., 0.)
                    .unwrap();
                [a.mean, a.stderr, b.mean, b.stderr]
            })
    };
    assert_eq!(run(1), run(3));
    for (x, exact) in [(0., 2.), (W * 2., -1.)] {
        let e = s.probe([x, 0., 0.], 2., -1., 32, 9);
        assert_eq!(e.mean, exact);
        assert_eq!(e.stderr, 0.);
        assert!(e.bounded95()[0] < exact);
    }
}
