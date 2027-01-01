use causal_matter::{
    bridge,
    history::{Accuracy, Engine},
    model::Case,
    section::{Mix, Section, FLUID},
};
use rayon::prelude::*;
use sha2::{Digest, Sha256};
fn discrepancy(a: Mix, b: Mix) -> f64 {
    for m in [a, b] {
        assert!(m.iter().all(|&v| v >= -1e-11 && v.is_finite()));
        assert!((m.iter().sum::<f64>() - 1.).abs() < 1e-10, "{m:?}");
    }
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs())
        .fold(0., f64::max)
}
#[test]
fn observer_order() {
    let case = Case {
        counts: [31, 65],
        ..Case::default()
    };
    let engine = Engine::new(case, Accuracy::default());
    let n = 4096;
    let read = |t: &causal_matter::history::Tape, i: usize| {
        let f = i % 2;
        let time = t.summary.end * ((311 * i) % 997) as f64 / 960.;
        let s = Section::new(&engine, t, f, time);
        let y = ((i * 23) % 811) as f64 / 50. - 8.;
        let z = ((i * 31) % 823) as f64 / 823.;
        let point = s.matter([5., y, z]);
        let scale = 10f64.powf(-(((i * 421) % 947) as f64) / 158.);
        let axial = s.pixel(5., [y, y + scale * 15.], [z, z + scale]);
        let oblique = s.oblique([i as f64 % 28., y, z], [1., 1.5, 0.01], [-0.1, 0.2, 0.04]);
        let mut digest = Sha256::new();
        digest.update([point as u8]);
        for v in axial.into_iter().chain(oblique) {
            digest.update(v.to_le_bytes())
        }
        for v in t.summary.bands {
            digest.update(v.to_le_bytes())
        }
        digest.finalize()
    };
    for seed in [17, 1121, 88771] {
        let t = engine.grow(seed);
        let data = serde_json::to_vec(&t).unwrap();
        let a: Vec<_> = (0..n).map(|i| read(&t, i)).collect();
        let saved = engine.restore(&data).unwrap();
        for i in (0..n).rev() {
            assert_eq!(a[i], read(&saved, i));
        }
        for workers in [1, 3, 9] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(workers)
                .build()
                .unwrap();
            pool.install(|| {
                (0..n).into_par_iter().for_each(|j| {
                    let i = j * 229 % n;
                    assert_eq!(a[i], read(&saved, i));
                })
            });
        }
        assert_eq!(data, serde_json::to_vec(&saved).unwrap());
        let mut d = Sha256::new();
        for item in a {
            d.update(item)
        }
        eprintln!("seed={seed} {} bytes digest={:x}", data.len(), d.finalize());
    }
}
#[test]
fn exact_spatial_budgets_and_zoom_subdivision() {
    let mut worst = 0f64;
    for counts in [[3, 7], [16, 32], [65535, 65536]] {
        let c = Case {
            counts,
            ..Case::default()
        };
        let e = Engine::new(c, Accuracy::default());
        let tape = e.grow(283762);
        for t in [0., 50., 100., 250., 450., 650., 1075., 1300.] {
            let mut mineral = 0.;
            for f in [0, 1] {
                let s = Section::new(&e, &tape, f, t);
                let whole = s.pixel(1., [-7.5, 7.5], [0., 1.]);
                mineral += c.depths[f] * c.lengths[f] * c.gap * (1. - whole[FLUID]);
                for j in 0..32 {
                    let dz = 2_f64.powf(-(j as f64) * 0.5);
                    let dy = 12. * dz;
                    let y = 0.423 * j as f64 - 7.;
                    let z = 0.029 * j as f64;
                    let p = s.pixel(1., [y, y + dy], [z, z + dz]);
                    let mut avg = [0.; 6];
                    for i in 0..4 {
                        let a = y + (i / 2) as f64 * dy / 2.;
                        let b = z + (i % 2) as f64 * dz / 2.;
                        let q = s.pixel(1., [a, a + dy / 2.], [b, b + dz / 2.]);
                        for h in 0..6 {
                            avg[h] += q[h] * 0.25
                        }
                    }
                    worst = worst.max(discrepancy(p, avg));
                    if counts[0] < 100 {
                        let clipped = s.oblique([1., y, z], [0., dy, 0.], [0., 0., dz]);
                        worst = worst.max(discrepancy(p, clipped));
                    }
                }
            }
            assert!((mineral - e.frame(&tape, t).point.wall).abs() < 1e-9);
        }
    }
    eprintln!("maximum coverage difference {worst:e}");
    assert!(worst < 1e-10);
}
#[test]
fn oblique_cut_agrees_with_point_integral() {
    let c = Case {
        counts: [5, 8],
        ..Case::default()
    };
    let e = Engine::new(c, Accuracy::default());
    let tape = e.grow(57);
    let mut worst = 0_f64;
    for time in [0., 330., 580., 1290.] {
        let s = Section::new(&e, &tape, 0, time);
        let p = [-3., -10., -0.3];
        let u = [32., 2., 1.3];
        let v = [3., 19., 0.2];
        let exact = s.oblique(p, u, v);
        let mut approx = [0.; 6];
        let n = 1024;
        for i in 0..n {
            for j in 0..n {
                let q = std::array::from_fn(|h| {
                    p[h] + (u[h] * (i as f64 + 0.5) + v[h] * (j as f64 + 0.5)) / n as f64
                });
                approx[s.matter(q)] += 1. / (n * n) as f64;
            }
        }
        worst = worst.max(discrepancy(approx, exact));
    }
    eprintln!("oblique max discrepancy {worst:e}");
    assert!(worst < 0.0005);
}
#[test]
fn prefix_matches_every_explicit_leaf() {
    for n in [1, 2, 3, 17, 256, 65535, 65536] {
        let k = bridge::birth(91, 0, n);
        let mut sum = 0;
        for j in 0..n {
            sum += usize::from(bridge::fast(91, 0, n, k, j));
            assert_eq!(sum, bridge::prefix(91, 0, n, k, j + 1))
        }
    }
}

#[test]
fn bulk_and_random_access_agree() {
    for n in [0, 1, 2, 3, 19, 65, 256, 4095, 65535, 65536] {
        let k = bridge::birth(23471, 0, n);
        let bulk = bridge::reveal(23471, 0, n, k);
        assert_eq!(bulk.iter().filter(|&&f| f).count(), k);
        for (j, &expected) in bulk.iter().enumerate() {
            assert_eq!(bridge::fast(23471, 0, n, k, j), expected);
        }
    }
}

#[test]
fn coplanar_cut_has_one_owner() {
    for n in [22, 73] {
        let c = Case {
            counts: [n, 0],
            ..Case::default()
        };
        let e = Engine::new(c, Accuracy::default());
        let t = e.grow(1009);
        let mut switches = 0;
        for time in [0., 600., 1300.] {
            let s = Section::new(&e, &t, 0, time);
            for j in 1..n {
                let z = j as f64 / n as f64;
                let expected = s.matter([1., 0., z.next_up()]);
                if expected != s.matter([1., 0., z.next_down()]) {
                    switches += 1;
                }
                let cut = s.oblique([1., 0., z], [1., 0., 0.], [0., 1e-8, 0.]);
                assert_eq!(cut[expected], 1., "{n} {j} {time} {cut:?}");
                assert_eq!(s.matter([1., 0., z]), expected);
            }
        }
        assert!(switches > 0);
    }
}
#[test]
fn one_ulp_footprints_have_unit_coverage() {
    let c = Case {
        counts: [22, 0],
        ..Case::default()
    };
    let e = Engine::new(c, Accuracy::default());
    let t = e.grow(1009);
    let s = Section::new(&e, &t, 0, 0.);
    for z in [0.7_f64, 0.99, 0.12, 0.5, 15. / 22.] {
        assert_eq!(s.pixel(1., [0., 1.], [z, z.next_up()])[FLUID], 1.);
    }
}
