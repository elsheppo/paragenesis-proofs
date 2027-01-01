use causal_matter::create::{
    catalyst::{Preparation, DEN},
    tape::Tape,
    Geometry, Spec,
};
fn prep(n: u32, d: u32, t: u32) -> Preparation {
    Preparation {
        spec: Spec {
            sites: 1 << n,
            geometry: Geometry::Spatial { axes: 3 },
            pulses: 1,
            after: 4,
        },
        dilution: d,
        turns: t,
    }
}
#[test]
fn fixed_point_lattice_monotonicity_and_amplification() {
    for t in [0, 1, 2, 4, 12, 24, 40] {
        for d in [0, 3, 6] {
            let a = prep(12, d, t);
            let mut prev = 0;
            for k in 0..=4096 {
                let n = a.wet_numerator(k);
                assert!(n >= prev && n <= DEN);
                assert!((n + a.wet_numerator(4096 - k)).abs_diff(DEN) <= 1);
                if t <= 1 {
                    // For m=2^12 these ratios fit in 60 bits exactly.
                    let ideal = if t == 0 {
                        k << 48
                    } else {
                        (k * k * (3 * 4096 - 2 * k)) << 24
                    };
                    assert_eq!(n, DEN / 2 - ((DEN / 2) >> d) + (ideal >> d));
                }
                prev = n;
            }
            assert_eq!(a.wet_numerator(2048), DEN / 2);
        }
    }
}
#[test]
fn sensitivity_and_contact_crossover() {
    for log in (12..=40).step_by(2) {
        for d in 0..=log / 2 {
            let mut old = 0;
            for t in 0..=40 {
                let a = prep(log, d, t);
                let m = a.spec.sites;
                let n = a.contacts(4, 7);
                assert!(n >= old && n <= m && n.is_multiple_of(8));
                old = n;
                let root = (m as f64).sqrt();
                let gain = root * 1.5_f64.powi(t as i32) / (1u64 << d) as f64;
                let h = (root / 32.).min(gain);
                let min_k = (m as f64 * (0.5 + 0.2 / h)).ceil() as u64;
                let q = a.wet_numerator(min_k) as f64 / DEN as f64;
                assert!((q - 0.5) * root > 0.19);
                assert!(n == m || (n as f64).sqrt() >= 64. * (2. * gain + 6.));
                assert!(a.numerical_tv(4, 4) < 5e-7);
            }
        }
    }
    assert_eq!(prep(40, 20, 0).contacts(4, 7), 262144);
    assert_eq!(prep(40, 20, 40).contacts(4, 7), 1 << 40);
}
#[test]
fn latent_allocation_exact_and_addressable() {
    let a = prep(12, 5, 10);
    let ma = || Tape::stress(a.mark_plan(4), 612).with_packing();
    let tr = || Tape::stress(a.spec.packed_plan(2), 333).with_packing();
    let mut n = 0;
    let r = a.form(
        7,
        || {
            n += 1;
            n % 3 == 0
        },
        ma(),
        tr(),
    );
    assert_eq!(n, 4096);
    let first: Vec<_> = (0..4096).map(|j| r.mark(j)).collect();
    assert_eq!(first.iter().filter(|&&x| x).count(), 1365);
    for j in (0..4096).rev() {
        assert_eq!(first[j], r.mark(j as u64));
    }
    for b in r.world.history() {
        assert_eq!(b.mass(), 12288);
    }
    let _ = a.rate(1, 2, ma(), tr());
    assert_eq!(n, 4096);
}
#[test]
fn exact_matrix_columns_span_the_hidden_degree() {
    // Exact small m, t=1 and lambda=1/2. Check invertibility after
    // reduction modulo 1,000,000,007 by operating on unnormalized probabilities.
    const P: i64 = 1_000_000_007;
    let power = |x: i64, k: usize| (0..k).fold(1, |a, _| a * x % P);
    for m in 1usize..=32 {
        let mut rows: Vec<Vec<_>> = (0..=m)
            .map(|j| {
                (0..=m)
                    .map(|k| {
                        let k = k as i64;
                        let v = m as i64;
                        let y = v.pow(3) + 2 * k * k * (3 * v - 2 * k);
                        let z = 4 * v.pow(3) - y;
                        power(y, j) * power(z, m - j) % P
                    })
                    .collect()
            })
            .collect();
        for i in 0..=m {
            let j = (i..=m).find(|&j| rows[j][i] != 0).expect("singular law");
            rows.swap(i, j);
            let pivot = rows[i].clone();
            for row in rows.iter_mut().skip(i + 1) {
                let (x, y) = (pivot[i], row[i]);
                for (z, v) in row.iter_mut().zip(&pivot).skip(i) {
                    *z = (*z * x - v * y) % P;
                }
            }
            if i == m {
                assert!(rows[i][i] != 0);
            }
        }
    }
}
