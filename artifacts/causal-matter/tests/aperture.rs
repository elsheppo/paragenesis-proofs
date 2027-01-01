//! Independent direct two-bank balances and explicit remaining heights.
use causal_matter::{
    aperture::{envelope, observe, required, Slit, Trace, MAIN, STEPS},
    certificate::Range,
};

fn point(x: f64) -> Range {
    Range { lo: x, hi: x }
}
fn actual(main: f64, h: &[f64], index: usize) -> Slit {
    if index == 0 {
        Slit::main(main)
    } else {
        Slit::branch(index, h[index - 1])
    }
}
fn direct(inputs: &[(f64, f64, f64, f64)], p: &Trace) -> (usize, f64, Vec<usize>) {
    let mut height: Vec<_> = inputs.iter().map(|x| x.1).collect();
    let (mut a, mut b, mut precursor) = (1., 0.125, 0.25);
    let (mut da, mut db, mut mineral) = (0., 0., 0.);
    let mut hits = vec![0; inputs.len()];
    let mut cut = STEPS + 1;
    for t in 1..=STEPS {
        let g: f64 = inputs.iter().zip(&height).map(|(c, h)| c.0 * h).sum();
        let enclosure = p.conductance[t - 1];
        assert!(g >= enclosure.lo - 2e-13 && g <= enclosure.hi + 2e-13);
        let l = 1.25 + g;
        precursor /= 1.125;
        let ca = a + precursor / 8.;
        let cb = b + precursor / 8.;
        a = (l * ca + g * cb) / (l * l - g * g);
        b = (g * ca + l * cb) / (l * l - g * g);
        let ma = a / 4.;
        let mb = b / 4.;
        da += ma;
        db += mb;
        for (i, &(w, _, alpha, beta)) in inputs.iter().enumerate() {
            let before = height[i];
            height[i] = (before - alpha * ma - beta * mb).max(0.);
            mineral += w * (before - height[i]);
            if before > 0. && height[i] == 0. {
                hits[i] = t;
            }
        }
        if height.iter().all(|&h| h == 0.) {
            cut = cut.min(t);
        }
        assert!(
            mineral <= da + db + 1e-11 && (a + b + 2. * precursor + da + db - 1.625).abs() < 1e-11
        );
        assert!(
            p.mass[t].contains(db),
            "tick={t} B={db:?} box={:?}",
            p.mass[t]
        );
    }
    assert!(p.cut[0] <= cut && cut <= p.cut[1]);
    (cut, db, hits)
}

#[test]
fn all_small_geometry_worlds_with_free_growth() {
    for &main in &MAIN {
        let mut heights = vec![0.; 10];
        let p = observe(10, 1., |i| {
            assert_eq!(i, 0);
            main
        })
        .unwrap();
        assert_eq!(p.queries, 1);
        let mut min = f64::INFINITY;
        let mut first = 0.;
        let mut max = 0f64;
        let mut patterns = std::collections::HashSet::new();
        for mask in 0..1024 {
            for (i, x) in heights.iter_mut().enumerate() {
                *x = if mask >> i & 1 == 0 { 0. } else { 0.25 };
            }
            let inputs: Vec<_> = (0..=10)
                .map(|j| {
                    let s = actual(main, &heights, j);
                    (
                        if j == 0 { 0.5 } else { 0.25 / (j * j) as f64 },
                        s.height.lo,
                        s.alpha,
                        s.beta,
                    )
                })
                .collect();
            let (_, value, hits) = direct(&inputs, &p.trace);
            patterns.insert(hits);
            min = min.min(value);
            max = max.max(value);
            if mask == 0 {
                first = value;
            }
            if mask == 1023 {
                assert_eq!(value, max);
            }
        }
        assert_eq!(first, min);
        assert_eq!(patterns.len(), 1024);
        assert!(max > min + 1e-3);
        eprintln!(
            "main {main} distinct={} final B [{min},{max}]",
            patterns.len()
        );
    }
}

#[test]
fn disappearing_microchannels_encode_or() {
    for n in [1usize, 4, 32, 1024, 16384] {
        let g = 1. / 16. + 1. / (128. * (n * n) as f64);
        let s = (1.125 + 0.25 * 0.25 / 1.125) / 1.25;
        let d = 0.875 / (1.25 + 2. * g);
        let beta = (0.125 - 0.5625 * (s + d) / 8.) / ((s - d) / 8.);
        assert!(beta > 0. && beta < 0.5625);
        let mut main = Slit::main(0.125);
        main.alpha = 0.5625;
        main.beta = beta;
        let mut slits = vec![main];
        slits.extend((1..=n).map(|i| Slit::branch(i, 0.)));
        let absent = envelope(&slits);
        assert_eq!(absent.cut, [1, 1]);
        slits[n].height.hi = 1. / 16.;
        assert_eq!(envelope(&slits).cut, [1, 2]);
        slits[n].height.lo = 1. / 16.;
        let present = envelope(&slits);
        assert_eq!(present.cut, [2, 2]);
        eprintln!(
            "N={n}, decisive singleton conductance {:.3e}, B displacement {:.3e}",
            1. / (64. * (n * n) as f64),
            present.mass[1].mid() - absent.mass[1].mid()
        );
    }
}

#[test]
fn continuous_rough_prisms_and_lipschitz_ledger() {
    let mut v = vec![
        Slit::main(MAIN[1]),
        Slit::branch(1, 0.22),
        Slit::branch(2, 0.24),
    ];
    for x in &mut v {
        x.height.hi += 0.01;
    }
    let p = envelope(&v);
    let l: f64 = v.iter().map(|s| s.span.hi * (s.alpha - s.beta)).sum();
    let u: f64 = v.iter().map(|s| s.span.hi * s.height.width()).sum();
    assert!(p.width() <= u * ((l * 3.5).exp() - 1.) / l);
    // Parallel extruded strips with a non-flat floor. Each strip has its
    // own clearance. Both banks still react to the complete shared field.
    for n in [3, 29, 137] {
        let mut inputs = vec![];
        for s in &v {
            for j in 0..n {
                let f = (j as f64 * 2.713).sin() * 0.005 + 0.005;
                inputs.push((s.span.mid() / n as f64, s.height.lo + f, s.alpha, s.beta));
            }
        }
        direct(&inputs, &p);
    }
}

#[test]
fn oracle_cannot_peek_and_floating_point_ties_are_reported() {
    let mut calls = vec![];
    let n = 1 << 40;
    let p = observe(n, 1e-4, |i| {
        assert!(i < 1024);
        calls.push(i);
        if i == 0 {
            MAIN[0]
        } else {
            0.12
        }
    })
    .unwrap();
    assert_eq!(calls, (0..p.queries).collect::<Vec<_>>());
    assert!(required(n, 1e-4) <= p.queries && p.queries < 1024);
    assert!(observe(5, 1e-30, |i| if i == 0 { MAIN[1] } else { 0.2 }).is_err());
    let mut slit = Slit::main(0.2);
    slit.height = point(0.);
    let known = Slit::main(MAIN[1]);
    assert_eq!(envelope(&[slit, known]).cut, [11, 11]);
}
