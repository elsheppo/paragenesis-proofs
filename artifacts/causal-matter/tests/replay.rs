use causal_matter::{
    history::{Accuracy, Engine},
    model::Case,
};
#[test]
fn sealing_is_exact_even_one_float_before_contact() {
    let e = Engine::new(Case::default(), Accuracy::default());
    let t = e.conditioned([4, 4]);
    for (i, time) in t.summary.seals.into_iter().enumerate() {
        let at = e.frame(&t, time);
        let before = e.frame(&t, time.next_down());
        eprintln!(
            "seal {i} w={:e} before={:e}",
            at.widths[i], before.widths[i]
        );
        assert_eq!(at.widths[i], 0.);
        assert!(before.widths[i] > 0.);
    }
}
#[test]
fn read_a_conditional_tape() {
    let e = Engine::new(Case::default(), Accuracy::default());
    let t = e.conditioned([0, 8]);
    assert_eq!(e.restore(&serde_json::to_vec(&t).unwrap()).unwrap(), t);
}
#[test]
fn physical_time_and_mass_are_monotone() {
    let e = Engine::new(Case::default(), Accuracy::default());
    let t = e.conditioned([2, 1]);
    let mut prev = e.frame(&t, 0.);
    let mut min = 0_f64;
    let mut largest = 0_f64;
    let mut balance = 0_f64;
    for j in 1..=2048 {
        let now = e.frame(&t, t.summary.end * j as f64 / 2048.);
        min = min.min(now.point.downstream - prev.point.downstream);
        assert!(prev.point.wall <= now.point.wall + 1e-10);
        assert!(now.ca >= now.cb && now.cb >= 0. && now.ca <= 1.);
        for (before, after) in prev.widths.into_iter().zip(now.widths) {
            largest = largest.max(after - before);
        }
        // Independent physical rates vs ledger finite differences away from events.
        let x = now.point.time;
        if t.events.iter().all(|p| (x - p.time).abs() > 0.01) {
            let a = e.frame(&t, x - 0.001).point;
            let b = e.frame(&t, x + 0.001).point;
            let delta = (b.downstream - a.downstream) / 0.002;
            balance = balance.max((delta - now.cb * t.case.sink).abs());
            balance = balance
                .max(((b.wall - a.wall) / 0.002 + delta - t.case.supply * (1. - now.ca)).abs());
        }
        prev = now;
    }
    eprintln!("B min delta={min:e}, w max delta={largest:e}, rate error={balance:e}");
    assert!(min >= -1e-11 && largest <= 1e-11 && balance < 1e-5);
}

#[test]
fn pin_rejects_consistent_alternative_realizations() {
    use std::collections::BTreeMap;
    let c = Case {
        lengths: [15., 60.],
        initial: 2.,
        fast: 2.,
        slow: 100.,
        counts: [5, 3],
        ..Case::default()
    };
    let engine = Engine::new(c, Accuracy::default());
    let first = engine.grow(20261213);
    let alternate = engine.grow(20261249);
    assert_eq!(first.summary, alternate.summary);
    assert!(engine
        .restore_pinned(&alternate.archive().0, first.archive().1)
        .is_err());
    let mut pins = BTreeMap::new();
    let mut substitutions = 0;
    for seed in 850000..851024 {
        let t = engine.grow(seed);
        let (bytes, pin) = t.archive();
        assert_eq!(engine.restore_pinned(&bytes, pin).unwrap(), t);
        if let Some(old) = pins.insert(t.fast, pin) {
            assert!(engine.restore_pinned(&bytes, old).is_err());
            substitutions += 1;
        }
    }
    eprintln!("{substitutions} same-count substitutions rejected");
    assert!(substitutions >= 1000);
}

#[test]
fn relabeling_bundles_preserves_event_bits() {
    for i in 0..12 {
        let c = Case {
            lengths: [15. + i as f64, 60.],
            initial: 0.25,
            fast: 0.1,
            slow: 5.,
            counts: [5, 3],
            ..Case::default()
        };
        let engine = Engine::new(c, Accuracy::default());
        let mirror = Engine::new(
            Case {
                lengths: [60., c.lengths[0]],
                counts: [3, 5],
                ..c
            },
            Accuracy::default(),
        );
        let t = if i == 0 {
            engine.conditioned([4, 0])
        } else {
            engine.grow(93245 + i)
        };
        let m = mirror.conditioned([t.fast[1], t.fast[0]]);
        assert_eq!(t.events, m.events);
        for p in &t.events {
            let a = engine.frame(&t, p.time);
            let b = mirror.frame(&m, p.time);
            assert_eq!((a.ca, a.cb), (b.ca, b.cb));
        }
    }
}
