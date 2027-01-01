//! Frozen external challenge. Print a Markdown ledger even when one case fails.
//! cargo +1.95.0 run --release --offline --example challenge
use causal_matter::{
    bridge,
    history::{Accuracy, Engine, Tape, BREAKS},
    model::{Case, Summary},
    oracle::Oracle,
    section::Section,
};
use serde_json::{json, Value};
use std::array::from_fn;

const SEED: u64 = 20261213;
const LIMIT: f64 = 0.001;
const EPS: f64 = 1e-9;
type Trial = (&'static str, Case, Option<[usize; 2]>);
type Errors = [f64; 4];

fn trials() -> Vec<Trial> {
    let c = Case::default();
    let edge = Case {
        lengths: [15., 60.],
        initial: 2.,
        fast: 2.,
        slow: 100.,
        counts: [5, 3],
        ..c
    };
    let twin = Case {
        lengths: [37., 37.],
        counts: [9, 9],
        ..c
    };
    let scarce = Case {
        lengths: [60., 15.],
        initial: 100.,
        fast: 2.,
        slow: 100.,
        counts: [13, 7],
        ..c
    };
    vec![
        ("corners", edge, None),
        (
            "trace",
            Case {
                counts: [0, 1],
                ..edge
            },
            Some([0, 1]),
        ),
        ("twins", twin, Some([2, 2])),
        (
            "near tie",
            Case {
                lengths: [37., 37.000000001],
                ..twin
            },
            Some([2, 2]),
        ),
        (
            "single slow",
            Case {
                counts: [1, 0],
                ..scarce
            },
            Some([0, 0]),
        ),
        (
            "single fast",
            Case {
                counts: [1, 0],
                ..scarce
            },
            Some([1, 0]),
        ),
        (
            "one rogue",
            Case {
                counts: [31, 17],
                ..scarce
            },
            Some([30, 0]),
        ),
        (
            "all fast",
            Case {
                depths: [2., 0.1],
                ..scarce
            },
            Some([13, 7]),
        ),
        (
            "all slow",
            Case {
                depths: [0.1, 2.],
                ..scarce
            },
            Some([0, 0]),
        ),
        (
            "close laws",
            Case {
                fast: 29.999999,
                slow: 30.,
                initial: 30.,
                ..twin
            },
            None,
        ),
        (
            "early",
            Case {
                switch: 14.99999,
                ..scarce
            },
            None,
        ),
        (
            "late",
            Case {
                switch: 0.01,
                ..edge
            },
            None,
        ),
        (
            "just open",
            Case {
                switch: 14.5,
                initial: 100.,
                ..edge
            },
            None,
        ),
        (
            "starved",
            Case {
                supply: 0.25,
                sink: 8.,
                ..edge
            },
            None,
        ),
        (
            "weak drain",
            Case {
                supply: 8.,
                sink: 0.1,
                ..scarce
            },
            None,
        ),
        (
            "strong drain",
            Case {
                supply: 12.,
                sink: 16.,
                ..scarce
            },
            None,
        ),
        (
            "depth skew",
            Case {
                depths: [0.02, 3.],
                counts: [1, 19],
                ..edge
            },
            None,
        ),
        (
            "count skew",
            Case {
                lengths: [51.2, 18.7],
                counts: [47, 1],
                ..c
            },
            None,
        ),
        (
            "odd",
            Case {
                lengths: [28.125, 33.75],
                depths: [0.7, 1.3],
                counts: [11, 17],
                switch: 7.25,
                initial: 9.5,
                fast: 3.25,
                slow: 46.8,
                supply: 2.7,
                sink: 0.37,
                ..c
            },
            None,
        ),
        (
            "sparse fast",
            Case {
                lengths: [60., 60.],
                counts: [21, 33],
                switch: 10.,
                initial: 2.,
                fast: 2.,
                slow: 5.,
                ..c
            },
            Some([1, 1]),
        ),
        (
            "X thin",
            Case {
                gap: 1.,
                switch: 0.75,
                ..edge
            },
            None,
        ),
        (
            "X wide",
            Case {
                gap: 90.,
                switch: 47.,
                ..edge
            },
            None,
        ),
        (
            "X stub",
            Case {
                lengths: [2., 4.],
                ..scarce
            },
            None,
        ),
        (
            "X long",
            Case {
                lengths: [120., 180.],
                counts: [3, 1],
                ..edge
            },
            Some([3, 1]),
        ),
        (
            "X reactive",
            Case {
                initial: 0.25,
                fast: 0.1,
                slow: 5.,
                ..edge
            },
            None,
        ),
        (
            "X inert",
            Case {
                initial: 120.,
                fast: 150.,
                slow: 300.,
                ..scarce
            },
            None,
        ),
    ]
}

fn peak(xs: impl IntoIterator<Item = f64>) -> f64 {
    xs.into_iter().fold(0., |m, x| {
        if x.is_finite() {
            m.max(x)
        } else {
            f64::INFINITY
        }
    })
}

fn errors(a: Summary, r: Summary) -> Errors {
    let seals = peak((0..4).map(|i| {
        if a.seals[i] == 0. && r.seals[i] == 0. {
            0.
        } else {
            (a.seals[i] - r.seals[i]).abs() / r.seals[i]
        }
    }));
    [
        seals,
        (a.feed - r.feed).abs() / r.feed,
        (a.b - r.b).abs() / r.b,
        peak((0..4).map(|i| (a.bands[i] - r.bands[i]).abs() / r.b)),
    ]
}

fn lanes(t: &Tape) -> [Vec<bool>; 2] {
    from_fn(|i| {
        let n = t.case.counts[i];
        (0..n)
            .map(|j| bridge::fast(t.seed, i, n, t.fast[i], j))
            .collect()
    })
}

fn explicit(c: Case, flags: &[Vec<bool>; 2], dt: f64, n: usize) -> Summary {
    Oracle::new(c, n, n * 2).run([&flags[0], &flags[1]], dt)
}

fn swap<T: Copy>([x, y]: [T; 2]) -> [T; 2] {
    [y, x]
}

fn checks(engine: &Engine, t: &Tape, flags: &[Vec<bool>; 2]) -> (f64, f64, bool) {
    let c = t.case;
    let s = t.summary;
    let saved = serde_json::to_vec(t).unwrap();
    let restored = engine.restore(&saved).unwrap();
    let mut valid = restored == *t && flags == &lanes(&restored);
    let (archive, pin) = t.archive();
    let mut wrong_pin = pin;
    wrong_pin[0] ^= 1;
    valid &= engine.restore_pinned(&archive, pin).as_ref() == Ok(t)
        && engine.restore_pinned(&archive, wrong_pin).is_err();
    for (ptr, replacement) in [
        ("/case/sink", json!(c.sink + 0.1)),
        ("/accuracy/nodes", json!(1)),
        ("/events/1/wall", json!(-1)),
        ("/summary/b", json!(-1)),
        ("/fast/0", json!(c.counts[0] + 1)),
        ("/version", json!(0)),
    ] {
        let mut fake: Value = serde_json::from_slice(&saved).unwrap();
        *fake.pointer_mut(ptr).unwrap() = replacement;
        let edited = serde_json::to_vec(&fake).unwrap();
        valid &= engine.restore(&edited).is_err() && engine.restore_pinned(&edited, pin).is_err();
    }
    let mirror = Engine::new(
        Case {
            lengths: swap(c.lengths),
            counts: swap(c.counts),
            depths: swap(c.depths),
            ..c
        },
        t.accuracy,
    );
    let mt = mirror.conditioned(swap(t.fast));
    let mut ms = mt.summary;
    ms.seals.rotate_left(2);
    let mut symmetry = peak(errors(ms, s));
    let mut times: Vec<_> = (0..=256).map(|j| s.end * j as f64 / 256.).collect();
    for time in t.events.iter().map(|p| p.time).chain(BREAKS) {
        for delta in [-1e-10, 0., 1e-10] {
            times.push((time + delta * s.end).clamp(0., s.end));
        }
    }
    times.sort_by(f64::total_cmp);
    times.dedup();
    let mut prev = engine.frame(t, 0.);
    let mut defect = peak(
        [
            (s.feed - c.volume() - s.b).abs() / s.feed,
            (s.bands.iter().sum::<f64>() - s.b).abs() / s.b,
            -s.b / s.feed,
            -s.feed / c.volume(),
        ]
        .into_iter()
        .chain(s.bands.map(|x| -x / s.b)),
    );
    let counts = [
        t.fast[0],
        c.counts[0] - t.fast[0],
        t.fast[1],
        c.counts[1] - t.fast[1],
    ];
    for (i, bundle) in flags.iter().enumerate() {
        valid &= bundle.iter().filter(|&&b| b).count() == t.fast[i];
    }
    let active = s.seals.into_iter().filter(|&x| x > 0.);
    valid &= active.clone().fold(f64::INFINITY, f64::min) == s.first
        && peak(active) == s.end
        && s.feed > 0.
        && s.b > 0.;
    let mut backstep: f64 = 0.;
    for pair in t.events.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        backstep = peak([
            backstep,
            (a.time - b.time) / s.end,
            (a.wall - b.wall) / c.volume(),
            (a.exposure - b.exposure) / s.end,
            (a.downstream - b.downstream) / s.b,
        ]);
    }
    let mut below_zero = peak(s.bands.map(|x| -x / s.b));
    for time in times {
        let a = engine.frame(t, time);
        let b = engine.frame(&restored, time);
        let m = mirror.frame(&mt, time);
        valid &= a.point == b.point && a.widths == b.widths && a.ca == b.ca && a.cb == b.cb;
        symmetry = peak([
            symmetry,
            (a.ca - m.ca).abs(),
            (a.cb - m.cb).abs(),
            (a.point.downstream - m.point.downstream).abs() / s.b,
            (a.point.wall - m.point.wall).abs() / c.volume(),
        ]);
        below_zero = peak([
            below_zero,
            -a.ca,
            -a.cb,
            -a.point.wall / c.volume(),
            -a.point.downstream / s.b,
            -a.point.exposure / s.end,
            peak(a.widths.map(|x| -x / c.gap)),
        ]);
        backstep = peak([
            backstep,
            (prev.point.time - a.point.time) / s.end,
            (prev.point.wall - a.point.wall) / c.volume(),
            (prev.point.downstream - a.point.downstream) / s.b,
            (prev.point.exposure - a.point.exposure) / s.end,
            peak((0..4).map(|i| (a.widths[i] - prev.widths[i]) / c.gap)),
        ]);
        let mut wall = 0.;
        for (i, &count) in counts.iter().enumerate() {
            let w = a.widths[i];
            symmetry = peak([symmetry, (w - m.widths[i ^ 2]).abs() / c.gap]);
            defect = peak([defect, w / c.gap - 1.]);
            if count > 0 {
                valid &= s.seals[i] > 0.;
                if time >= s.seals[i] {
                    defect = peak([defect, w / c.gap]);
                }
                let j = i / 2;
                wall +=
                    (c.gap - w) * c.lengths[j] * c.depths[j] * count as f64 / c.counts[j] as f64;
            } else {
                valid &= s.seals[i] == 0.;
            }
        }
        defect = peak([
            defect,
            a.cb - a.ca,
            a.ca - 1.,
            (time - a.point.time).abs() / s.end,
            (wall - a.point.wall).abs() / c.volume(),
        ]);
        prev = a;
    }
    let mut downstream = 0.;
    for (i, time) in BREAKS.into_iter().chain([s.end]).enumerate() {
        let b = engine.frame(t, time.min(s.end)).point.downstream;
        defect = peak([defect, (s.bands[i] - (b - downstream)).abs() / s.b]);
        downstream = b;
    }
    for (i, bundle) in flags.iter().enumerate() {
        if c.counts[i] == 0 {
            continue;
        }
        let h = 0.5 * c.gap;
        let y = [-h, h];
        let z = [0., c.depths[i]];
        for time in [s.end * 0.37, s.end] {
            let cut = Section::new(engine, t, i, time);
            let after = Section::new(engine, &restored, i, time);
            let mix = cut.pixel(0.3 * c.lengths[i], y, z);
            valid &= mix == after.pixel(0.3 * c.lengths[i], y, z);
            let mut by_lane = [0.; 6];
            for (j, &fast) in bundle.iter().enumerate() {
                let slot = i * 2 + usize::from(!fast);
                let mut last = c.gap;
                for (k, stop) in BREAKS.into_iter().chain([time]).enumerate() {
                    let w = engine.frame(t, stop.min(time)).widths[slot];
                    by_lane[k + 1] += (last - w) / c.gap;
                    if last > w + 1e-7 * c.gap {
                        let d = c.depths[i] * (j as f64 + 0.5) / c.counts[i] as f64;
                        let v = (last + w) / 4.;
                        for sign in [-1., 1.] {
                            valid &= cut.matter([0.3 * c.lengths[i], sign * v, d]) == k + 1;
                        }
                    }
                    last = w;
                }
                by_lane[0] += last / c.gap;
            }
            defect = peak([
                defect,
                peak((0..6).map(|k| (mix[k] - by_lane[k] / c.counts[i] as f64).abs())),
            ]);
        }
    }
    if below_zero > 0. || backstep > 0. {
        eprintln!(
            "seed {} fast {:?} negative {below_zero:e} backward {backstep:e}",
            t.seed, t.fast
        );
    }
    (peak([defect, below_zero, backstep]), symmetry, valid)
}

fn trial(index: usize, (name, c, forced): Trial) -> bool {
    let engine = Engine::new(c, Accuracy::default());
    let t = match forced {
        Some(k) => engine.conditioned(k),
        None => engine.grow(SEED + index as u64),
    };
    let flags = lanes(&t);
    let dt = (t.summary.first / 512.).min(0.5);
    let coarse = explicit(c, &flags, dt * 2., 128);
    let oracle = explicit(c, &flags, dt, 256);
    let err = errors(t.summary, oracle);
    let drift = peak(errors(coarse, oracle));
    let (defect, symmetry, valid) = checks(&engine, &t, &flags);
    let ok = peak(err) < LIMIT && defect <= EPS && symmetry <= EPS && valid;
    let [seal, feed, b, band] = err;
    let flag = if ok { "pass" } else { "HOLD" };
    println!("| {index:02} {name} | {}/{} | {:.3e} | {seal:.3e} | {feed:.3e} | {b:.3e} | {band:.3e} | {drift:.2e} | {defect:.2e} | {symmetry:.2e} | {valid} | {flag} |",t.fast[0],t.fast[1],oracle.b);
    if !ok || peak(err) > LIMIT * 0.4 || drift > LIMIT * 0.05 {
        let refined = explicit(c, &flags, dt / 2., 512);
        eprintln!("{index} original {:?}\noracle {:?}\nrefined {:?}\nerrors vs refined {:?}, 256→512 {:?}",t.summary,oracle,refined,errors(t.summary,refined),errors(oracle,refined));
    }
    ok
}

// A different seed can have the same branch counts. Does replay authenticate
// the original realization, or merely reconstruct a consistent realization?
fn reseed() {
    let (_, c, _) = trials()[0];
    let e = Engine::new(c, Accuracy::default());
    let t = e.grow(SEED);
    for probe in SEED + 1..SEED + 4097 {
        if (0..2).any(|i| bridge::birth(probe, i, c.counts[i]) != t.fast[i]) {
            continue;
        }
        let alt = e.grow(probe);
        if lanes(&alt) == lanes(&t) {
            continue;
        }
        let mut json = serde_json::to_value(&t).unwrap();
        json["seed"] = json!(probe);
        let edited = serde_json::to_vec(&json).unwrap();
        let accepted = e.restore(&edited).is_ok();
        let (original, pin) = t.archive();
        let (replacement, other_pin) = alt.archive();
        // Test canonical replacement too, so reformatting the edited JSON
        // cannot account for rejection on its own.
        assert_eq!(e.restore_pinned(&original, pin).unwrap(), t);
        assert_eq!(e.restore_pinned(&replacement, other_pin).unwrap(), alt);
        assert_ne!(pin, other_pin);
        assert!(e.restore_pinned(&edited, pin).is_err());
        assert!(e.restore_pinned(&replacement, pin).is_err());
        assert!(e.restore_pinned(&original, other_pin).is_err());
        println!("Original and alternate archives passed their own pins. Both cross-checks and the seed edit failed as expected.");
        println!("\nSeed {SEED} → {probe}, same counts, same summary {}, different lanes, accepted {accepted}.",t.summary==alt.summary);
        for i in 0..2 {
            let before = Section::new(&e, &t, i, t.summary.end);
            let after = Section::new(&e, &alt, i, t.summary.end);
            for j in 0..c.counts[i] {
                for k in 0..100 {
                    let p = [
                        0.5 * c.lengths[i],
                        0.5 * c.gap * (k as f64 + 0.5) / 100.,
                        c.depths[i] * (j as f64 + 0.5) / c.counts[i] as f64,
                    ];
                    if before.matter(p) != after.matter(p) {
                        println!(
                            "Bundle {i}, lane {j}, point {p:?}, age {} → {}.",
                            before.matter(p),
                            after.matter(p)
                        );
                        return;
                    }
                }
            }
        }
        return;
    }
    println!("\nNo seed collision found in 4096 draws.");
}

fn main() {
    println!("| Case | fast | FV B | seal | feed | B | band/B | FV drift | replay | mirror | checks | result |");
    println!("|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|");
    let mut holds = 0;
    for (index, x) in trials().into_iter().enumerate() {
        match std::panic::catch_unwind(|| trial(index, x)) {
            Ok(true) => continue,
            Ok(false) => (),
            Err(_) => println!("| {index:02} {} | panic |", x.0),
        }
        holds += 1;
    }
    reseed();
    println!("\n{holds} held.");
    if holds > 0 {
        std::process::exit(1);
    }
}
