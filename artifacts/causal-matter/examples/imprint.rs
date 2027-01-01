//! Exhaust every paired surface history. Use --report to check an existing census.
#[path = "imprint/fit.rs"]
mod fit;
#[path = "imprint/response.rs"]
mod response;
#[path = "imprint/setup.rs"]
mod setup;
use causal_matter::mineral::{Cell, Model, PATCHES};
use rayon::prelude::*;
use setup::*;
use std::io::{BufWriter, Write};

#[derive(Clone, Debug)]
struct Reading {
    id: usize,
    m: f64,
    tail: f64,
    f: [f64; PATCHES],
}

fn specimen(model: &Model, base: &[Cell], i: usize) -> Reading {
    let mut x = write(model, base, i, 0.45);
    for _ in 0..24 {
        model.advance(&mut x, &drive(|_| S, 0., 0.12));
    }
    assert!(x.iter().all(|c| c.a == c.b && c.t == 0.));
    Reading {
        id: i,
        m: model.inventory(&x).m,
        tail: amount(&x),
        f: probe(model, &x),
    }
}
fn census(n: usize, count: usize) -> Vec<Reading> {
    let model = Model::new(n, 17);
    let b = warm(&model);
    // An odd step visits the entire 12-bit space, prefix includes complements.
    let mut rows = (0..count)
        .into_par_iter()
        .map(|i| {
            let j = ((i / 2) * 1229) & 2047;
            specimen(&model, &b, if i & 1 == 1 { 4095 - j } else { j })
        })
        .collect::<Vec<_>>();
    rows.sort_by_key(|v| v.id);
    let mut file = BufWriter::new(std::fs::File::create(format!("out/imprint-{n}.tsv")).unwrap());
    for r in &rows {
        write!(file, "{}\t{}\t{}", r.id, r.m, r.tail).unwrap();
        for y in r.f {
            write!(file, "\t{y}").unwrap();
        }
        writeln!(file).unwrap();
    }
    file.flush().unwrap();
    rows
}
fn load(n: usize) -> Vec<Reading> {
    let file = std::fs::read_to_string(format!("out/imprint-{n}.tsv")).unwrap();
    file.lines()
        .map(|line| {
            let mut f = line.split_whitespace();
            let mut take = || f.next().unwrap().parse::<f64>().unwrap();
            let id = take() as usize;
            let r = Reading {
                id,
                m: take(),
                tail: take(),
                f: std::array::from_fn(|_| take()),
            };
            assert!(f.next().is_none());
            r
        })
        .collect()
}
fn report(n: usize, rows: &[Reading]) {
    let mut min = (1., 0, 0);
    let mut twin = (1., 0, 0, 0.);
    let mut bins = [0; 251];
    let mut sums = 0_f64;
    for (i, a) in rows.iter().enumerate() {
        assert!(
            a.tail.is_finite()
                && a.tail >= 0.
                && (0.0..=0.25).contains(&a.m)
                && a.f.iter().all(|q| (0.0..=1.0).contains(q))
        );
        assert!(a.id < 4096 && (i == 0 || a.id > rows[i - 1].id));
        bins[(a.m * 1000.) as usize] += 1;
        sums = sums.max(a.tail);
        for b in &rows[..i] {
            let diff =
                a.f.iter()
                    .zip(b.f)
                    .map(|(v, w)| (v - w).abs())
                    .fold(0., f64::max);
            if diff < min.0 {
                min = (diff, a.id, b.id);
            }
            if diff > 0.1 && (a.m - b.m).abs() < twin.0 {
                twin = ((a.m - b.m).abs(), a.id, b.id, diff);
            }
        }
    }
    // Both the closed wait and a saturated tracer probe can consume at most the remaining deviation.
    let rad = 10. * 24_f64.sqrt() * (30. * sums).sinh();
    assert!(min.0 - 2. * rad > 0.02);
    println!(
        "{n}\t{}\t{:.9}\t{}\t{}\t{sums:.4e}\t{rad:.4e}\t{}\t{}\t{}\t{:.4e}\t{:.9}",
        rows.len(),
        min.0,
        min.1,
        min.2,
        bins.iter().max().unwrap(),
        twin.1,
        twin.2,
        twin.0,
        twin.3
    );
}
fn main() {
    if std::env::args().nth(1).as_deref() == Some("--apertures") {
        println!("side\teps\tmean_span\tmean_classes\tmean_bits\tmin_classes\tmax_classes\tmin_bits\tmax_bits");
        for a in std::env::args().skip(2) {
            apertures(a.parse().unwrap());
        }
        return;
    }
    if matches!(
        std::env::args().nth(1).as_deref(),
        Some("--build-map" | "--read-map")
    ) {
        response::serve();
        return;
    }
    if std::env::args().nth(1).as_deref() == Some("--response") {
        response::run();
        return;
    }
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let from_file = args.iter().any(|x| x == "--report");
    let fit = args.iter().any(|s| s == "--fit");
    if fit {
        println!("side\tdegree\tcalibrations\tunseen\tshared_bytes\tterms_max\tfail_1pct\tworst");
    } else {
        println!("side\thistories\tgap\tid1\tid2\tmax_sum_error\tdrift_bound\tlargest_bin\ttwin1\ttwin2\tdm\ttwin_gap");
    }
    for s in args.iter().filter(|s| *s != "--report" && *s != "--fit") {
        let n = s.parse::<usize>().unwrap();
        let count = if n >= 32 { 16 } else { 4096 };
        let rows = if from_file { load(n) } else { census(n, count) };
        assert_eq!(rows.len(), count);
        if fit {
            fit::measure(n, &rows)
        } else {
            report(n, &rows);
        }
    }
}

// A scalar message need only specify which width-2ε interval contains the readout.
fn intervals(mut readings: Vec<f64>, eps: f64) -> usize {
    assert!(readings.iter().all(|s| s.is_finite()));
    readings.sort_by(f64::total_cmp);
    let mut edge = f64::NEG_INFINITY;
    let mut count = 0;
    for y in readings {
        if y > edge {
            count += 1;
            edge = y + 2. * eps;
        }
    }
    count
}
fn apertures(n: usize) {
    let rows = load(n);
    assert_eq!(rows.len(), 4096);
    for (i, r) in rows.iter().enumerate() {
        assert_eq!(r.id, i);
    }
    for eps in [0.001, 0.005, 0.01, 0.02, 0.03] {
        let count = |m: usize| m.next_power_of_two().ilog2();
        let pooled = intervals(
            rows.iter().map(|r| r.f.iter().sum::<f64>() / 24.).collect(),
            eps,
        );
        let counts: [usize; PATCHES] =
            std::array::from_fn(|j| intervals(rows.iter().map(|r| r.f[j]).collect(), eps));
        let lo = *counts.iter().min().unwrap();
        let hi = *counts.iter().max().unwrap();
        let spread = rows
            .iter()
            .map(|r| r.f.iter().sum::<f64>() / 24.)
            .fold((1f64, 0f64), |(a, b), y| (a.min(y), b.max(y)));
        println!(
            "{n}\t{eps}\t{:.9}\t{pooled}\t{}\t{lo}\t{hi}\t{}\t{}",
            spread.1 - spread.0,
            count(pooled),
            count(lo),
            count(hi)
        );
    }
}
#[test]
fn boundary_counts() {
    assert_eq!(intervals(vec![0.5, 0., 1., 0.75], 0.25), 2);
    assert_eq!(intervals(vec![0., 0.5, 1.], 0.249), 3);
}
