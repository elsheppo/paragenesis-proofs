//! Exhaust the full 2^16 history space, then check independent formation seeds.
use causal_matter::{
    bridge,
    history::{Accuracy, Engine, Tape},
    model::{Case, Summary},
    oracle::Oracle,
};
use rayon::prelude::*;
use std::{array::from_fn, time::Instant};
const N: usize = 8;
const DRAWS: usize = 4096;
type Flags = [Vec<bool>; 2];

fn reveal(t: &Tape) -> Flags {
    from_fn(|i| {
        let n = t.case.counts[i];
        let v: Vec<bool> = (0..n)
            .map(|j| bridge::fast(t.seed, i, n, t.fast[i], j))
            .collect();
        assert_eq!(v.iter().filter(|&&x| x).count(), t.fast[i]);
        v
    })
}
fn errors(x: Summary, y: Summary, volume: f64) -> [f64; 6] {
    let rel = |a: f64, b: f64| {
        if b == 0. {
            assert_eq!(a, 0.);
            0.
        } else {
            (a / b - 1.).abs()
        }
    };
    let mut worst = 0_f64;
    let mut band = 0_f64;
    for i in 0..4 {
        assert_eq!(x.seals[i] == x.first, y.seals[i] == y.first);
        worst = worst.max(rel(x.seals[i], y.seals[i]));
        band = band.max((x.bands[i] - y.bands[i]).abs() / y.b);
    }
    let balance = |s: Summary| (s.feed - s.b - volume).abs() / s.feed;
    [
        worst,
        rel(x.b, y.b),
        rel(x.feed, y.feed),
        band,
        balance(x),
        balance(y),
    ]
}
fn report(label: &str, data: impl Iterator<Item = [f64; 6]>) {
    let mut worst = [0_f64; 6];
    for row in data {
        for (v, x) in worst.iter_mut().zip(row) {
            assert!(x.is_finite());
            *v = v.max(x)
        }
    }
    eprintln!("{label} maxima [seal, B, feed, band/B, balance reduced, balance FV] {worst:?}");
    assert!(worst[..4].iter().all(|&v| v < 1e-3) && worst[4..].iter().all(|&v| v < 1e-4));
}

fn main() {
    let case = Case::default();
    let start = Instant::now();
    let engine = Engine::new(case, Accuracy::default());
    let prep = start.elapsed();
    let start = Instant::now();
    let oracle = Oracle::new(case, 256, 512);
    eprintln!(
        "table build reduced {prep:?} reference {:?}",
        start.elapsed()
    );
    let start = Instant::now();
    let tapes: Vec<_> = (0..DRAWS)
        .map(|i| engine.grow(0x1a00_0000 + i as u64))
        .collect();
    let reduced = start.elapsed();
    let start = Instant::now();
    let flags: Vec<_> = tapes.iter().map(reveal).collect();
    let unpack = start.elapsed();
    let start = Instant::now();
    let full: Vec<_> = flags
        .iter()
        .map(|f| oracle.run([&f[0], &f[1]], 2.))
        .collect();
    let elapsed = start.elapsed();
    eprintln!("serial {DRAWS} seeds: reduced {reduced:?}, reveal all {unpack:?}, full {elapsed:?}, warm ratio {:.2}",elapsed.as_secs_f64()/reduced.as_secs_f64());
    report(
        "paired",
        tapes
            .iter()
            .zip(&full)
            .map(|(t, &y)| errors(t.summary, y, case.volume())),
    );
    let start = Instant::now();
    let all: Vec<_> = (0..=N)
        .flat_map(|i| (0..=N).map(move |j| [i, j]))
        .map(|k| engine.conditioned(k).summary)
        .collect();
    let canonical = start.elapsed();
    // Independent uniform prior over the 16 branch bits. No birth or bridge
    // code on the reference side, and no representative-per-class shortcut.
    let start = Instant::now();
    let sweep: Vec<_> = (0..65536u32)
        .into_par_iter()
        .map(|mask| {
            let x: [bool; N] = from_fn(|j| mask & (1 << j) != 0);
            let y: [bool; N] = from_fn(|j| mask & (1 << (j + N)) != 0);
            let k =
                (mask & 255).count_ones() as usize * (N + 1) + (mask >> 8).count_ones() as usize;
            let reference = oracle.run([&x, &y], 2.);
            (k, errors(all[k], reference, case.volume()))
        })
        .collect();
    eprintln!("81 representative histories {canonical:?}, exhaustive 65536 full assignments {:?} on {} workers",start.elapsed(),rayon::current_num_threads());
    report("exhaustive", sweep.iter().map(|r| r.1));
    let mut weights = [0_usize; 81];
    for (k, _) in sweep {
        weights[k] += 1;
    }
    let mut hist = [0_usize; 81];
    for t in &tapes {
        hist[t.fast[0] * (N + 1) + t.fast[1]] += 1;
    }
    // The marginal and joint CDF discrepancies are measured on the same
    // canonical support. Solver bias is accounted for separately above.
    let mut d = 0_f64;
    let mut tv = 0.;
    let mut mean = 0.;
    let mut sample = 0.;
    println!("fast_A\tfast_B\tprior_cases\tobserved\tfirst\tlast\tdownstream\tfeed\tband0\tband1\tband2\tband3");
    for (k, u) in all.iter().enumerate() {
        let p = weights[k] as f64 / 65536.;
        let empirical = hist[k] as f64 / DRAWS as f64;
        mean += p * u.b;
        sample += empirical * u.b;
        tv += 0.5 * (empirical - p).abs();
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            k / 9,
            k % 9,
            weights[k],
            hist[k],
            u.first,
            u.end,
            u.b,
            u.feed,
            u.bands[0],
            u.bands[1],
            u.bands[2],
            u.bands[3]
        );
        for v in &all {
            let mut delta = 0.;
            for (j, z) in all.iter().enumerate() {
                if z.first <= u.first && z.b <= v.b {
                    delta += hist[j] as f64 / DRAWS as f64 - weights[j] as f64 / 65536.;
                }
            }
            d = d.max(delta.abs());
        }
    }
    eprintln!("prior support TV {tv:.6}, sup empirical joint CDF error (first,B) {d:.6}, B exact {mean:.6} sampled {sample:.6}");
    assert!(d < 0.05 && tv < 0.09);
}
