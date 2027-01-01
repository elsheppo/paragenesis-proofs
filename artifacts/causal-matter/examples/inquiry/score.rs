//! Predeclared scoring at all physical times. Only a byte record crosses the cut.
use super::codec::{decode, encode};
use causal_matter::mineral::{Cell, Model, Pulse, Water, BATH_VOLUME, CAPACITY};
use rayon::prelude::*;
const WIDTH: usize = 300;
const HISTORIES: usize = 12;
const FUTURES: usize = 6;
const EPS: f64 = 0.01;

fn fields(c: Cell) -> [f64; 4] {
    [c.a, c.b, c.t, c.m / CAPACITY]
}
fn conserved(c: Cell) -> [f64; 3] {
    [c.a + c.m, c.b + c.m, c.t]
}
fn tracer(w: Water) -> [f64; 3] {
    [w.a, w.b, w.t]
}
fn maxgap(x: impl Iterator<Item = f64>) -> f64 {
    x.map(|v| {
        assert!(v.is_finite());
        v.abs()
    })
    .fold(0., f64::max)
}
fn run_pulse(
    model: &Model,
    x: &mut [Cell],
    pulse: &Pulse,
    err: &mut f64,
) -> ([f64; 72], Cell, usize) {
    let before = conserved(model.inventory(x));
    let r = model.advance(x, pulse);
    let after = conserved(r.inventory);
    for k in 0..3 {
        let total: f64 = r.flux.iter().map(|v| tracer(*v)[k]).sum();
        let residual = (before[k] + total - after[k]).abs();
        assert!(residual < 1e-10);
        *err = err.max(residual);
    }
    let obs = std::array::from_fn(|j| {
        let i = j / 3;
        let k = j % 3;
        let y = tracer(r.flux[i])[k] / BATH_VOLUME;
        let lost = tracer(pulse.baths[i].unwrap_or_default())[k]
            - tracer(r.spent[i].unwrap_or_default())[k];
        assert!((lost - y).abs() < 1e-10);
        y
    });
    (obs, r.inventory, r.substeps * x.len())
}
struct Prefix {
    cells: Vec<Cell>,
    work: usize,
    res: f64,
}
fn prefix(model: &Model, history: &[Pulse]) -> Prefix {
    let mut x = model.initial();
    let mut work = 0;
    let mut res = 0.;
    for p in history {
        work += run_pulse(model, &mut x, p, &mut res).2;
    }
    Prefix {
        cells: x,
        work,
        res,
    }
}

struct Sample {
    channels: Vec<f64>,
    local: Vec<f64>,
    work: usize,
    res: f64,
}
// No history or reference address passes this boundary.
fn continue_from(n: usize, model: &Model, mut x: Vec<Cell>, drive: &[Pulse]) -> Sample {
    let mut out = Sample {
        channels: Vec::new(),
        local: Vec::new(),
        work: 0,
        res: 0.,
    };
    let mut total = [0.; 72];
    for p in drive {
        let (read, state, work) = run_pulse(model, &mut x, p, &mut out.res);
        out.work += work;
        for (t, v) in total.iter_mut().zip(read) {
            *t += v / 3.;
        }
        out.channels.extend(read);
        out.channels.extend(fields(state));
        let mut oct = [0.; 8];
        for (i, c) in x.iter().enumerate() {
            let h = n / 2;
            let index = i % n / h + 2 * (i / n % n / h) + 4 * (i / (n * n) / h);
            oct[index] += c.m / (h.pow(3) as f64 * CAPACITY);
        }
        out.local.extend(oct);
    }
    out.channels.extend(total);
    assert_eq!((out.channels.len(), out.local.len()), (WIDTH, 24));
    out
}
struct Trials {
    observations: Vec<Sample>,
    bytes: usize,
    prefix_work: usize,
    res: f64,
    jump: f64,
}
#[derive(Clone, Copy)]
struct Plan {
    n: usize,
    s: usize,
    bits: u8,
    flat: bool,
}
fn trial(plan: Plan, seed: u64, formed: &[Prefix], drives: &[Vec<Pulse>]) -> Trials {
    let Plan { n, s, bits, flat } = plan;
    let fine = Model::new(n, seed);
    let small = Model::new(s, seed);
    let mut jump = 0_f64;
    let states: Vec<_> = formed
        .iter()
        .map(|p| {
            let input = fine.inventory(&p.cells);
            if flat {
                let mut b = Vec::new();
                for f in fields(input) {
                    b.extend(f.to_le_bytes());
                }
                return b;
            }
            let bytes = encode(n, seed, &p.cells, s, bits);
            let (side, public, x) = decode(&bytes).unwrap();
            assert_eq!((side, public), (s, seed));
            if bits == 64 && s == n && !flat {
                assert_eq!(x, p.cells);
            }
            let compressed = maxgap(
                fields(input)
                    .iter()
                    .zip(fields(small.inventory(&x)))
                    .map(|(a, b)| a - b),
            );
            jump = jump.max(compressed);
            assert!(jump < 1e-10);
            bytes
        })
        .collect();
    let records = HISTORIES * FUTURES;
    let obs: Vec<_> = (0..records)
        .into_par_iter()
        .map(|j| {
            let b = &states[j / FUTURES];
            let future = &drives[j % FUTURES];
            if flat {
                let vals: Vec<_> = b
                    .chunks_exact(8)
                    .map(|v| f64::from_le_bytes(v.try_into().unwrap()))
                    .collect();
                let cell = Cell {
                    a: vals[0],
                    b: vals[1],
                    t: vals[2],
                    m: vals[3] * CAPACITY,
                };
                continue_from(n, &fine, vec![cell; n.pow(3)], future)
            } else {
                let (side, g, x) = decode(b).unwrap();
                assert_eq!((side, g), (s, seed));
                continue_from(side, &small, x, future)
            }
        })
        .collect();
    assert_eq!(obs.len(), records);
    assert!(states.iter().all(|x| x.len() == states[0].len()));
    assert!(formed.iter().all(|x| x.work == formed[0].work));
    assert!(obs.iter().all(|x| x.work == obs[0].work));
    Trials {
        observations: obs,
        bytes: states[0].len(),
        prefix_work: formed[0].work,
        res: formed.iter().map(|p| p.res).fold(0., f64::max),
        jump,
    }
}
fn metric(a: &Sample, b: &Sample) -> f64 {
    maxgap(a.channels.iter().zip(&b.channels).map(|(v, w)| v - w))
}
fn summarize(name: &str, seed: u64, n: usize, t: &Trials, full: &Trials) {
    let mut err = 0_f64;
    let mut contrast = 0_f64;
    let mut local = 0_f64;
    let mut worst = 0;
    let mut bad = 0;
    let mut budget = t.res;
    for (i, (y, f)) in t.observations.iter().zip(&full.observations).enumerate() {
        let normal = metric(y, f);
        if normal > err {
            err = normal;
            worst = i;
        }
        let k = i / FUTURES * FUTURES;
        let a = &t.observations[k];
        let b = &full.observations[k];
        let diff = maxgap(
            (0..WIDTH).map(|j| (y.channels[j] - a.channels[j]) - (f.channels[j] - b.channels[j])),
        );
        contrast = contrast.max(diff);
        local = local.max(maxgap(y.local.iter().zip(&f.local).map(|(u, v)| u - v)));
        budget = budget.max(y.res);
        bad += usize::from(normal.max(diff) > EPS);
    }
    if name == "restart" {
        assert_eq!(err.max(contrast).max(local), 0.);
    }
    println!("{seed}\t{n}\t{name}\t{}\t{}\t{}\t{}\t{bad}\t{err:.9}\t{contrast:.9}\t{local:.9}\t{:.3e}\t{budget:.3e}\t{worst}",t.bytes,t.prefix_work,t.observations[0].work,t.observations.len(),t.jump);
}
// Axis-aligned tolerance boxes. Each subset fits iff it is independent.
fn cover(edges: &[usize]) -> usize {
    let mut dp = vec![edges.len(); 1 << edges.len()];
    dp[0] = 0;
    let mut fits = vec![false; dp.len()];
    fits[0] = true;
    for set in 1..dp.len() {
        let v = set.trailing_zeros() as usize;
        let rest = set & (set - 1);
        fits[set] = fits[rest] && edges[v] & rest == 0;
        if fits[set] {
            dp[set] = 1;
            continue;
        }
        let mut sub = rest;
        loop {
            if fits[sub | (1 << v)] {
                dp[set] = dp[set].min(1 + dp[rest ^ sub]);
            }
            if sub == 0 {
                break;
            }
            sub = (sub - 1) & rest;
        }
    }
    *dp.last().unwrap()
}
fn information(seed: u64, n: usize, full: &Trials) {
    for eps in [0.01, 0.03, 0.05, 0.10, 0.20] {
        let mut edges = [0; HISTORIES];
        for i in 0..HISTORIES {
            for j in 0..i {
                let dist = (0..FUTURES)
                    .map(|k| {
                        metric(
                            &full.observations[i * FUTURES + k],
                            &full.observations[j * FUTURES + k],
                        )
                    })
                    .fold(0., f64::max);
                assert!((dist - 2. * eps).abs() > 1e-10);
                if dist > 2. * eps {
                    edges[i] |= 1 << j;
                    edges[j] |= 1 << i;
                }
            }
        }
        let k = cover(&edges);
        eprintln!(
            "cover\t{seed}\t{n}\t{eps}\t{k}\t{}",
            k.next_power_of_two().ilog2()
        );
    }
}
pub(super) fn run(seeds: [u64; 2], history: &[Vec<Pulse>], future: &[Vec<Pulse>]) {
    assert_eq!((history.len(), future.len()), (HISTORIES, FUTURES));
    assert!(history.iter().all(|x| x.len() == 4) && future.iter().all(|x| x.len() == 3));
    assert!(future[0]
        .iter()
        .all(|x| x.baths.iter().all(Option::is_none)));
    assert!(history
        .iter()
        .chain(future)
        .flatten()
        .all(|p| p.duration == 0.06));
    assert_ne!(seeds[0], seeds[1]);
    println!("seed\tmesh\tmethod\tbytes\tform_updates\tquery_updates\tcases\tfailures\tmax_err\tcontrast\toctant\trestart_jump\tbudget\tworst_case");
    for seed in seeds {
        let mut coarse = vec![];
        for n in [4usize, 8, 16, 32] {
            let model = Model::new(n, seed);
            let formed: Vec<_> = history.par_iter().map(|h| prefix(&model, h)).collect();
            let make = |s, bits, flat| trial(Plan { n, s, bits, flat }, seed, &formed, future);
            let full = make(n, 64, false);
            if n > 4 {
                let unencoded = Trials {
                    observations: (0..HISTORIES * FUTURES)
                        .into_par_iter()
                        .map(|i| {
                            continue_from(
                                n,
                                &model,
                                formed[i / FUTURES].cells.clone(),
                                &future[i % FUTURES],
                            )
                        })
                        .collect(),
                    bytes: 0,
                    prefix_work: 0,
                    res: 0.,
                    jump: 0.,
                };
                summarize("restart", seed, n, &full, &unencoded);
                information(seed, n, &full);
                for (s, known) in &coarse {
                    summarize(&format!("direct-{s}"), seed, n, known, &full);
                }
                summarize("mean", seed, n, &make(4, 64, true), &full);
                summarize("project", seed, n, &make(n / 2, 64, false), &full);
                for bits in [8, 12, 16] {
                    summarize(
                        &format!("compact-{bits}"),
                        seed,
                        n,
                        &make(n, bits, false),
                        &full,
                    );
                }
            }
            coarse.push((n, full));
        }
    }
}
#[test]
fn covers() {
    assert_eq!(cover(&[0; 8]), 1);
    assert_eq!(cover(&[14, 13, 11, 7]), 4);
    assert_eq!(cover(&[18, 5, 10, 20, 9]), 3);
}
