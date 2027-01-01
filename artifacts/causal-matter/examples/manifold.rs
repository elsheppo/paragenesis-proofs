//! Counterexample to storing only the total fast count. Reproduce with
//! cargo run --release --example manifold. Details in MANIFOLD.md.
use causal_matter::{
    bridge::{birth, fast},
    reference::refined,
};
use std::array;

const N: usize = 32; // parallel lanes per shared pair of manifold nodes
const SEEDS: u64 = 4096;
const SUPPLY: [f64; 4] = [3.2, 0.55, 0.2, 0.05];
const SINK: [f64; 4] = [1.15, 0.6, 0.2, 0.05];
const HA: f64 = 0.12;
const HB: f64 = 0.08;
type Counts = [usize; 4];
type Profile = [[f64; 2]; 4];

#[derive(Clone, Copy)]
struct Link {
    g: f64,
    a: f64,
}

fn lane(ell: f64) -> Link {
    let f = refined(30.0, 9.0, ell, 2048);
    let depth = 1.0 / (4 * N) as f64;
    Link {
        g: depth * f.g,
        a: depth * f.a,
    }
}

fn uptake(c: Profile) -> f64 {
    c.iter().zip(SINK).map(|(v, b)| b * v[1]).sum()
}

// Explicit network. Resolve all 128 physical lanes. Stamp each lane into
// the two incident rows and directly eliminate the eight nodal unknowns.
fn explicit(seed: u64, counts: Counts, laws: [Link; 2]) -> (Profile, f64) {
    let mut rows = [[0.0; 9]; 8];
    let mut wall = [0.0; 4];
    for i in 0..4 {
        rows[i][i] = SUPPLY[i];
        rows[i][8] = SUPPLY[i];
        rows[i + 4][i + 4] = SINK[i];
        let mut resolved = 0;
        for j in 0..N {
            let k = usize::from(fast(seed, i, N, counts[i], j));
            resolved += k;
            let Link { g, a } = laws[k];
            rows[i][i] += g + a;
            rows[i + 4][i + 4] += g + a;
            rows[i][i + 4] -= g;
            rows[i + 4][i] -= g;
            wall[i] += a;
        }
        assert_eq!(resolved, counts[i]);
    }
    for (offset, h) in [(0, HA), (4, HB)] {
        for i in offset..offset + 3 {
            rows[i][i] += h;
            rows[i + 1][i + 1] += h;
            rows[i][i + 1] -= h;
            rows[i + 1][i] -= h;
        }
    }
    for p in 0..8 {
        let pivot = rows[p];
        assert!(pivot[p] > 0.0);
        for row in &mut rows[p + 1..] {
            let factor = row[p] / pivot[p];
            for j in p..9 {
                row[j] -= factor * pivot[j];
            }
        }
    }
    let mut x = [0.0; 8];
    for (i, row) in rows.iter().enumerate().rev() {
        let rest: f64 = (i + 1..8).map(|j| row[j] * x[j]).sum();
        x[i] = (row[8] - rest) / row[i];
    }
    let c: Profile = array::from_fn(|i| [x[i], x[i + 4]]);
    let net: f64 = (0..4)
        .map(|i| SUPPLY[i] * (1.0 - x[i]) - wall[i] * (x[i] + x[i + 4]))
        .sum();
    (c, (net - uptake(c)).abs())
}

// One symmetric 2-by-2 inverse per z station, stored as [AA, AB, BB].
fn apply(m: [f64; 3], a: f64, b: f64) -> [f64; 2] {
    [m[0] * a + m[1] * b, m[1] * a + m[2] * b]
}

// Parallel links sharing BOTH endpoints add. A block tridiagonal solve
// retains the finite lateral coupling between distinct endpoint pairs.
fn grouped(links: [Link; 4], mixing: f64) -> Profile {
    let (ha, hb) = (mixing * HA, mixing * HB);
    let mut inv = [[0.0; 3]; 4];
    let mut c = [[0.0; 2]; 4];
    for (i, Link { g, a }) in links.into_iter().enumerate() {
        let degree = if i == 0 || i == 3 { 1.0 } else { 2.0 };
        let mut aa = SUPPLY[i] + g + a + degree * ha;
        let mut ab = -g;
        let mut bb = SINK[i] + g + a + degree * hb;
        let (mut u, mut v) = (SUPPLY[i], 0.0);
        if i > 0 {
            let prev = inv[i - 1];
            aa -= ha * ha * prev[0];
            ab -= ha * hb * prev[1];
            bb -= hb * hb * prev[2];
            u += ha * c[i - 1][0];
            v += hb * c[i - 1][1];
        }
        let det = aa * bb - ab * ab;
        assert!(det > 0.0);
        inv[i] = [bb / det, -ab / det, aa / det];
        c[i] = apply(inv[i], u, v);
    }
    for i in (0..3).rev() {
        let delta = apply(inv[i], ha * c[i + 1][0], hb * c[i + 1][1]);
        c[i][0] += delta[0];
        c[i][1] += delta[1];
    }
    c
}

fn perfectly_mixed(links: [Link; 4]) -> f64 {
    let s: f64 = SUPPLY.iter().sum();
    let b: f64 = SINK.iter().sum();
    let g: f64 = links.iter().map(|p| p.g).sum();
    let a: f64 = links.iter().map(|p| p.a).sum();
    b * s * g / ((s + a) * (b + a) + (s + b + 2.0 * a) * g)
}

#[derive(Clone, Copy, Default)]
struct Moments {
    support: usize,
    weight: f64,
    mean: f64,
    m2: f64,
}

impl Moments {
    fn add(&mut self, y: f64, w: f64) {
        self.support += 1;
        self.weight += w;
        let d = y - self.mean;
        self.mean += w / self.weight * d;
        self.m2 += w * d * (y - self.mean);
    }
}

// Each partition indexes a different coarsening of the SAME four counts.
const PAIR: usize = 2 * N + 1;
const SINGLE: usize = N + 1;
const LABELS: [&str; 4] = ["0123", "01|23", "0|1|23", "01|2|3"];
fn keys([a, b, c, d]: Counts) -> [usize; 4] {
    [
        a + b + c + d,
        (a + b) * PAIR + c + d,
        (a * SINGLE + b) * PAIR + c + d,
        ((a + b) * SINGLE + c) * SINGLE + d,
    ]
}

// Decide which pair to split using only the two counts already exposed.
// For each possible pair of counts, sum the residual variance after
// splitting the first or the second pair, with the same parent weight.
fn split_plan(bins: &[Vec<Moments>; 4]) -> Vec<usize> {
    let mut cost = vec![[0.0; 2]; PAIR * PAIR];
    for (k, sub) in bins[2].iter().enumerate() {
        let left = k / PAIR;
        cost[(left / SINGLE + left % SINGLE) * PAIR + k % PAIR][0] += sub.m2;
    }
    for (k, sub) in bins[3].iter().enumerate() {
        let right = k % (SINGLE * SINGLE);
        cost[k / (SINGLE * SINGLE) * PAIR + right / SINGLE + right % SINGLE][1] += sub.m2;
    }
    cost.into_iter()
        .map(|[left, right]| if left <= right { 2 } else { 3 })
        .collect()
}

// Replay a nested reveal against a complete realization. A zero threshold
// permits early termination only when the count vector is uniquely fixed.
fn adaptive(
    key: [usize; 4],
    bins: &[Vec<Moments>; 4],
    plan: &[usize],
    tolerance: f64,
    resolved: f64,
) -> (usize, f64) {
    for depth in 1..=3 {
        let i = match depth {
            1 => 0,
            2 => 1,
            _ => plan[key[1]],
        };
        let m = bins[i][key[i]];
        if m.support == 1 || (tolerance > 0.0 && m.m2 <= tolerance * tolerance * m.weight) {
            return (depth, m.mean);
        }
    }
    (4, resolved)
}

fn main() {
    // Both kinetics and geometry are identical across stations. Only the
    // external feed, sink and lateral transport distinguish their locations.
    let laws = [lane(35.0), lane(3.0)];
    let table: [Link; SINGLE] = array::from_fn(|k| {
        let slow = (N - k) as f64;
        Link {
            g: slow * laws[0].g + k as f64 * laws[1].g,
            a: slow * laws[0].a + k as f64 * laws[1].a,
        }
    });
    let links = |counts: Counts| counts.map(|k| table[k]);
    let left = links([N, N, 0, 0]);
    let right = links([0, 0, N, N]);
    for mixing in [0.1, 1.0, 10.0, 1000.0] {
        let x = uptake(grouped(left, mixing));
        let y = uptake(grouped(right, mixing));
        println!(
            "lateral x{mixing} left_fast={x:.10} right_fast={y:.10} delta={:.10}",
            y - x
        );
    }
    let limit = perfectly_mixed(left);
    assert!((limit - perfectly_mixed(right)).abs() < 1e-14);
    println!("perfect mixing, either placement {limit:.10}");
    let first = uptake(grouped(links([N, 0, N, 0]), 1.0));
    let second = uptake(grouped(links([0, N, 0, N]), 1.0));
    assert!((first - second).abs() > 1e-3);
    println!("same pair counts {first:.10} vs {second:.10}");

    // Ideal independent fair labels. Enumerate all count vectors, weighting
    // by product Binomial(N,1/2). Conditional means minimize squared error.
    let mut p = [0.0; SINGLE];
    p[0] = 2_f64.powi(-(N as i32));
    for i in 1..=N {
        p[i] = p[i - 1] * (N + 1 - i) as f64 / i as f64;
    }
    let mut bins = [
        4 * N + 1,
        PAIR * PAIR,
        SINGLE * SINGLE * PAIR,
        PAIR * SINGLE * SINGLE,
    ]
    .map(|length| vec![Moments::default(); length]);
    let mut all = Moments::default();
    for a in 0..=N {
        for b in 0..=N {
            for c in 0..=N {
                for d in 0..=N {
                    let counts = [a, b, c, d];
                    let y = uptake(grouped(links(counts), 1.0));
                    let w = p[a] * p[b] * p[c] * p[d];
                    all.add(y, w);
                    for (hist, key) in bins.iter_mut().zip(keys(counts)) {
                        hist[key].add(y, w);
                    }
                }
            }
        }
    }
    assert!((all.weight - 1.0).abs() < 1e-10);
    println!(
        "{} count vectors, mean={:.10}, std={:.10}",
        SINGLE.pow(4),
        all.mean,
        all.m2.sqrt()
    );

    let plan = split_plan(&bins);
    let thresholds = [0.03, 0.02, 0.015, 0.0];
    let mut histogram = [[0_usize; 4]; 4];
    let mut adaptive_sse = [0.0; 4];
    let mut seed_sse = [0.0; 4];
    let mut maximum: f64 = 0.0;
    let mut imbalance: f64 = 0.0;
    let mut max_uptake: f64 = 0.0;
    for seed in 0..SEEDS {
        let counts = array::from_fn(|i| birth(seed, i, N));
        let (full, error) = explicit(seed, counts, laws);
        let result = grouped(links(counts), 1.0);
        for (x, y) in full.iter().flatten().zip(result.iter().flatten()) {
            maximum = maximum.max((x - y).abs());
        }
        let y = uptake(full);
        max_uptake = max_uptake.max((y - uptake(result)).abs());
        imbalance = imbalance.max(error);
        for (i, key) in keys(counts).into_iter().enumerate() {
            seed_sse[i] += (y - bins[i][key].mean).powi(2);
        }
        for (i, threshold) in thresholds.iter().enumerate() {
            let (depth, estimate) = adaptive(
                keys(counts),
                &bins,
                &plan,
                threshold * all.mean,
                uptake(result),
            );
            histogram[i][depth - 1] += 1;
            adaptive_sse[i] += (y - estimate).powi(2);
        }
    }
    println!("{SEEDS} seeds x {} lanes, max port error={maximum:e} uptake error={max_uptake:e} imbalance={imbalance:e}", 4*N);
    assert!(maximum < 1e-12 && max_uptake < 1e-12 && imbalance < 1e-12);
    let mut rms = [0.0; 4];
    for (i, bin) in bins.iter().enumerate() {
        rms[i] = bin.iter().map(|m| m.m2).sum::<f64>().sqrt();
        println!(
            "{} best_rms={:.10} relative_to_mean={:.5}% seeded_rms={:.10}",
            LABELS[i],
            rms[i],
            100.0 * rms[i] / all.mean,
            (seed_sse[i] / SEEDS as f64).sqrt()
        );
    }
    assert!(rms[0] > rms[1] && rms[1] > rms[2] && rms[1] > rms[3]);
    let preferred = if rms[2] < rms[3] { 2 } else { 3 };
    println!(
        "best next split after 01|23 is {}, all node counts give zero conditional variance",
        LABELS[preferred]
    );
    for (i, threshold) in thresholds.iter().enumerate() {
        let rms = (adaptive_sse[i] / SEEDS as f64).sqrt() / all.mean;
        println!(
            "target={:.2}% retained 1..4 counts {:?}, seeded_rms={:.5}% of mean",
            100.0 * threshold,
            histogram[i],
            100.0 * rms
        );
    }
    assert!(adaptive_sse[3] < 1e-20);
}
