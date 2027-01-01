//! Sweep one permanent conductivity at a time while holding every other
//! input fixed. Intervals missed by the grid do not count toward runs.
use causal_matter::loops::implicit::{
    oracle::{pos, Dense},
    Field, Law, Q,
};
use rayon::prelude::*;

const STEPS: i64 = 64;
const EPOCHS: usize = 4;

fn sweep(s: Law, seed: u64, i: usize, k: usize) -> [[u64; 6]; EPOCHS] {
    let f = Field::stress(s, seed);
    let mut inputs: Vec<_> = (0..s.volume()).map(|j| f.input(pos(s, j))).collect();
    let span = Q / (2 * STEPS);
    let start = inputs[i].noise[0][k] % span;
    let mut counts = [[0u64; 6]; EPOCHS];
    let mut rising = [false; EPOCHS];
    let mut falling = rising;
    let mut last = None::<Dense>;
    for j in 0..STEPS {
        inputs[i].noise[0][k] = j * span + start;
        let a = Dense::run_quenched(s, inputs.clone());
        if let Some(prev) = last {
            let mut different = false;
            for t in 1..=EPOCHS {
                let r = &mut counts[t - 1];
                different |= a.history[t] != prev.history[t] || a.log[t - 1] != prev.log[t - 1];
                r[1] += different as u64;
                let transfer = |x: &Dense| {
                    let sent = |u: usize| -x.history[u][i].local.inward(2 * k);
                    sent(t) - sent(t - 1)
                };
                let (old, new) = (transfer(&prev), transfer(&a));
                falling[t - 1] |= new < old;
                rising[t - 1] |= new > old;
                r[2] += (old != new) as u64;
                r[3] += (a.log[t - 1].grant != prev.log[t - 1].grant) as u64;
                r[4] += a.history[t]
                    .iter()
                    .zip(&prev.history[t])
                    .any(|(x, y)| x.local.closed != y.local.closed) as u64;
            }
        }
        last = Some(a);
    }
    for (t, r) in counts.iter_mut().enumerate() {
        r[0] = 1;
        r[1] += 1;
        r[5] = (rising[t] && falling[t]) as u64;
    }
    assert_eq!(counts[0][5], 0);
    counts
}

fn main() {
    println!("dim\tepoch\taxes\tpositions_per_axis\thistory_runs\town_changes\tgrant_changes\tseal_changes\tnonmonotone_axes");
    for dim in [2, 3] {
        let s = Law {
            dim,
            n: 4,
            epochs: EPOCHS,
            z: 1,
            depth: 1,
            reads: 4,
        };
        let mut jobs = Vec::new();
        for r in 0..8 {
            for i in 0..s.volume() {
                for (k, &u) in pos(s, i).iter().enumerate().take(dim) {
                    if u + 1 < s.n {
                        jobs.push((0xc493 + r, i, k));
                    }
                }
            }
        }
        let rows = jobs
            .into_par_iter()
            .map(|(r, i, k)| sweep(s, r, i, k))
            .reduce(
                || [[0u64; 6]; EPOCHS],
                |a, b| std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j])),
            );
        for (t, [axes, runs, own, grants, closures, nonmono]) in rows.iter().enumerate() {
            println!(
                "{dim}\t{}\t{axes}\t{STEPS}\t{runs}\t{own}\t{grants}\t{closures}\t{nonmono}",
                t + 1
            );
        }
        assert!(rows[1..].iter().any(|r| r[5] > 0));
    }
}
