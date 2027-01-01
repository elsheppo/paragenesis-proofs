//! Hard deterministic latch. Flag any numerically ambiguous comparison
//! with the independently computed integer residual.
use causal_matter::create::tape::TestCoins;
use causal_matter::loops::length::{Inlet, Kernel};
use rayon::prelude::*;
const TRIALS: u64 = 2048;
const Q: i128 = 1 << 60;

fn main() {
    println!("dim\tn\tlength\twindow\ttrials\tchanged\tcut_changed\tambiguous\tlow_votes\thigh_votes\tshifted_ambiguous");
    for (dim, side) in [(2, 128), (3, 32)] {
        for k in 0..=usize::ilog2(side) {
            let length = 1 << k;
            let s = Inlet { dim, side, length };
            let refk = Kernel::build(s);
            for size in [
                length.max(4),
                (length * 8).min(side),
                (length * 32).min(side),
            ]
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>()
            {
                let near = Kernel::build(s.window(size));
                let paired: Vec<_> = refk
                    .weight
                    .iter()
                    .enumerate()
                    .map(|(i, &r)| {
                        let (w, c) = s.project(i, size).map_or((0, 0), |j| (near.weight[j], r));
                        (r, w, c)
                    })
                    .collect();
                let delta = ((1u64 << 48) as f64 / (4. * (s.scale() as f64).sqrt())).round() as u64;
                let [changed, cut, uncertain, low, high, weak] = (0..TRIALS)
                    .into_par_iter()
                    .map(|j| {
                        let mut rng = TestCoins(j ^ 0xb5f11549);
                        let (mut a, mut b, mut c, mut x, mut y) = (0, 0, 0, 0, 0);
                        for &(r, w, d) in &paired {
                            let u = rng.word() & ((1 << 48) - 1);
                            if u < 1 << 47 {
                                a += r;
                                b += w;
                                c += d;
                            }
                            if u < (1 << 47) - delta {
                                x += r;
                            }
                            if u < (1 << 47) + delta {
                                y += r;
                            }
                        }
                        let vote = |v| s.vote(v, 1 << 47);
                        let risk = |v: i128, model: &Kernel| (v - Q / 2).abs() <= model.residual;
                        [
                            vote(a) != vote(b),
                            vote(a) != vote(c),
                            risk(a, &refk) || risk(b, &near) || risk(c, &refk),
                            vote(x),
                            vote(y),
                            risk(x, &refk) || risk(y, &refk),
                        ]
                        .map(u64::from)
                    })
                    .reduce(|| [0; 6], |x, y| std::array::from_fn(|i| x[i] + y[i]));
                assert_eq!(
                    (uncertain, weak),
                    (0, 0),
                    "a numerical interval includes the threshold"
                );
                if size == side {
                    assert_eq!((changed, cut), (0, 0));
                }
                if size == length && size < side {
                    assert!(cut > changed + 2 * uncertain);
                }
                assert!(high > low + 2 * weak);
                println!("{dim}\t{side}\t{length}\t{size}\t{TRIALS}\t{changed}\t{cut}\t{uncertain}\t{low}\t{high}\t{weak}");
            }
        }
    }
}
