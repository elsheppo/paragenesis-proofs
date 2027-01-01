//! Couple a full periodic Green row to smaller positive rows. A dropped-tail
//! control uses the same window without replacing the missing probability.
use causal_matter::create::tape::TestCoins;
use causal_matter::loops::length::{Inlet, Kernel};
use rayon::prelude::*;
const TRIALS: u64 = 1024;
const Q: i128 = 1 << 60;

fn main() {
    println!("dim\tn\tlength\tsites\tlength_volume\teffective_milli\twindow_sites\tscaled_l2_ppm\tresidual_loss_ppb\tbound_ppm\ttrials\tchanged\tcut_changed\tlow_votes\thigh_votes\tswitched");
    for (dim, side) in [(2, 128), (3, 32)] {
        for k in 0..=usize::ilog2(side) {
            let length = 1 << k;
            let s = Inlet { dim, side, length };
            let refk = Kernel::build(s);
            let m = s.volume();
            let effective = refk.effective();
            assert!(effective >= s.scale() as f64 / 28. && effective <= m as f64 * 1.00001);
            for size in [
                length.max(4),
                (8 * length).min(side),
                (32 * length).min(side),
            ]
            .into_iter()
            .collect::<std::collections::BTreeSet<_>>()
            {
                let shorter = Kernel::build(s.window(size));
                let mut paired = vec![(0, 0, 0); m];
                let mut error = 0.;
                for (i, y) in paired.iter_mut().enumerate() {
                    let r = refk.weight[i];
                    let (w, c) = s
                        .project(i, size)
                        .map_or((0, 0), |j| (shorter.weight[j], r));
                    error += ((r - w) as f64 / Q as f64).powi(2);
                    *y = (r, w, c);
                }
                let scale = (s.scale() as f64).sqrt();
                let diff = error.sqrt() * scale;
                let delta = ((1u64 << 48) as f64 / (4. * scale)).round() as u64;
                let [changed, cut, low, high] = (0..TRIALS)
                    .into_par_iter()
                    .map(|j| {
                        let mut rng = TestCoins(j ^ 0xadf71c94c);
                        let noise = rng.word() & ((1 << 48) - 1);
                        let mut a = 0;
                        let mut b = 0;
                        let mut c = 0;
                        let mut x = 0;
                        let mut y = 0;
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
                        let vote = |v| s.vote(v, noise);
                        [
                            (vote(a) != vote(b)) as u64,
                            (vote(a) != vote(c)) as u64,
                            vote(x) as u64,
                            vote(y) as u64,
                        ]
                    })
                    .reduce(|| [0; 4], |x, y| std::array::from_fn(|i| x[i] + y[i]));
                let loss = refk.noise_error() + shorter.noise_error();
                let bound = shorter.truncation(s);
                assert!(diff <= shorter.norm_bound(s) + loss);
                if size == side {
                    assert_eq!((changed, cut), (0, 0));
                }
                if size == length && size < side {
                    assert!(cut > changed);
                }
                println!("{dim}\t{side}\t{length}\t{m}\t{}\t{:.0}\t{}\t{:.0}\t{:.0}\t{:.0}\t{TRIALS}\t{changed}\t{cut}\t{low}\t{high}\t{}",
                 s.scale(),1000.*effective,shorter.weight.len(),diff*1e6,(loss*1e9).ceil(),(bound*1e6).ceil(),high-low);
            }
        }
    }
}
