use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    certificate::Request,
    reactor::{Case, World},
};
use std::time::Instant;
fn main() {
    for seed in [1, 2, 3, 4] {
        let w = World::new(Case::new(seed));
        let levels = 16;
        let t = Instant::now();
        let h = w.full(levels);
        let cost = t.elapsed();
        println!(
            "seed {seed} full {cost:?} events {} {:?} exposed {}",
            h.events.len(),
            h.seal,
            h.response.iter().filter(|&&r| r > 0.).count()
        );
        for (start, variance, downstream) in [(4, false, false), (3, true, false), (4, true, true)]
        {
            let t = Instant::now();
            let p = w
                .certify(Request {
                    start,
                    method: if variance {
                        SurfaceBound::Variance
                    } else {
                        SurfaceBound::Secant
                    },
                    downstream,
                    ..Request::new(levels)
                })
                .unwrap();
            let dt = t.elapsed();
            let kept: Vec<_> = h
                .events
                .iter()
                .copied()
                .filter(|e| p.first_pruned[e.site] > e.tick)
                .collect();
            assert_eq!(p.seal, h.seal);
            assert_eq!(p.events, kept);
            for (i, &m) in h.right_mass.iter().enumerate() {
                assert!(
                    p.right_mass[i].contains(m),
                    "tick {i} {:?} {m}",
                    p.right_mass[i]
                );
            }
            println!("   {start} var {variance} downstream {downstream} time {dt:?} ambiguous {:?} patches {} events {} B width {:.4e} ignored ticks {}",p.ambiguities,p.patches,p.events.len(),p.max_width(),p.ignored_ticks);
        }
    }
}
