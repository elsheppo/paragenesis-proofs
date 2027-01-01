use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    certificate::Request,
    pocket::mouth,
    reactor::{Case, World},
};
use std::{hint::black_box, time::Instant};
fn main() {
    for seed in [1, 3, 5] {
        let w = World::new(Case::new(seed));
        let r = Request {
            start: 6,
            width: 0.05,
            method: SurfaceBound::Variance,
            ..Request::new(12)
        };
        let port = mouth(&w);
        let b_site = w.initial.iter().position(|&x| x == 7).unwrap();
        let j = w.adj[b_site]
            .iter()
            .max_by(|a, b| a.area.total_cmp(&b.area))
            .unwrap()
            .j;
        let t = Instant::now();
        let budget = w.budget(r, &[port, j]).unwrap();
        println!(
            "seed {seed} build {:?} constraints {} ports {:?}",
            t.elapsed(),
            budget.constraints(),
            budget.ports()
        );
        for weights in [[1., 0.], [0., 1.], [1., 1.], [2., 0.3]] {
            let (scale, guard) = budget.radius(&weights);
            println!("  {weights:?} scale {scale:.7} limiting {guard:?}");
            assert!(scale > 0.);
            let curve = budget
                .evaluate(&weights.map(|x| x * scale * 0.9999))
                .unwrap();
            assert!(curve.iter().all(|m| m.width() <= r.width));
            assert!(budget
                .evaluate(&weights.map(|x| x * scale * 1.001))
                .is_err());
        }
        let start = Instant::now();
        let mut ok = 0;
        for i in 0..10000 {
            let a = (i % 100) as f64 / 100.;
            let b = (i / 100) as f64 / 100.;
            ok += usize::from(black_box(budget.evaluate(&[0.08 * a, 0.001 * b])).is_ok());
        }
        println!(
            "  10000 decisions {:?} including {ok} complete curves",
            start.elapsed()
        );
    }
}
