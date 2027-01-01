use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    certificate::Request,
    pocket::{attach, inlet, mouth},
    reactor::{Case, World},
};
use std::time::Instant;
fn main() {
    for seed in [1, 2, 3, 4] {
        let case = Case::new(seed);
        let w = World::new(case);
        let req = Request {
            start: 6,
            method: SurfaceBound::Variance,
            sharp: true,
            width: 0.05,
            ..Request::new(10)
        };
        let site = mouth(&w);
        let normal = w.full(req.levels);
        let mut keep = None;
        println!("seed {seed} site {site}");
        for g in [0.0001, 0.001, 0.01, 0.1, 1., 10.] {
            let t = Instant::now();
            match w.screen(req, site, g) {
                Ok(p) => {
                    println!(
                        "  g {g} kept {:?}, width {:.6} corners {}",
                        t.elapsed(),
                        p.max_width(),
                        p.corners
                    );
                    assert_eq!(normal.events, p.events);
                    keep = Some((g, p));
                }
                Err(e) => println!(
                    "  g {g} expand {:?} at {} site {:?} interval {:.6}",
                    t.elapsed(),
                    e.tick,
                    e.site,
                    e.bounds.width()
                ),
            }
        }
        if let Some((g, p)) = keep {
            let mut guest_case = Case::new(seed + 40);
            guest_case.dims = [24, 16, 12];
            let guest = World::new(guest_case);
            let j = inlet(&guest);
            let mut explicit = World::new(case);
            attach(&mut explicit, guest, site, j, g);
            let t = Instant::now();
            let h = explicit.full(req.levels);
            let n = w.cells.len();
            let host: Vec<_> = h.events.iter().copied().filter(|e| e.site < n).collect();
            println!(
                "  explicit {:?} guest {} events, {:.7e} shift in B, residual {:.2e}",
                t.elapsed(),
                h.events.len() - host.len(),
                h.right_mass[case.steps] - normal.right_mass[case.steps],
                h.balance
            );
            assert_eq!(p.events, host);
            assert_eq!(p.last_route, h.cut());
            for (r, &x) in p.right_mass.iter().zip(&h.right_mass) {
                assert!(r.contains(x));
            }
        }
    }
}
