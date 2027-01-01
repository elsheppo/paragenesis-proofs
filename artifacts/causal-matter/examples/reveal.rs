//! Find how much material has to be resolved for the requested result.
use causal_matter::{
    certificate::{Request, SurfaceBound},
    reactor::{Case, World},
};
fn main() {
    let w = World::new(Case::new(3));
    let h = w.full(10);
    println!("start\twidth_target\tpasses\tuncertain\tcleared\tdepth_histogram\tfrontier_evaluations\tB_width");
    for (start, width) in [
        (2, 1.),
        (3, 1.),
        (4, 1.),
        (2, 0.2),
        (2, 0.05),
        (3, 0.01),
        (4, 0.01),
        (4, 0.0001),
    ] {
        let p = w
            .certify(Request {
                start,
                width,
                method: SurfaceBound::Split,
                sharp: true,
                ..Request::new(10)
            })
            .unwrap();
        let mut hist = [0; 11];
        for (&d, r) in p.depth.iter().zip(&p.rates) {
            if r.hi > 0. {
                hist[d as usize] += 1;
            }
        }
        assert!(p.events == h.events && p.seal == h.seal);
        for (m, &x) in p.right_mass.iter().zip(&h.right_mass) {
            assert!(m.contains(x));
        }
        println!(
            "{start}\t{width}\t{}\t{:?}\t{}\t{hist:?}\t{}\t{:.10}",
            p.passes,
            p.ambiguities,
            p.cleared,
            p.patches,
            p.max_width()
        );
    }
}
