use causal_matter::{
    certificate::{Request, SurfaceBound},
    reactor::{Case, World},
};
use rayon::prelude::*;

#[test]
fn promote_the_competitors_of_an_unsettled_site() {
    let w = World::new(Case::new(3));
    let r = Request {
        method: SurfaceBound::Split,
        width: 0.2,
        sharp: true,
        start: 2,
        ..Request::new(10)
    };
    let p = w.certify(r).unwrap();
    let h = w.full(10);
    assert_eq!(p.events, h.events);
    assert_eq!(p.last_route, h.cut());
    let read = p.rates.iter().filter(|x| x.hi > 0.).count();
    let deeper = p.depth.iter().filter(|&&x| x > 2).count();
    assert!(deeper > 1 && deeper < read / 8);
    assert!(p.patches < 8 * read as u64 && p.max_width() <= r.width);
    assert!(p
        .right_mass
        .iter()
        .zip(&h.right_mass)
        .all(|(r, &x)| r.contains(x)));
}

#[test]
#[ignore = "paired unseen cases for local and remote selection"]
fn compare_fresh_selection() {
    let rows: Vec<_> = (0..128u64)
        .into_par_iter()
        .map(|i| {
            let mut c =
                Case::new(0x001b_efcc_2026_u64.wrapping_add(i.wrapping_mul(0xd1342543de82ef95)));
            c.dims = [[13, 11, 7], [17, 13, 8]][i as usize % 2];
            c.density = [2.6, 3.8, 5.0, 8.1][(i as usize / 2) % 4];
            c.anisotropy = [0.1, 0.92][(i as usize / 8) % 2];
            let w = World::new(c);
            let width = if i < 64 { 0.2 } else { 0.05 };
            let r = Request {
                start: 2,
                method: SurfaceBound::Split,
                width,
                sharp: true,
                ..Request::new(10)
            };
            let p = w.certify(r).unwrap();
            let a = w.certify(Request { start: 3, ..r }).unwrap();
            let h = w.full(10);
            for t in [&p, &a] {
                assert!(t.events == h.events && t.seal == h.seal && t.last_route == h.cut());
                assert!(t
                    .right_mass
                    .iter()
                    .zip(&h.right_mass)
                    .all(|(m, &x)| m.contains(x)));
                assert!(t
                    .absorbed
                    .iter()
                    .zip(&h.absorbed)
                    .all(|(m, &x)| m.contains(x)));
                assert!(t.max_width() <= width && h.balance < 1e-6);
            }
            (p.patches, a.patches, p.passes, a.passes)
        })
        .collect();
    for (k, b) in rows.chunks(64).enumerate() {
        let sums = b.iter().fold([0u64; 5], |[u, v, s, t, w], &(x, y, a, b)| {
            [
                u + x,
                v + y,
                s + a as u64,
                t + b as u64,
                w + u64::from(x < y),
            ]
        });
        eprintln!(
            "width={} matched={} reads2/reads3/passes2/passes3/depth2_wins={sums:?}",
            [0.2, 0.05][k],
            b.len()
        );
    }
}
