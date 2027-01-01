use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    certificate::Request,
    pocket::{attach, inlet, mouth},
    reactor::{Case, World},
};
#[test]
fn three_unseen_domains_sharing_two_mouths() {
    let mut w = World::new(Case::new(1));
    let n = w.cells.len();
    let ports = [mouth(&w), 1017];
    let r = Request {
        start: 6,
        width: 0.05,
        method: SurfaceBound::Variance,
        ..Request::new(10)
    };
    let budget = w.budget(r, &ports).unwrap();
    let (g1, _) = budget.radius(&[1., 0.]);
    let (g2, _) = budget.radius(&[0., 1.]);
    assert!(g1 > 0.05 && g2 < 0.001 && g2 > 0.);
    let region = [0.55 * g1, 0.44 * g2];
    let b = budget.evaluate(&region).unwrap();
    assert!(budget.evaluate(&[0.99 * g1, 0.99 * g2]).is_err());
    for (k, seed) in [37, 51, 63].into_iter().enumerate() {
        let j = usize::from(k == 1);
        let mut case = Case::new(seed);
        case.dims = [13, 12, 6];
        case.density = 1.8 + 0.3 * k as f64;
        let guest = World::new(case);
        let i = if k == 0 { inlet(&guest) } else { mouth(&guest) };
        attach(&mut w, guest, ports[j], i, region[j] * [0.3, 1., 0.7][k]);
    }
    let full = w.full(r.levels);
    let core: Vec<_> = full.events.iter().copied().filter(|e| e.site < n).collect();
    assert_eq!(budget.baseline().events, core);
    assert_eq!(budget.baseline().last_route, full.cut());
    assert!(full.events.len() > core.len() + 150);
    for (m, x) in b.iter().zip(full.right_mass) {
        assert!(m.width() <= r.width && m.contains(x));
    }
}

#[test]
fn never_build_a_safe_guest_and_expand_a_dangerous_one() {
    let r = Request {
        start: 6,
        width: 0.05,
        method: SurfaceBound::Variance,
        sharp: true,
        downstream: true,
        ..Request::new(8)
    };
    let w = World::new(Case::new(1));
    let port = mouth(&w);
    let a = w
        .decide(r, port, 0.01, || panic!("unreachable guest builder called"))
        .unwrap();
    assert!(a.expanded.is_none());
    for (g, cut) in [(0.5, 36), (1., 37)] {
        let mut w = World::new(Case::new(5));
        let port = mouth(&w);
        let guest = World::new(Case::new(37));
        let entry = mouth(&guest);
        attach(&mut w, guest, port, entry, g);
        let h = w.full(r.levels);
        let result = World::new(Case::new(5))
            .decide(r, port, g, || {
                let guest = World::new(Case::new(37));
                (guest, entry)
            })
            .unwrap();
        assert!(result.expanded.is_some());
        let p = result.proof;
        assert_eq!(p.last_route, Some(cut));
        assert_eq!(p.last_route, h.cut());
        assert_eq!(p.first_pruned[entry + result.host_size], 9);
        assert!(p.patch(entry + result.host_size, 0, 8).is_some());
        assert!(p.patch(entry + result.host_size, 0, 9).is_none());
        let actual: Vec<_> = h
            .events
            .iter()
            .copied()
            .filter(|e| e.tick < p.first_pruned[e.site])
            .collect();
        assert_eq!(actual, p.events);
        for (m, x) in p.right_mass.iter().zip(h.right_mass) {
            assert!(m.contains(x));
        }
    }
}
