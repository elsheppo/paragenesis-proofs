use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    certificate::{Range, Request},
    reactor::{Case, World, FLUID, WALL},
};
#[test]
fn route_can_move_between_the_two_geometric_labels() {
    let mut case = Case::new(1);
    case.dims = [13, 12, 6];
    let w = World::new(case);
    let mut state = vec![WALL; w.cells.len()];
    for i in [
        185, 186, 187, 200, 356, 357, 370, 383, 539, 552, 565, 409, 396, 410, 254, 255, 256,
    ] {
        state[i] = FLUID;
    }
    assert!(!w.connected(&state, Some(0)) && !w.connected(&state, Some(1)));
    assert!(w.connected(&state, None));
}
#[test]
fn exhaustive_box_and_discontinuous_feedback() {
    let mut case = Case::new(2);
    case.steps = 23;
    let w = World::new(case);
    let h = w.full(8);
    let tape = w.template(&h.events);
    let mut candidates: Vec<_> = (0..w.cells.len()).filter(|&i| h.absorbed[i] > 0.).collect();
    candidates.sort_by(|&i, &j| h.absorbed[j].total_cmp(&h.absorbed[i]));
    let mut target = w.right.clone();
    let mut rates: Vec<_> = h.response.iter().map(|&v| Range { lo: v, hi: v }).collect();
    for (j, &i) in candidates.iter().take(6).enumerate() {
        target[i] = j % 2 == 0;
        rates[i] = Range { lo: 0.25, hi: 0.65 };
    }
    let sharp = tape.extremes(&rates, &target, case.steps);
    let mut lo = vec![f64::INFINITY; case.steps + 1];
    let mut hi = vec![0f64; case.steps + 1];
    for mask in 0..64 {
        let mut r = h.response.clone();
        for (j, &i) in candidates.iter().take(6).enumerate() {
            r[i] = if mask & (1 << j) == 0 {
                rates[i].lo
            } else {
                rates[i].hi
            };
        }
        let v = tape.one_sided(&r, &target, case.steps, true);
        for (t, &x) in v.iter().enumerate() {
            lo[t] = lo[t].min(x);
            hi[t] = hi[t].max(x);
        }
    }
    for (t, m) in sharp.capture.iter().enumerate() {
        assert!((lo[t] - m.lo).abs() < 1e-7 && (hi[t] - m.hi).abs() < 1e-7);
    }
    let a = tape.attribution(&sharp.low, &sharp.high, &target, case.steps);
    assert!(a.iter().all(|&x| x >= -1e-12));
    assert!((a.iter().sum::<f64>() - sharp.capture.last().unwrap().width()).abs() < 1e-7);
}
#[test]
fn frozen_bounds_fail_without_prefix_gate() {
    let w = World::new(Case::new(2));
    let h = w.full(10);
    let tape = w.template(&h.events);
    let b = vec![Range { lo: 0.46, hi: 0.5 }; w.cells.len()];
    let frozen = tape.extremes(&b, &w.right, w.case.steps);
    let different = w.evolve(|i| frozen.high[i]);
    assert_ne!(h.events, different.events);
    assert!(*different.right_mass.last().unwrap() > frozen.capture.last().unwrap().hi);
}
#[test]
fn sharper_mass_gate_and_failed_numerical_tie() {
    let w = World::new(Case::new(4));
    let request = Request {
        start: 3,
        width: 0.02,
        method: SurfaceBound::Variance,
        sharp: true,
        ..Request::new(10)
    };
    let p = w.certify(request).unwrap();
    assert_eq!(p.passes, 1);
    assert_eq!(p.corners, 2);
    assert!(p.max_width() <= request.width);
    let h = w.full(10);
    assert_eq!(h.events, p.events);
    for (r, m) in p.right_mass.iter().zip(h.right_mass) {
        assert!(r.contains(m));
    }
    let mut case = Case::new(3);
    case.steps = 1;
    let mut tied = World::new(case);
    let h = tied.full(2);
    let i = h.absorbed.iter().position(|&x| x > 0.1).unwrap();
    tied.capacity[i] = h.absorbed[i];
    assert_eq!(tied.certify(Request::new(2)).unwrap_err().site, Some(i));
}
