use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    certificate::{Range, Request},
    reactor::{Case, World},
};
fn main() {
    for seed in [1, 2, 3, 4] {
        let w = World::new(Case::new(seed));
        let h = w.full(10);
        let p = w
            .certify(Request {
                start: 3,
                method: SurfaceBound::Variance,
                sharp: true,
                width: 0.02,
                ..Request::new(10)
            })
            .unwrap();
        assert_eq!(p.events, h.events);
        let tape = w.template(&h.events);
        let e = tape.extremes(&p.rates, &w.right, w.case.steps);
        let share = tape.attribution(&e.low, &e.high, &w.right, w.case.steps);
        let upstream: f64 = share
            .iter()
            .zip(&w.right)
            .filter_map(|(x, &b)| (!b).then_some(x))
            .sum();
        let x = e.capture.last().unwrap();
        let sum = share.iter().sum::<f64>();
        let split = tape
            .attribution(&e.low, &e.high, &w.right, w.case.steps / 2)
            .iter()
            .sum::<f64>();
        println!("seed {seed} corner runs {} cleared {} ambiguous {:?} patches {} B {:?} shares {sum:.9} other {upstream:.9} half {split:.9} residual {:.2e}",p.corners,p.cleared,p.ambiguities,p.patches,x,x.width()-sum);
        assert!(share.iter().all(|&x| x >= -1e-11));
        assert!((0. ..1e-6).contains(&(x.width() - sum)));
        for ((m, b), &actual) in e.capture.iter().zip(&p.right_mass).zip(&h.right_mass) {
            assert!(m.contains(actual) && b.contains(actual));
        }
        let too_coarse: Vec<_> = h
            .response
            .iter()
            .map(|&x| {
                if x > 0. {
                    Range { lo: 0.46, hi: 0.5 }
                } else {
                    Range::default()
                }
            })
            .collect();
        let e = tape.extremes(&too_coarse, &w.right, w.case.steps);
        let changed = [&e.low, &e.high].map(|r| w.evolve(|i| if r[i] > 0. { r[i] } else { 0.48 }));
        println!(
            "   changed-template control, proposed {:?} actual {:?} seals {:?} and {:?}",
            e.capture.last().unwrap(),
            changed.each_ref().map(|h| *h.right_mass.last().unwrap()),
            changed[0].seal,
            changed[1].seal
        );
    }
}
