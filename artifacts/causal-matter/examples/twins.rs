//! Choose just the retained inventory before collecting any probe readings.
//! The inverse calibration is outside the dynamics. It never sees a tracer output.
#[path = "imprint/setup.rs"]
mod setup;
use causal_matter::mineral::{Cell, Model, Pulse};
use setup::*;
const U: f64 = 0.20;
fn match_inventory(model: &Model, base: &[Cell], key: usize) -> (f64, Vec<Cell>, usize) {
    let eval = |dose: f64| {
        let x = write(model, base, key, dose);
        let q = model.inventory(&x);
        (q.a + q.m - U, x)
    };
    let mut lo = 0.2;
    let mut hi = 0.7;
    let mut l = eval(lo).0;
    let mut r = eval(hi).0;
    assert!(l < 0. && r > 0.);
    for steps in 3..=60 {
        let mut dose = lo - l * (hi - lo) / (r - l);
        if steps % 6 == 0 {
            dose = 0.5 * (lo + hi);
        }
        let (f, x) = eval(dose);
        if f.abs() < 1e-12 {
            return (dose, x, steps);
        }
        if f > 0. {
            hi = dose;
            r = f;
        } else {
            lo = dose;
            l = f;
        }
    }
    panic!("match failed")
}
fn wait(model: &Model, mut x: Vec<Cell>) -> (Vec<Cell>, f64) {
    for _ in 0..32 {
        model.advance(
            &mut x,
            &Pulse {
                duration: 0.12,
                ..Pulse::default()
            },
        );
    }
    assert!(x.iter().all(|c| c.a == c.b && c.t == 0.));
    let c = model.inventory(&x);
    assert!((c.a + c.m - U).abs() < 2e-11);
    let e = amount(&x);
    (x, e)
}
fn check(n: usize, seed: u64) {
    let model = Model::new(n, seed);
    let b = warm(&model);
    let ((a, x, k), (d, y, l)) = rayon::join(
        || match_inventory(&model, &b, 0),
        || match_inventory(&model, &b, 4095),
    );
    let ((x, ex), (y, ey)) = rayon::join(|| wait(&model, x), || wait(&model, y));
    let u = model.inventory(&x);
    let v = model.inventory(&y);
    let gap = |x: &[Cell], y: &[Cell]| {
        probe(&model, x)
            .into_iter()
            .zip(probe(&model, y))
            .map(|(s, t)| (s - t).abs())
            .fold(0_f64, f64::max)
    };
    let actual = gap(&x, &y);
    let homogeneous = |x: &[Cell]| {
        let q = model.inventory(x);
        x.iter().map(|c| Cell { m: q.m, ..*c }).collect::<Vec<_>>()
    };
    let erase = gap(&homogeneous(&x), &homogeneous(&y));
    let equilibrate = |x: &[Cell]| {
        x.iter()
            .map(|c| Cell { a: S, b: S, ..*c })
            .collect::<Vec<_>>()
    };
    let eq = gap(&equilibrate(&x), &equilibrate(&y));
    let e = ex.max(ey);
    let rad = 10. * 24_f64.sqrt() * (30. * e).sinh();
    println!("{seed}\t{n}\t{k}\t{l}\t{a:.12}\t{d:.12}\t{:.3e}\t{:.3e}\t{e:.3e}\t{rad:.3e}\t{actual:.9}\t{eq:.9}\t{erase:.3e}",(u.a+u.m-v.a-v.m).abs(),(u.m-v.m).abs());
}
fn main() {
    println!("seed\tside\ttrialsA\ttrialsB\tdoseA\tdoseB\tbudget_gap\tmineral_gap\tmax_E\tdrift_bound\tsignal\tunif_liquid\tunif_mineral");
    for s in std::env::args().skip(1) {
        let n = s.parse().unwrap();
        check(n, 17);
    }
}
