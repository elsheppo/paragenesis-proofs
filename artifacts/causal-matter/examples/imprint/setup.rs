//! A closed specimen forgets liquid gradients. Does it forget the write pattern?
use causal_matter::mineral::{Cell, Model, Pulse, Water, BATH_VOLUME, PATCHES};
pub const S: f64 = 0.15;
pub fn drive(value: impl Fn(usize) -> f64, tag: f64, duration: f64) -> Pulse {
    Pulse {
        duration,
        baths: std::array::from_fn(|p| {
            Some(Water {
                a: value(p),
                b: value(p),
                t: tag,
            })
        }),
    }
}
pub fn probe(model: &Model, cells: &[Cell]) -> [f64; PATCHES] {
    let mut x = cells.to_vec();
    let r = model.advance(&mut x, &drive(|_| S, 1., 0.06));
    r.flux.map(|v| v.t / BATH_VOLUME)
}
pub fn amount(x: &[Cell]) -> f64 {
    x.iter().map(|c| (c.a - S).abs()).sum()
}
pub fn bath(pattern: usize, dose: f64) -> Pulse {
    drive(
        |p| {
            if ((pattern >> (p / 8 * 4 + p % 4)) & 1) == (p / 4) % 2 {
                dose
            } else {
                S
            }
        },
        0.,
        0.06,
    )
}
pub fn write(model: &Model, base: &[Cell], pattern: usize, dose: f64) -> Vec<Cell> {
    let mut x = base.to_vec();
    model.advance(&mut x, &bath(pattern, dose));
    x
}
pub fn warm(model: &Model) -> Vec<Cell> {
    let mut x = model.initial();
    for _ in 0..12 {
        model.advance(&mut x, &drive(|_| S, 0., 0.20));
    }
    x
}
