//! Read an archived default case in a fresh process. The caller supplies
//! the trusted digest separately so another compatible seed cannot substitute.
use causal_matter::{
    history::{Accuracy, Engine},
    model::Case,
    section::Section,
};
use serde_json::json;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let path = args
        .next()
        .ok_or("expected history file, SHA-256 pin and model time")?;
    let hex = args.next().ok_or("missing trusted digest")?;
    if hex.len() != 64 || !hex.is_ascii() {
        return Err("expected 64 hexadecimal digits".into());
    }
    let mut pin = [0_u8; 32];
    for (i, x) in pin.iter_mut().enumerate() {
        *x = u8::from_str_radix(&hex[2 * i..2 * i + 2], 16)?;
    }
    let time: f64 = args.next().ok_or("missing model time")?.parse()?;
    if !(time >= 0. && time.is_finite()) {
        return Err("time must be finite and nonnegative".into());
    }
    let engine = Engine::new(Case::default(), Accuracy::default());
    let t = engine.restore_pinned(&std::fs::read(path)?, pin)?;
    let frame = engine.frame(&t, time);
    let mut wall = 0.;
    let sections: [_; 2] = std::array::from_fn(|i| {
        let section = Section::new(&engine, &t, i, time);
        let coverage = section.pixel(10., [-7.5, 7.5], [0., 1.]);
        wall += (1. - coverage[0]) * t.case.depths[i] * t.case.gap * t.case.lengths[i];
        let center: Vec<_> = (0..8)
            .map(|j| section.matter([10., 0., (j as f64 + 0.5) / 8.]))
            .collect();
        json!({"area_fractions":coverage,"center_age_band":center})
    });
    assert!((wall - frame.point.wall).abs() < 1e-9);
    println!(
        "{}",
        json!({"seed":t.seed,"requested_time":time,"history":frame.point,"sections":sections})
    );
    Ok(())
}
