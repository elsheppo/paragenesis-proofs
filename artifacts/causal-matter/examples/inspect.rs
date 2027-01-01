//! Package a portable, offline instrument. All cut samples and event frames
//! come from the Rust solver. Browser interaction only selects stored frames.
use causal_matter::{
    history::{Accuracy, Engine, Tape},
    model::Case,
    section::Section,
};
use serde_json::{json, Value};
use std::fs;

const H: usize = 320;
const PALETTE: [[u8; 3]; 6] = [
    [19, 64, 72],
    [108, 51, 45],
    [169, 92, 69],
    [218, 155, 116],
    [250, 222, 177],
    [248, 247, 239],
];
fn atlas(e: &Engine, t: &Tape, times: &[f64]) -> Vec<u8> {
    let width = 16 * times.len();
    let mut rgb = vec![0; 3 * H * width];
    for (index, &time) in times.iter().enumerate() {
        for f in 0..2 {
            let cut = Section::new(e, t, f, time);
            for row in 0..H {
                let y = |r: usize| 7.5 - 15. * r as f64 / H as f64;
                for lane in 0..8 {
                    let z = lane as f64 / 8.;
                    let p = cut.pixel(10., [y(row + 1), y(row)], [z, z + 0.125]);
                    let offset = 3 * (row * width + 16 * index + 8 * f + lane);
                    for c in 0..3 {
                        rgb[offset + c] = p
                            .iter()
                            .zip(PALETTE)
                            .map(|(w, v)| w * (v[c] as f64).powi(2))
                            .sum::<f64>()
                            .sqrt()
                            .round() as u8;
                    }
                }
            }
        }
    }
    let mut data = vec![];
    let mut png = png::Encoder::new(&mut data, width as u32, H as u32);
    png.set_color(png::ColorType::Rgb);
    png.set_depth(png::BitDepth::Eight);
    png.set_compression(png::Compression::Best);
    png.write_header().unwrap().write_image_data(&rgb).unwrap();
    data
}
fn main() {
    fs::create_dir_all("out").unwrap();
    let e = Engine::new(Case::default(), Accuracy::default());
    let mut records = Vec::<Value>::new();
    let mut pins = String::new();
    // Pick the first seed of each family using counts alone.
    for target in [[4, 4], [6, 6], [2, 2]] {
        let t = (0..10000)
            .map(|seed| e.grow(seed))
            .find(|t| t.fast == target)
            .unwrap();
        let (bytes, pin) = t.archive();
        let product = format!("history-{}.json", t.seed);
        let hex = pin.iter().map(|v| format!("{v:02x}")).collect::<String>();
        fs::write(format!("out/{product}"), &bytes).unwrap();
        pins.push_str(&format!("{hex}  {product}\n"));
        let mut times: Vec<f64> = (0..=242)
            .map(|j| j as f64 * 5.)
            .chain(t.events.iter().map(|v| v.time))
            .collect();
        times.sort_by(f64::total_cmp);
        times.dedup();
        let frames: Vec<_> = times
            .iter()
            .map(|&x| {
                let frame = e.frame(&t, x);
                let open: [usize; 2] = std::array::from_fn(|i| {
                    [t.fast[i], 8 - t.fast[i]]
                        .into_iter()
                        .enumerate()
                        .filter_map(|(j, n)| (frame.widths[i * 2 + j] > 0.).then_some(n))
                        .sum()
                });
                let active: [Vec<bool>; 2] = std::array::from_fn(|i| {
                    causal_matter::bridge::reveal(t.seed, i, 8, t.fast[i])
                        .into_iter()
                        .map(|fast| frame.widths[2 * i + usize::from(!fast)] > 0.)
                        .collect()
                });
                json!([x, frame.point.downstream, frame.point.wall, open, active])
            })
            .collect();
        println!(
            "seed {} count {:?} B {:.6} first {:.6} last {:.6}",
            t.seed, t.fast, t.summary.b, t.summary.first, t.summary.end
        );
        records.push(json!({"ledger":t,"frames":frames,"png":atlas(&e,&t,&times),"digest":hex}));
    }
    fs::write("out/SHA256SUMS", pins).unwrap();
    fs::write(
        "out/index.html",
        include_str!("../scripts/inspector.html")
            .replace("/*DATA*/", &serde_json::to_string(&records).unwrap()),
    )
    .unwrap();
}
