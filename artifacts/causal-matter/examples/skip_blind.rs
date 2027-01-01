//! Runs every sealed schedule with the unchanged predictor and scorer.
#[rustfmt::skip] // Keep the original sealed bytes, including the import order.
#[path = "skip/blind.rs"]
mod blind;
#[allow(dead_code)]
#[path = "skip.rs"]
mod production;

fn main() {
    production::header();
    for arg in std::env::args().skip(1) {
        let n = arg.parse().unwrap();
        for i in 0..blind::CASES {
            let (seed, ps) = blind::protocol(i);
            production::trial(n, i, seed, &ps, "auto");
        }
    }
}
