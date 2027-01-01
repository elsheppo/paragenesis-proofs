//! Score every independent preload. Both rules are applied to every trial.
#[allow(dead_code)]
#[path = "skip_preparation.rs"]
mod experiment;
#[path = "skip/preload.rs"]
mod preload;

fn main() {
    experiment::header();
    for a in std::env::args().skip(1) {
        let n = a.parse().unwrap();
        for guard in [false, true] {
            for case in 0..preload::CASES {
                let (seed, ps) = preload::protocol(case);
                experiment::trial(n, case, seed, &ps, guard);
            }
        }
    }
}
