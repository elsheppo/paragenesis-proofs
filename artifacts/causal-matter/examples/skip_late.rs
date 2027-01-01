//! Runs the new nonlinear schedules with the frozen extrapolator and scorer.
#[allow(dead_code)]
#[path = "skip_future.rs"]
mod experiment;
#[path = "skip/late.rs"]
mod late;

fn main() {
    experiment::header();
    for arg in std::env::args().skip(1) {
        let n = arg.parse().unwrap();
        for i in 0..late::CASES {
            let (seed, ps) = late::protocol(i);
            experiment::trial(n, i, seed, &ps);
        }
    }
}
