//! Independent onset controls with the previously frozen multiple-pulse solver.
#[allow(dead_code)]
#[path = "skip_jump.rs"]
mod experiment;
#[expect(clippy::field_reassign_with_default, reason = "sealed source bytes")]
#[path = "skip/onset.rs"]
mod onset;

fn main() {
    experiment::header();
    for arg in std::env::args().skip(1) {
        let n = arg.parse().unwrap();
        for i in 0..onset::CASES {
            let (seed, ps) = onset::protocol(i);
            experiment::report(n, i, seed, &ps, false);
        }
    }
}
