//! One comparison per schedule, with the previously locked flux rule.
#[path = "skip/counterfeed.rs"]
mod counterfeed;
#[allow(dead_code)]
#[path = "skip_carry.rs"]
mod experiment;

fn main() {
    experiment::header();
    for a in std::env::args().skip(1) {
        let n = a.parse().unwrap();
        for id in 0..counterfeed::CASES {
            let (seed, ps) = counterfeed::protocol(id);
            experiment::trial(n, id, seed, &ps, false);
        }
    }
}
