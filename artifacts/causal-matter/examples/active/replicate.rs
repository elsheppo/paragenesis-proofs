use causal_matter::mineral::Pulse;
#[path = "long.rs"]
mod developments;
#[path = "../skip/replicate_blind.rs"]
mod fresh;
pub fn protocol(i: usize) -> (u64, Vec<Pulse>) {
    if i < 300 {
        return developments::protocol(i);
    }
    assert!((0..fresh::CASES).contains(&(i - 300)));
    fresh::protocol(i - 300)
}
