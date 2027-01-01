use causal_matter::mineral::Pulse;
#[path = "../skip/reproduce_blind.rs"]
mod fresh;
#[path = "replicate.rs"]
mod previous;
#[path = "../skip/falsify_blind.rs"]
mod reserve;
pub fn protocol(i: usize) -> (u64, Vec<Pulse>) {
    if i < 400 {
        return previous::protocol(i);
    }
    if i >= 500 {
        assert!((0..reserve::CASES).contains(&(i - 500)));
        return reserve::protocol(i - 500);
    }
    assert!((0..fresh::CASES).contains(&(i - 400)));
    fresh::protocol(i - 400)
}
