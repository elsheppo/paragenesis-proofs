//! The entire blind entry point. No case-specific settings.
#[path = "inquiry/blind.rs"]
mod blind;
#[path = "inquiry/codec.rs"]
mod codec;
#[path = "inquiry/score.rs"]
mod score;
fn main() {
    let (hidden, past, next) = blind::cases(0.06);
    score::run([17, hidden], &past, &next);
}
