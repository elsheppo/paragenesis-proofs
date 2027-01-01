use causal_matter::mineral::{Pulse, Water};
#[path = "../skip/active_blind.rs"]
mod active_blind;
#[path = "../skip/late.rs"]
mod late;
pub fn protocol(i: usize) -> (u64, Vec<Pulse>) {
    if i >= 100 {
        assert!(i - 100 < active_blind::CASES);
        return active_blind::protocol(i - 100);
    }
    if i >= 8 {
        assert!(i - 8 < late::CASES);
        return late::protocol(i - 8);
    }
    let (a, b, c) = match i {
        0 => (0.18, 0.12, 0.08),
        1 => (0.13, 0.08, 0.085),
        2 => (0.085, 0.09, 0.11),
        3 => (0.065, 0.115, 0.13),
        4 => (0.2, 0.16, 0.),
        5 => (0.22, 0.09, 0.),
        6 => (0.14, 0.16, 0.07),
        _ => (0.11, 0.095, 0.19),
    };
    let mut ps = vec![];
    for (j, duration) in [a, b, c].into_iter().enumerate() {
        if duration == 0. {
            continue;
        }
        ps.push(Pulse {
            duration,
            baths: std::array::from_fn(|p| {
                let e = (p + j) % 2 == 0;
                let [a, b, t] = match (i, j) {
                    (0, 0) => [1., 1., 0.],
                    (0, 1) => [0.9, 0.7, 1.],
                    (1, _) if e => [1., 0., 1.],
                    (1, _) => [0., 1., 0.],
                    (2, _) if p % 4 != j && p % 5 != 0 => return None,
                    (2, _) => [0.83, 0.71, 1.],
                    (3, _) if e => [0.85, 0.32, 1.],
                    (3, _) if j == 2 => [0.03, 0., 0.],
                    (3, _) => [0.34, 0.9, 0.],
                    (4, _) if p / 4 % 2 == j => [0.85, 0.91, 0.2],
                    (4, _) => [0., 0., 1.],
                    (5, _) if p > 1 => return None,
                    (5, 0) => [1., 0.8, 0.],
                    (5, _) => [0., 0., 1.],
                    (6, _) if j == 0 => [0.4, 0.35, 1.],
                    (6, _) if j == 1 => return None,
                    (7, _) if e => [1., 0.2, 0.5],
                    (7, _) => [0., 0.7, 0.],
                    _ => [0., 0., 0.],
                };
                Some(Water { a, b, t })
            }),
        });
    }
    (178291337 + i as u64 * 93463, ps)
}
