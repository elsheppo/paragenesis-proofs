//! Public controls and prior cases. Negative space in these feeds is reflective.
use causal_matter::mineral::{Pulse, Water};
#[path = "../skip/enduring_blind.rs"]
mod fresh;
#[path = "drives.rs"]
mod prior;
pub fn protocol(id: usize) -> (u64, Vec<Pulse>) {
    if id >= 200 {
        assert!(id - 200 < fresh::CASES);
        return fresh::protocol(id - 200);
    }
    if id >= 100 {
        return prior::protocol(id);
    }
    let seed = 391229 + id as u64 * 14000789;
    if id >= 10 {
        assert!(id < 18);
        let variant = id - 10;
        let first = Pulse {
            duration: 0.149,
            baths: std::array::from_fn(|j| {
                Some(Water {
                    a: 0.52 + 0.02 * ((j + 2) % 4) as f64,
                    b: 0.57 + 0.03 * ((j + 1) % 3) as f64,
                    t: 0.3 + 0.17 * (j % 5) as f64,
                })
            }),
        };
        let duration = [0.011, 0.018, 0.012, 0.016, 0.021, 0.025, 0.031, 0.054][variant];
        let next = Pulse {
            duration,
            baths: std::array::from_fn(|j| {
                let (a, b, t) = match variant {
                    0 => return None,
                    1 => (0.3, 0.29, 0.5),
                    2 if j != 0 => return None,
                    2 => (0.12, 0.52, 0.12),
                    3 => (0.42, 0.53, 1.),
                    4 => (0., 0., 0.),
                    5 if j / 4 % 2 == 0 => (0.73, 0., 1.),
                    5 => (0., 0.91, 0.),
                    6 => (0.8, 0.83, 0.5),
                    _ => (1., 1., 1.),
                };
                Some(Water { a, b, t })
            }),
        };
        return (seed, vec![first, next]);
    }
    let mut p = vec![];
    if id >= 5 {
        let (_, mut ps) = prior::protocol(id % 5 + 1);
        ps[0].duration = 0.059;
        p.push(ps[0]);
    }
    let duration = [0.34, 0.41, 0.49, 0.38, 0.52][id % 5];
    p.push(Pulse {
        duration,
        baths: std::array::from_fn(|j| {
            let t = ((j * 5 + id) % 9) as f64 / 8.;
            let (a, b) = match id % 5 {
                0 => (1., 0.97 - 0.2 * t),
                1 if j / 4 % 2 == 0 => (1., 0.01),
                1 => (0., 0.82 + 0.17 * t),
                2 if j % 3 == 1 => return None,
                2 => (0.45 + 0.54 * t, 0.91 - 0.51 * t),
                3 if j < 7 => (1., 0.),
                3 if j >= 17 => (0., 1.),
                3 => return None,
                _ => (0.32 + 0.18 * t, 0.54 - 0.23 * t),
            };
            Some(Water { a, b, t })
        }),
    });
    (seed, p)
}
