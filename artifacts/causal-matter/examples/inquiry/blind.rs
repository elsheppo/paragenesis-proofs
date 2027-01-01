//! Sealed challenge. The experiment runner alone receives these schedules.
//! The order and matched pairs are specified in BLIND.md.

use causal_matter::mineral::{Pulse, Water};

const OTHER_CUBE: u64 = 3856;

// Frozen panel of bath recipes. All concentrations are integer sixteenths.
const PANEL: [[u8; 3]; 24] = [
    [8, 14, 8],
    [9, 2, 6],
    [12, 16, 8],
    [10, 10, 12],
    [16, 8, 12],
    [1, 1, 7],
    [11, 1, 9],
    [4, 6, 6],
    [7, 15, 6],
    [14, 4, 15],
    [12, 6, 10],
    [12, 7, 15],
    [2, 8, 5],
    [8, 9, 9],
    [5, 3, 16],
    [16, 13, 9],
    [10, 12, 16],
    [12, 2, 13],
    [7, 12, 6],
    [1, 11, 9],
    [9, 16, 12],
    [1, 2, 9],
    [10, 9, 3],
    [4, 9, 12],
];

fn water(a: u8, b: u8, t: u8) -> Option<Water> {
    Some(Water {
        a: f64::from(a) / 16.0,
        b: f64::from(b) / 16.0,
        t: f64::from(t) / 16.0,
    })
}

fn series(dt: f64, steps: usize, at: impl Fn(usize, usize, usize) -> Option<Water>) -> Vec<Pulse> {
    (0..steps)
        .map(|step| Pulse {
            duration: dt,
            baths: std::array::from_fn(|port| at(step, port / 4, port % 4)),
        })
        .collect()
}

pub fn cases(dt: f64) -> (u64, Vec<Vec<Pulse>>, Vec<Vec<Pulse>>) {
    assert!(dt.is_finite() && dt > 0.0);

    // Swap diagonals on both y faces. The same hot quadrants now meet
    // at most in pairs at cube corners, instead of three at a corner.
    let corners = |swap: bool| {
        series(dt, 4, |step, face, q| {
            if step == 3 {
                return None;
            }
            let shift = if swap && face / 2 == 1 { 3 } else { 0 };
            match q ^ shift ^ [0, 3, 0][step] {
                0 => water(16, 16, 15),
                1 => water(1, 14, 0),
                2 => water(15, 2, 3),
                _ => None,
            }
        })
    };

    // Exchange the order of two asymmetric fronts, then condition identically.
    let fronts = |first: usize| {
        series(dt, 4, |step, face, _| match step {
            0 | 1 => match (step ^ first, face) {
                (0, 0 | 3) => water(16, 1, 14),
                (1, 1 | 4) => water(2, 16, 1),
                _ => None,
            },
            2 if face == 5 => water(9, 12, 6),
            _ => None,
        })
    };

    // Only the passive label changes. Its total is fixed even per open face.
    let label = |flip: usize| {
        series(dt, 4, |step, face, q| {
            if (face + step).is_multiple_of(3) {
                return None;
            }
            let rich = (q + step + face) % 2;
            let dye = [0, 16][rich ^ flip];
            if rich == 1 {
                water(16, 13, dye)
            } else {
                water(4, 8, dye)
            }
        })
    };

    // Fixed heterogeneity versus translation of the entire panel each step.
    let mosaic = |stride: usize| {
        series(dt, 4, |step, face, q| {
            let [a, b, t] = PANEL[(4 * face + q + step * stride) % PANEL.len()];
            water(a, b, t)
        })
    };

    // Fresh undersaturated baths are a mass sink. A closed wall is not.
    let soak = |rinse: bool| {
        series(dt, 4, |step, _, _| {
            if step < 2 {
                water(16, 16, 8)
            } else if rinse {
                water(0, 0, 0)
            } else {
                None
            }
        })
    };

    let sparse = |feed: bool| {
        series(dt, 4, |step, face, q| {
            if feed && (step, face, q) == (3, 4, 2) {
                water(14, 16, 16)
            } else {
                None
            }
        })
    };

    let histories = vec![
        corners(false),
        corners(true),
        fronts(0),
        fronts(1),
        label(0),
        label(1),
        mosaic(0),
        mosaic(7),
        soak(false),
        soak(true),
        sparse(false),
        sparse(true),
    ];

    let rinse = |dye| series(dt, 3, |_, _, _| water(0, 0, dye));
    let chase = |first: usize| {
        series(dt, 3, |step, face, q| {
            if step == 2 {
                return if face == 0 { water(0, 0, 0) } else { None };
            }
            match (step ^ first, face, q) {
                (0, 2 | 5, 0 | 3) => water(16, 0, 1),
                (1, 3 | 4, 1 | 2) => water(0, 16, 16),
                _ => None,
            }
        })
    };
    let turn = series(dt, 3, |step, face, q| {
        let axis = [2, 0, 1][step];
        match ((face / 2 + 3 - axis) % 3, face % 2, (q + step) % 4) {
            (0, 0, 0 | 1) => water(15, 14, 4),
            (0, 1, 2 | 3) => water(2, 1, 15),
            (1, 0, 1) => water(16, 0, 16),
            (2, 1, 1) => water(0, 16, 0),
            _ => None,
        }
    });
    let futures = vec![
        series(dt, 3, |_, _, _| None),
        rinse(0),
        chase(0),
        chase(1),
        rinse(16),
        turn,
    ];
    (OTHER_CUBE, histories, futures)
}

#[cfg(test)]
mod tests {
    use super::*;

    type Row = [Option<[u8; 3]>; 24];
    type Set = Vec<Vec<Row>>;

    fn recipe(w: Water) -> [u8; 3] {
        [w.a, w.b, w.t].map(|x| {
            assert!((0.0..=1.0).contains(&x));
            let n = (16.0 * x) as u8;
            assert_eq!(x.to_bits(), (f64::from(n) / 16.0).to_bits());
            n
        })
    }

    fn fixture(dt: f64) -> (u64, Set, Set) {
        let (seed, h, f) = cases(dt);
        let read = |run: Vec<Pulse>| {
            run.into_iter()
                .map(|p| {
                    assert_eq!(p.duration.to_bits(), dt.to_bits());
                    p.baths.map(|v| v.map(recipe))
                })
                .collect()
        };
        (
            seed,
            h.into_iter().map(read).collect(),
            f.into_iter().map(read).collect(),
        )
    }

    #[test]
    fn replay_and_shape() {
        let sample = fixture(0.125);
        assert!(sample == fixture(0.125) && sample == fixture(0.0625));
        let (seed, h, f) = sample;
        assert!(seed != 17 && seed < 10_000);
        assert!(h.len() == 12 && h.iter().all(|s| s.len() == 4));
        assert!(f.len() == 6 && f.iter().all(|s| s.len() == 3));
        for runs in [&h, &f] {
            for (i, run) in runs.iter().enumerate() {
                assert!(!runs[..i].contains(run));
            }
        }
        assert!(f[0].iter().flatten().all(Option::is_none));
        assert!(f[1..]
            .iter()
            .all(|s| s.iter().flatten().any(Option::is_some)));
    }

    #[test]
    fn spatial_and_temporal_matches() {
        let (_, h, f) = fixture(1.0);
        for (i, width) in [(0, 4), (6, 24)] {
            for (left, right) in h[i].iter().zip(&h[i + 1]) {
                for (a, b) in left.chunks(width).zip(right.chunks(width)) {
                    let (mut x, mut y) = (a.to_vec(), b.to_vec());
                    x.sort_unstable();
                    y.sort_unstable();
                    assert!(x == y);
                }
            }
        }
        for runs in [&h, &f] {
            let mut reversed = runs[2].clone();
            reversed.swap(0, 1);
            assert!(reversed == runs[3]);
        }
    }

    #[test]
    fn passive_and_null_matches() {
        let (_, h, f) = fixture(1.0);
        let chemistry = |row: &Row| row.map(|v| v.map(|[a, b, _]| [a, b]));
        for (left, right) in [(&h[4], &h[5]), (&f[1], &f[4])] {
            assert!(left.iter().map(chemistry).eq(right.iter().map(chemistry)));
        }
        let dye = |face: &[Option<[u8; 3]>]| face.iter().flatten().map(|w| w[2]).sum::<u8>();
        for (left, right) in h[4].iter().zip(&h[5]) {
            assert!(left.chunks(4).map(dye).eq(right.chunks(4).map(dye)));
        }
        assert!(h[8][..2] == h[9][..2]);
        assert!(h[8][2..].iter().flatten().all(Option::is_none));
        assert!(h[9][2..].iter().flatten().all(|b| *b == Some([0; 3])));
        assert!(h[10].iter().flatten().all(Option::is_none));
        assert_eq!(h[11].iter().flatten().filter(|b| b.is_some()).count(), 1);
    }

    #[test]
    fn invalid_duration_rejected() {
        for dt in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(std::panic::catch_unwind(|| cases(dt)).is_err());
        }
    }
}
