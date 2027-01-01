//! Common inputs and observables only. Transport and integration are independent.
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
pub struct Case {
    pub lengths: [f64; 2],
    pub gap: f64,
    pub switch: f64,
    pub initial: f64,
    pub fast: f64,
    pub slow: f64,
    pub supply: f64,
    pub sink: f64,
    pub counts: [usize; 2],
    pub depths: [f64; 2],
}

impl Default for Case {
    fn default() -> Self {
        Self {
            lengths: [30., 24.],
            gap: 15.,
            switch: 11.,
            initial: 15.,
            fast: 3.,
            slow: 35.,
            supply: 4.,
            sink: 2.,
            counts: [8, 8],
            depths: [1., 1.],
        }
    }
}
impl Case {
    pub fn validate(&self) {
        for x in [
            self.lengths[0],
            self.lengths[1],
            self.gap,
            self.switch,
            self.initial,
            self.fast,
            self.slow,
            self.supply,
            self.sink,
            self.depths[0],
            self.depths[1],
        ] {
            assert!(x.is_finite() && x > 0.);
        }
        assert!(self.switch < self.gap && self.fast < self.slow);
        assert!(self.counts != [0, 0] && self.counts.iter().all(|&n| n <= 65536));
    }
    pub fn volume(&self) -> f64 {
        (0..2)
            .filter(|&i| self.counts[i] > 0)
            .map(|i| self.gap * self.lengths[i] * self.depths[i])
            .sum()
    }
}
#[derive(Clone, Copy, Debug, Default, Serialize, Deserialize, PartialEq)]
pub struct Summary {
    pub end: f64,
    pub first: f64,
    pub b: f64,
    pub feed: f64,
    pub seals: [f64; 4],
    pub bands: [f64; 4],
}
