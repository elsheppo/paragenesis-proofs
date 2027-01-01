//! A posteriori mineral activity on disjoint intervals selected after pricing.
//! The ordinary solution is not an argument. See ACTIVITY.md.
#[derive(Clone, Copy, Debug, Default)]
pub struct Bounds {
    pub uncertainty: f64,
    pub net: f64,
    pub absolute: f64,
    pub spread: f64,
}

pub fn moments(x: &[f64], uncertainty: f64) -> Bounds {
    let h = 1. / x.len() as f64;
    let mean = x.iter().sum::<f64>() * h;
    let l1 = x.iter().map(|z| z.abs()).sum::<f64>() * h;
    let mad = x.iter().map(|z| (z - mean).abs()).sum::<f64>() * h;
    Bounds {
        uncertainty,
        net: mean - uncertainty,
        absolute: (l1 - uncertainty).max(0.),
        spread: 0.5 * (mad - uncertainty).max(0.),
    }
}

#[derive(Default)]
pub struct Movement {
    pub field: Vec<f64>,
    pub extra: usize,
    pub selected: usize,
    pub runs: usize,
    pub discarded: bool,
    last: Option<f64>,
    sum: f64,
}

impl Movement {
    pub fn new(n: usize) -> Self {
        Self {
            field: vec![0.; n.pow(3)],
            extra: n.pow(3) + 24,
            ..Self::default()
        }
    }
    fn close(&mut self) {
        if let Some(e) = self.last.take() {
            self.sum += e;
        }
    }
    pub fn record(
        &mut self,
        span: usize,
        stage_count: usize,
        trials: usize,
        from: (&[[f64; 4]], f64),
        to: (&[[f64; 4]], f64),
    ) -> bool {
        // Debit an additional entire scan for this measurement. Only retain
        // strictly profitable blocks after its cost. 256 scalar charges also
        // cover the selection logic on the blocks we pass over.
        let cells = self.field.len();
        let price =
            (cells + 24) * (2 * stage_count + 2 + 7 * trials) + 256 * (stage_count + trials);
        self.extra += 256;
        if span * cells <= price + cells + 24 + 256 {
            self.close();
            return false;
        }
        if self.last.is_none() {
            self.sum += from.1;
            self.runs += 1;
        }
        self.last = Some(to.1);
        self.extra += cells + 24;
        self.selected += span;
        for ((z, a), b) in self.field.iter_mut().zip(from.0).zip(to.0) {
            *z += 4. * (b[3] - a[3]);
        }
        true
    }
    pub fn finish(&mut self, rejected: bool) -> Bounds {
        self.close();
        self.discarded = rejected;
        self.extra += 3 * (self.field.len() + 24) + 256;
        if rejected {
            self.selected = 0;
            self.runs = 0;
            self.field.fill(0.);
            return Bounds::default();
        }
        moments(&self.field, 8f64.sqrt() * self.sum)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exhaustive_data_dependent_selection() {
        // Eight equal volumes. Negative increments, zero errors, abrupt
        // selection changes and an intentionally inaccurate middle state.
        let x = |a: usize, b: usize| ((a * 11 + b * 7 + a * b) % 19) as f64 / 80.;
        let estimate = |a: usize| {
            (0..8)
                .map(|j| {
                    let error = ((a * 53 + j * 23 + a * j) % 15) as f64 / 1e5;
                    [0., 0., 0., x(a, j) + error]
                })
                .collect::<Vec<_>>()
        };
        let e = |a: usize| {
            (estimate(a)
                .iter()
                .enumerate()
                .map(|(j, y)| (y[3] - x(a, j)).powi(2))
                .sum::<f64>()
                / 4.)
                .sqrt()
        };
        for mask in 0..1024 {
            let mut w = Movement::new(2);
            let mut real = vec![0.; 8];
            let mut naive = 0.;
            for j in 0..10 {
                let use_it = mask & (1 << j) != 0;
                let before = estimate(j);
                let after = estimate(j + 1);
                assert_eq!(
                    use_it,
                    w.record(
                        if use_it { 4096 } else { 2 },
                        30,
                        1,
                        (&before, e(j)),
                        (&after, e(j + 1))
                    )
                );
                if use_it {
                    naive += e(j) + e(j + 1);
                    for (i, y) in real.iter_mut().enumerate() {
                        *y += 4. * (x(j + 1, i) - x(j, i));
                    }
                }
            }
            let y = w.finish(false);
            let z = moments(&real, 0.);
            assert!(
                y.net <= z.net + 1e-13
                    && y.absolute <= z.absolute + 1e-13
                    && y.spread <= z.spread + 1e-13
            );
            assert!(y.uncertainty <= 8f64.sqrt() * naive + 1e-13);
            let rms = (real
                .iter()
                .zip(&w.field)
                .map(|(p, q)| (p - q).powi(2))
                .sum::<f64>()
                / 8.)
                .sqrt();
            assert!(rms <= y.uncertainty + 1e-13);
            if mask == 1023 {
                assert_eq!(w.runs, 1);
                assert!(y.uncertainty < naive);
            }
        }
    }
    #[test]
    fn failed_attempt_loses_credit_and_keeps_cost() {
        let mut w = Movement::new(32);
        let a = vec![[0.; 4]; 32usize.pow(3)];
        let b = vec![[0.1; 4]; a.len()];
        assert!(w.record(128, 16, 1, (&a, 0.), (&b, 0.0001)));
        let price = w.extra;
        let z = w.finish(true);
        assert!(w.selected == 0 && w.runs == 0 && z.absolute == 0. && w.extra > price);
        assert_eq!(w.field, a.iter().map(|v| v[3]).collect::<Vec<_>>());
    }
}

/// Lower bound on the fraction whose net selected change exceeds tau.
/// Using only a fixed menu of penalties avoids sorting material in the solver.
pub fn coverage(z: &[f64], u: f64, tau: f64) -> f64 {
    assert!(!z.is_empty() && u.is_finite() && u >= 0. && tau.is_finite());
    let mut result = 0.0_f64;
    for j in 4..=13 {
        let inv = (1u32 << j) as f64;
        let score = z
            .iter()
            .map(|x| ((x - tau) * inv).clamp(0., 1.).powi(2))
            .sum::<f64>();
        result = result.max(score / z.len() as f64 - (u * inv).powi(2));
    }
    result
}

#[cfg(test)]
mod count_tests {
    use super::*;
    #[test]
    fn dual_recovers_integer_optimum_and_grid_is_conservative() {
        // Exact integer squares, repeated distances, equality at the threshold,
        // empty positive set, zero budget and an overspent budget.
        for id in 0..1024 {
            let z: Vec<f64> = (0..5)
                .map(|j| (f64::from((id >> (2 * j)) & 3) - 1.) / 128.)
                .collect();
            let d: Vec<i32> = z
                .iter()
                .map(|x| (128. * x.max(0.)).powi(2) as i32)
                .collect();
            for budget in 0..=21 {
                let mut best = 5;
                for mask in 0..32 {
                    let mut remain = 0;
                    let mut cost = 0;
                    for (j, &x) in d.iter().enumerate() {
                        if mask & (1 << j) != 0 {
                            cost += x;
                        } else if x > 0 {
                            remain += 1;
                        }
                    }
                    if cost <= budget {
                        best = best.min(remain);
                    }
                }
                let count = d
                    .iter()
                    .filter(|x| **x > 0)
                    .map(|&p| {
                        let q = d.iter().map(|&v| v.min(p)).sum::<i32>() - budget;
                        (q.max(0) + p - 1) / p
                    })
                    .max()
                    .unwrap_or(0);
                assert_eq!(count, best);
                let frac = coverage(&z, (f64::from(budget) / 5.).sqrt() / 128., 0.);
                assert!(frac >= 0. && 5. * frac <= f64::from(best) + 1e-10);
                assert!(5. * frac > f64::from(best) - 1. - 1e-12);
            }
        }
    }
}
