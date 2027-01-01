//! Distinct unknown initial widths, proportional sweep and common end stores.
//! See BUNDLE.md. The numerical reader supports six full cubic shells.
use super::*;

#[derive(Clone, Copy, Debug)]
pub struct Report {
    pub area: R,
    pub inventory: R,
    pub deposit: [R; 6],
    pub height: [R; 6],
    pub trapped: R,
    pub gap: (f64, f64),
}
impl Report {
    pub fn clock(&self) -> Option<usize> {
        if self.gap.0 >= 0. {
            Some(4)
        } else if self.gap.1 < 0. {
            Some(5)
        } else {
            None
        }
    }
}
pub struct Bundle(Kernel);
impl Default for Bundle {
    fn default() -> Self {
        Self(Kernel::new(1.))
    }
}
impl Bundle {
    // Past is area times concentration, newest first.
    fn drain(&self, h0: R, past: &[R]) -> Report {
        let mut q = [R::default(); 6];
        let mut height = q;
        let mut h = h0;
        let lambda = self.0.held[0];
        let inventory = past
            .iter()
            .zip(self.0.held)
            .fold(R::default(), |s, (&p, m)| s.add(p.times(m)));
        let mut live = div(inventory, h0);
        let mut trapped = R::default();
        let mut solid = trapped;
        let mut gap = (0., 0.);
        for (t, drive) in [0., 0., 0., 64.375, 1., 0.].into_iter().enumerate() {
            let lag = |i: usize| self.0.same[i].add(self.0.far[i]);
            let mut release = div(
                past.iter()
                    .enumerate()
                    .fold(R::default(), |a, (j, &u)| a.add(u.times(lag(j + t + 1)))),
                h0,
            );
            for (j, &v) in q[..t].iter().enumerate() {
                release = release.add(v.times(lag(t - j)).scale(1. / 128.))
            }
            let prev = if t > 0 {
                q[t - 1].scale(1. / 128.)
            } else {
                R::default()
            };
            let c = div(
                prev.add(R::point(drive)).add(h.times(release)),
                R::point(129.).add(h.times(lambda)),
            );
            q[t] = c.scale(128.);
            solid = solid.add(q[t]);
            if t == 3 {
                let load = h0.scale(64.);
                gap = (
                    (solid.lo - load.hi).next_down(),
                    (solid.hi - load.lo).next_up(),
                );
            }
            live = excess(live.add(c.times(lambda)), release);
            let step = q[t].scale(1. / 64.);
            trapped = trapped.add(cap(step, h).times(live));
            h = excess(h, step);
            height[t] = h;
            let balance = h.times(live).add(solid).add(c).add(trapped);
            let supplied = inventory.add(R::point(match t {
                0..=2 => 0.,
                3 => 64.375,
                _ => 65.375,
            }));
            assert!(balance.lo <= supplied.hi && balance.hi >= supplied.lo)
        }
        Report {
            area: h0,
            inventory,
            deposit: q,
            height,
            trapped,
            gap,
        }
    }
    /// Equal geometry and exact initial inventory. The older history
    /// shifts one full pulse one tick back and reduces the newest input.
    pub fn same_inventory(&self) -> [Report; 2] {
        let v = div(R::point(759455.), R::point(1000000.));
        let u = excess(v, div(self.0.held[1], self.0.held[0]));
        [self.drain(ONE, &[v]), self.drain(ONE, &[u, ONE])]
    }
    /// Fixed public pulses. Two different assignments of shell openings
    /// have the same total width and total mass on the cut.
    pub fn redistributed(&self) -> [Report; 2] {
        let frac = |n: f64, d: f64| div(R::point(n), R::point(d));
        let m = |i: usize| self.0.same[i].add(self.0.far[i]);
        let step = frac(1., 5000.);
        let first = step.times(div(m(2), m(1)));
        let base = [frac(355801686575., 1e14), frac(175., 1e5), frac(2375., 1e7)];
        [true, false].map(|plus| {
            let mut h = frac(989., 1000.);
            let past = std::array::from_fn::<_, 3, _>(|i| {
                let a = [first, first.add(step), step][i];
                let v = if plus == (i != 1) {
                    base[i].add(a)
                } else {
                    excess(base[i], a)
                };
                assert!(v.lo > 0. && v.hi < [0.01, 0.0035, 0.000475][i]);
                h = h.add(v);
                v
            });
            self.drain(h, &past)
        })
    }
    fn groups(&self, count: usize, mut opening_sum: impl FnMut(usize) -> R) -> Report {
        // Five ticks remain after the cut. Tick six is evaluated with
        // zero width. Limit to the available exact lag array.
        assert!((1..=TICKS - 6).contains(&count));
        let mut area = div(R::point(989.), R::point(1000.));
        let mut past = [R::default(); TICKS - 6];
        let mut w = div(ONE, R::point(100.));
        for (j, a) in past.iter_mut().take(count).enumerate() {
            *a = w.times(opening_sum(j));
            area = area.add(*a);
            w = div(w, R::point(20.));
        }
        self.drain(area, &past[..count])
    }
    /// Each supplied value is the lost fraction of one site aperture.
    pub fn bundle(&self, side: usize, loss: &[f64]) -> Report {
        assert_eq!(side.pow(3), loss.len());
        self.groups(side, |j| {
            loss[j.pow(3)..(j + 1).pow(3)]
                .iter()
                .fold(R::default(), |s, &x| {
                    assert!((0.0..=1.).contains(&x));
                    s.add(excess(ONE, R::point(x)))
                })
        })
    }
    /// Greedy digit order. Certify on both corners without relying on
    /// unknown suffixes. Inconclusive after the public bit budget is spent.
    pub fn read_bundle(
        &self,
        side: usize,
        cap: usize,
        mut bit: impl FnMut(usize, usize) -> bool,
    ) -> (usize, Option<usize>) {
        assert!((1..=TICKS - 6).contains(&side));
        let mut spent = 0;
        let mut next = vec![0; side];
        let mut depth = vec![0usize; side];
        let mut sums = vec![0u64; side];
        let mut room: Vec<_> = (0..side)
            .map(|j| (((j + 1).pow(3) - j.pow(3)) as u64) << 44)
            .collect();
        loop {
            // Per shell use the sums of prefix bounds, all exact integers.
            let evaluate = |upper: bool| {
                self.groups(side, |j| {
                    let total = (((j + 1).pow(3) - j.pow(3)) as u64) << 44;
                    let v = total - sums[j] - if upper { room[j] } else { 0 };
                    R::point(v as f64 / (1u64 << 44) as f64)
                })
                .clock()
            };
            let a = evaluate(false);
            let b = evaluate(true);
            if a == b && a.is_some() {
                return (spent, a);
            }
            if spent >= cap {
                return (spent, None);
            }
            let j = (0..side)
                .min_by_key(|&l| (1u128 << depth[l]) * 20u128.pow(l as u32))
                .unwrap();
            if depth[j] >= 44 {
                return (spent, None);
            }
            let i = j.pow(3) + next[j];
            let unit = 1u64 << (43 - depth[j]);
            if bit(i, depth[j] + 1) {
                sums[j] += unit
            }
            room[j] -= unit;
            spent += 1;
            next[j] += 1;
            if j.pow(3) + next[j] == (j + 1).pow(3) {
                depth[j] += 1;
                next[j] = 0
            }
        }
    }
}
