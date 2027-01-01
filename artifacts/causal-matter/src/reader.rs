//! Pure random access to subpatches of a retained surface history.
//! The reader takes a proof and addresses only. See READER.md.
use crate::{
    carpet::Carpet,
    certificate::{Proof, Range},
};

#[derive(Clone, Copy, Debug)]
pub struct Patch {
    /// Fraction of this site's modeled reactive area.
    pub area: f64,
    /// Intrinsic kinetic coefficient at the addressed leaf.
    pub k: f64,
    /// Cumulative absorbed amount at the end of the requested tick.
    pub uptake: Range,
}

impl Proof {
    /// Read a leaf along its unique path. Tick zero is the initial state.
    /// A discarded site has no answer starting with its first pruned tick.
    /// Captured sites in a retained history keep their terminal uptake.
    pub fn patch(&self, site: usize, index: u64, tick: usize) -> Option<Patch> {
        if tick >= self.right_mass.len()
            || tick >= *self.first_pruned.get(site)?
            || index >= (1u64 << self.levels)
        {
            return None;
        }
        let row = self.exposure.get(site)?;
        let end = row.partition_point(|&(t, _)| t <= tick);
        let dose = row[..end].last().map_or(Range::default(), |&(_, x)| x);
        let (area, k) = Carpet::new(self.seed, site, self.levels).leaf(index);
        // Permit the difference between multiplying weights down one path
        // and the full site's recursively rounded sum. See READER.md.
        let pad = 128. * f64::EPSILON * f64::from(self.levels + 1);
        let weight = area * (k / (1. + k));
        let factor = Range {
            lo: (weight * (1. - pad)).next_down(),
            hi: (weight * (1. + pad)).next_up(),
        };
        Some(Patch {
            area,
            k,
            uptake: dose.times(factor),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::certificate::Request;
    use crate::certificate::SurfaceBound;
    use crate::reactor::{Case, World};
    use rayon::prelude::*;

    fn request(levels: u32, downstream: bool) -> Request {
        Request {
            start: 4,
            sharp: true,
            method: SurfaceBound::Variance,
            downstream,
            ..Request::new(levels)
        }
    }

    #[test]
    fn uptake_closes_against_full_reactor_at_every_site() {
        let w = World::new(Case::new(3));
        let proof = w.certify(request(8, false)).unwrap();
        let h = w.full(proof.levels);
        assert_eq!(proof.events, h.events);
        let mut count = 0;
        let mut worst = 0f64;
        let mut widest = 0f64;
        let mut records = 0;
        let leaf_count = 1u64 << proof.levels;
        for (i, row) in proof.exposure.iter().enumerate() {
            let mut dose = 0.;
            let mut retained = row.iter();
            for (t, f) in h.frames.iter().enumerate() {
                if f.front.q[i] > 0. {
                    dose += f.front.q[i] * f.c[i];
                    let &(tick, interval) = retained.next().unwrap();
                    assert_eq!(tick, t + 1);
                    assert!(interval.contains(dose));
                    records += 1;
                }
                let index = (i as u64 * 199 + t as u64 * 11) % leaf_count;
                let read = proof.patch(i, index, t + 1).unwrap();
                let actual = dose * read.area * (read.k / (1. + read.k));
                assert!(read.uptake.contains(actual));
            }
            assert!(retained.next().is_none());
            let mut total = Range::default();
            let (mut area, mut mean, mut flux) = (0., 0., 0.);
            for j in 0..leaf_count {
                let p = proof.patch(i, j, w.case.steps).unwrap();
                let actual = dose * p.area * (p.k / (1. + p.k));
                assert!(p.uptake.contains(actual));
                total = total.add(p.uptake);
                area += p.area;
                mean += p.area * p.k;
                flux += actual;
                count += 1;
            }
            assert!((area - 1.).abs() < 1e-13);
            assert!((mean - 1.).abs() < 1e-13);
            assert!(total.contains(h.absorbed[i]));
            widest = widest.max(total.width());
            worst = worst.max((flux - h.absorbed[i]).abs());
        }
        assert!(worst < 1e-12);
        assert!(widest < 0.001);
        for e in &h.events {
            let at = proof.patch(e.site, 13, e.tick).unwrap();
            let end = proof.patch(e.site, 13, w.case.steps).unwrap();
            assert_eq!(bits(at), bits(end));
        }
        eprintln!("all {count} leaf reads, {records} exposure records, worst site mass error {worst:e}, widest summed interval {widest:e}");
    }

    fn bits(p: Patch) -> [u64; 4] {
        [p.area, p.k, p.uptake.lo, p.uptake.hi].map(f64::to_bits)
    }

    #[test]
    fn proof_alone_answers_parallel_and_reverse_reads_at_level_32() {
        let proof = World::new(Case::new(3))
            .certify(request(32, false))
            .unwrap();
        assert_eq!(proof.passes, 1);
        assert!(proof.depth.iter().all(|&d| d == 4));
        let active = proof
            .exposure
            .iter()
            .enumerate()
            .filter_map(|(i, row)| (!row.is_empty()).then_some(i))
            .collect::<Vec<_>>();
        let read = |j: usize| {
            let i = active[107 * j % active.len()];
            let index = (j as u32).wrapping_mul(0x9e3779b9) as u64;
            let tick = j % proof.right_mass.len();
            let p = proof.patch(i, index, tick).unwrap();
            let sibling = proof.patch(i, index ^ 1, tick).unwrap();
            let distant = proof.patch(i, index ^ (1u64 << 31), tick).unwrap();
            assert!((p.k - sibling.k).abs() <= 0.9 * 0.35f64.powi(31) + 4e-16);
            (bits(p), (p.k - distant.k).abs())
        };
        let count = 8192;
        let forward = (0..count).map(read).collect::<Vec<_>>();
        let mut reverse = (0..count)
            .into_par_iter()
            .rev()
            .map(read)
            .collect::<Vec<_>>();
        reverse.reverse();
        assert_eq!(forward, reverse);
        let separation = forward.iter().map(|(_, x)| x).sum::<f64>() / count as f64;
        assert!(separation > 0.1);
        let i = active[0];
        assert!(proof.patch(i, u64::from(u32::MAX), 0).is_some());
        assert!(proof.patch(i, 1u64 << 32, 0).is_none());
        assert!(proof.patch(i, 0, proof.right_mass.len()).is_none());
        assert!(proof.patch(proof.exposure.len(), 0, 0).is_none());
        eprintln!("L=32, {count} read triples, mean distant rate difference {separation}, {} formation patches",proof.patches);
    }

    #[test]
    fn pruned_history_stops_at_the_first_omitted_tick() {
        let w = World::new(Case::new(3));
        let proof = w.certify(request(8, true)).unwrap();
        let h = w.full(proof.levels);
        let mut lost = 0;
        let mut nonzero = 0;
        for (i, &stop) in proof.first_pruned.iter().enumerate() {
            let first = proof.patch(i, 0, 0).unwrap();
            assert_eq!((first.uptake.lo, first.uptake.hi), (0., 0.));
            assert!(proof.exposure[i].iter().all(|&(t, _)| t < stop));
            let mut dose = 0.;
            for (t, f) in h.frames.iter().enumerate() {
                let x = proof.patch(i, 103, t + 1);
                if t + 1 >= stop {
                    assert!(x.is_none());
                    lost += 1;
                } else {
                    dose += f.front.q[i] * f.c[i];
                    let p = x.unwrap();
                    assert!(p.uptake.contains(dose * p.area * (p.k / (1. + p.k))));
                }
            }
            if stop <= w.case.steps && dose > 0. {
                nonzero += 1;
                assert!(proof.patch(i, 103, stop - 1).unwrap().uptake.lo > 0.);
                assert!(proof.patch(i, 103, stop).is_none());
            }
        }
        assert!(lost > 0 && nonzero > 0);
        assert_eq!(lost, proof.ignored_ticks);
        eprintln!("{lost} unavailable site ticks and {nonzero} truncated histories with nonzero prior uptake");
    }

    #[test]
    #[ignore = "scalar read cost at fixed observation depth"]
    fn addressed_read_cost() {
        use std::hint::black_box;
        use std::time::Instant;
        let world = World::new(Case::new(3));
        for levels in [8, 18, 32] {
            let proof = world.certify(request(levels, false)).unwrap();
            let active = proof
                .exposure
                .iter()
                .enumerate()
                .filter_map(|(i, row)| (!row.is_empty()).then_some(i))
                .collect::<Vec<_>>();
            let records: usize = proof.exposure.iter().map(Vec::len).sum();
            let reps = 1u32 << 19;
            let start = Instant::now();
            for j in 0..reps {
                let i = active[107 * j as usize % active.len()];
                let index = (j.wrapping_mul(0x9e3779b9) >> (32 - levels)) as u64;
                let tick = j as usize % proof.right_mass.len();
                black_box(black_box(&proof).patch(i, index, tick).unwrap());
            }
            let cost = start.elapsed().as_nanos() as f64 / f64::from(reps);
            eprintln!(
                "L={levels}, {reps} reads, {cost:.2} ns/read, {records} cumulative exposures"
            );
        }
    }
}
