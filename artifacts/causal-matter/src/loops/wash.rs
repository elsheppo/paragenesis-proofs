//! Quasistatic capillary access from the center. The outside manifold
//! connects the *boundary* during the wash only. No mineral crosses it.
use super::{Point, Spec};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

#[derive(Debug, Default, Clone, PartialEq, Eq)]
pub struct Wash {
    pub marked: BTreeMap<Point, bool>,
    pub count: usize,
    pub overflow: bool,
}
impl Wash {
    /// A contact converts one local precursor. The reagent is sampled
    /// only after exploration, in canonical coordinate order.
    pub fn grow(
        s: Spec,
        wide: impl Fn(Point, usize) -> bool,
        mut contact: impl FnMut() -> bool,
    ) -> Self {
        s.validate();
        let mut seen = BTreeSet::from([s.center()]);
        let mut q = VecDeque::from([s.center()]);
        let mut wired = false;
        let overflow = || Self {
            overflow: true,
            ..Self::default()
        };
        while let Some(x) = q.pop_front() {
            if (0..s.dim).any(|j| x[j].abs_diff(s.n / 2) >= s.shell) {
                return overflow();
            }
            if !wired && x[..s.dim].iter().any(|&v| v == 0 || v + 1 == s.n) {
                if s.shell <= s.n / 2 {
                    return overflow();
                }
                wired = true;
                for j in 0..s.dim {
                    for a in 0..s.n {
                        for b in 0..if s.dim == 3 { s.n } else { 1 } {
                            for edge in [0, s.n - 1] {
                                let mut y = [0; 3];
                                y[j] = edge;
                                y[(j + 1) % s.dim] = a;
                                if s.dim == 3 {
                                    y[(j + 2) % 3] = b;
                                }
                                if seen.insert(y) {
                                    q.push_back(y);
                                }
                            }
                        }
                    }
                }
            }
            for d in 0..s.dim * 2 {
                if let Some(y) = s.neighbor(x, d) {
                    if !seen.contains(&y) && wide(x.min(y), d / 2) && seen.insert(y) {
                        q.push_back(y);
                    }
                }
            }
        }
        let mut result = Self::default();
        for x in seen {
            let a = contact();
            result.count += usize::from(a);
            result.marked.insert(x, a);
        }
        result
    }
    pub fn high(&self) -> bool {
        self.count * 2 > self.marked.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn shell_and_wire() {
        for dim in [2, 3] {
            let mut s = Spec {
                recurring: false,
                dim,
                n: 8,
                pulses: 2,
                hops: 8,
                wide: 0,
                shell: 8,
                reads: 2,
            };
            let w = Wash::grow(s, |_, _| false, || true);
            assert!(w.high() && w.count == 1);
            let w = Wash::grow(s, |_, _| true, || false);
            assert_eq!(w.marked.len(), s.volume());
            let w = Wash::grow(s, |_, j| j == 0, || true);
            assert_eq!(w.count, s.volume());
            s.shell = 2;
            assert!(Wash::grow(s, |_, _| true, || panic!()).overflow);
        }
    }
}
