//! Full-lattice comparator. Union-find pressure, gather updates, explicit
//! per-pulse release buckets and full snapshots. No window or ledger calls.
use super::{wash::Wash, Cell, Clock, Epoch, Field, Ledger, Point, Site, Spec, MAX_H, MAX_T};
use crate::create::tape::TestCoins;

pub struct Full {
    s: Spec,
    pub clock: Clock,
    pub ledger: Ledger,
    pub history: Vec<Vec<Cell>>,
}
fn id(s: Spec, [i, j, k]: Point) -> usize {
    i + s.n * (j + s.n * k)
}
fn point(s: Spec, k: usize) -> Point {
    [k % s.n, k / s.n % s.n, k / s.n / s.n]
}
fn chase(p: &mut [usize], mut k: usize) -> usize {
    while k != p[k] {
        p[k] = p[p[k]];
        k = p[k];
    }
    k
}
fn contact_set(s: Spec, sites: &[Site], mut contact: impl FnMut() -> bool) -> Wash {
    let m = s.volume();
    let mut parent = (0..=m).collect::<Vec<_>>();
    for (i, a) in sites.iter().enumerate() {
        let x = point(s, i);
        let mut join = |j| {
            let r = chase(&mut parent, i);
            parent[r] = chase(&mut parent, j);
        };
        for (j, &u) in x.iter().enumerate().take(s.dim) {
            if u == 0 || u + 1 == s.n {
                join(m);
            }
            if u + 1 < s.n && a.wide[j] {
                join(i + s.n.pow(j as u32));
            }
        }
    }
    let source = chase(&mut parent, id(s, s.center()));
    let mut wash = Wash::default();
    for i in 0..m {
        if chase(&mut parent, i) == source {
            let x = point(s, i);
            if x[..s.dim].iter().any(|&u| u.abs_diff(s.n / 2) >= s.shell) {
                wash.overflow = true;
                wash.marked.clear();
                return wash;
            }
            wash.marked.insert(x, false);
        }
    }
    for v in wash.marked.values_mut() {
        *v = contact();
        wash.count += *v as usize;
    }
    wash
}
impl Full {
    pub fn point(&self, x: Point, t: usize) -> Cell {
        self.history[t][id(self.s, x)]
    }
    pub fn coupled(f: &Field, contact: impl FnMut() -> bool) -> Self {
        let s = f.spec();
        let sites = (0..s.volume()).map(|i| f.site(point(s, i))).collect();
        Self::solve(s, f.clock(), sites, contact, false)
    }
    /// Independent streams at each site, no polynomial tape or dependency cones.
    /// With cut=true, erase all bonds between the two halves during transport.
    pub fn independent(s: Spec, key: u64, cut: bool) -> Self {
        s.validate();
        let mut gen = TestCoins(key);
        let mut clock = Clock {
            steps: [0; MAX_T],
            clipped: false,
            total: 0,
        };
        for n in &mut clock.steps[..s.pulses] {
            *n = 1 + gen.word().trailing_ones() as u8;
            clock.total += usize::from(*n);
        }
        if clock.total > s.hops {
            clock.clipped = true;
            clock.total = s.pulses;
            clock.steps[..s.pulses].fill(1);
        }
        let mut sites = Vec::with_capacity(s.volume());
        for _ in 0..s.volume() {
            let mut a = Site {
                wide: [false; 3],
                threshold: 3 + (gen.word() & 15) as u8,
                delay: [0; 6],
                hold: [0; 6],
                arrows: [0; MAX_H],
            };
            for b in &mut a.wide[..s.dim] {
                *b = gen.word() & 255 < u64::from(s.wide);
            }
            if s.recurring {
                // Infinite discrete continuum spectrum. Proposal probability
                // 1/((j+1)(j+2)), envelope 2. No four-phase approximation.
                let uniform =
                    |g: &mut TestCoins| ((g.word() >> 9) as f64 + 0.5) / (1u64 << 52) as f64;
                for bits in &mut a.hold[..2 * s.dim] {
                    let r = loop {
                        let j = (1. / uniform(&mut gen)).floor() - 1.;
                        let z = 1. / (1. + (std::f64::consts::PI * (2. * j + 1.)).powi(2));
                        let prob = 2. * (j + 1.) * (j + 2.) * z / 0.5f64.tanh();
                        if uniform(&mut gen) < prob {
                            break z;
                        }
                    };
                    for k in 1..s.pulses {
                        if uniform(&mut gen) < r {
                            *bits |= 1 << k;
                        }
                    }
                }
            } else {
                for b in &mut a.delay[..2 * s.dim] {
                    *b = super::delay(gen.word() >> 1);
                }
            }
            for b in &mut a.arrows[..clock.total] {
                *b = (gen.word() & if s.dim == 3 { 7 } else { 3 }) as u8;
            }
            sites.push(a);
        }
        Self::solve(s, clock, sites, || gen.word() & 1 == 1, cut)
    }
    pub fn solve(
        s: Spec,
        clock: Clock,
        sites: Vec<Site>,
        contact: impl FnMut() -> bool,
        cut: bool,
    ) -> Self {
        let m = s.volume();
        let wash = contact_set(s, &sites, contact);
        let mut state = vec![Cell::default(); m];
        for (i, v) in state.iter_mut().enumerate() {
            let tag = wash.marked.get(&point(s, i));
            v.precursor = tag.is_none() as u64;
            v.solid = (tag == Some(&true)) as u64;
            v.trapped = (tag == Some(&false)) as u64;
        }
        let pipes = s.ports().map(|x| id(s, x));
        let initial = 2 * s.pulses as u64 * m as u64
            + (m - 1) as u64
            + if s.recurring {
                ((s.pulses - 1) / 2 * m) as u64
            } else {
                0
            };
        let mut ledger = Ledger {
            wash,
            initial,
            epochs: vec![],
        };
        let mut history = vec![state.clone()];
        let mut later = vec![vec![0u64; m]; s.pulses + 1];
        let mut step = 0;
        let mut flow = vec![0u64; m];
        let mut targets = vec![0usize; m];
        let mut incident = vec![[m; 6]; m];
        for (i, v) in incident.iter_mut().enumerate() {
            let x = point(s, i);
            for (d, j) in v.iter_mut().enumerate().take(2 * s.dim) {
                let mut y = x;
                let k = d / 2;
                y[k] = y[k].wrapping_add_signed(if d % 2 == 0 { 1 } else { -1 });
                if y[k] < s.n && (!cut || (x[0] < s.n / 2) == (y[0] < s.n / 2)) {
                    *j = id(s, y);
                }
            }
        }
        let mut stock = initial;
        for t in 1..=s.pulses {
            let last = ledger
                .epochs
                .last()
                .map_or(0, |e| e.received[0] + e.received[1]);
            let can_pay = stock / m as u64 > 2 * (s.pulses + 1 - t) as u64;
            let eligible = if ledger.wash.count > ledger.wash.marked.len() / 2 {
                last > 1
            } else {
                last > 4
            };
            let grant = if eligible && can_pay { 3 } else { 2 };
            for i in 0..m {
                for v in &mut state[i].due {
                    if *v == t as u8 {
                        *v = u8::MAX;
                    }
                }
                flow[i] = grant + later[t][i];
                if state[i].closed {
                    state[i].trapped += flow[i];
                    flow[i] = 0;
                }
            }
            for _ in 0..clock.steps[t - 1] {
                for i in 0..m {
                    let d = sites[i].arrows[step] as usize;
                    let j = incident[i].get(d).copied().unwrap_or(m);
                    targets[i] = if j != m && !state[j].closed { j } else { i };
                    if targets[i] != i {
                        state[i].sent[d] += flow[i];
                    }
                }
                let mut incoming = vec![0; m];
                for i in 0..m {
                    if targets[i] == i {
                        incoming[i] = flow[i];
                    }
                    for (d, &j) in incident[i][..2 * s.dim].iter().enumerate() {
                        if j == m || targets[j] != i || flow[j] == 0 {
                            continue;
                        }
                        incoming[i] += flow[j];
                        if state[i].received[d] == 0 || (s.recurring && state[i].due[d] == u8::MAX)
                        {
                            let mut due = t + sites[i].delay[d] as usize;
                            if s.recurring {
                                due = t + 1;
                                while due <= s.pulses && sites[i].hold[d] & (1 << (due - 1)) != 0 {
                                    due += 1;
                                }
                            }
                            state[i].due[d] = due as u8;
                            if due <= s.pulses {
                                later[due][i] += 1;
                            }
                            incoming[i] -= 1;
                        }
                        state[i].received[d] += flow[j];
                    }
                }
                flow = incoming;
                step += 1;
            }
            let received = pipes.map(|i| flow[i]);
            stock += received.iter().sum::<u64>();
            for i in 0..m {
                stock -= grant;
                if pipes.contains(&i) {
                    state[i].returned += flow[i];
                } else {
                    state[i].solid += flow[i];
                    let extra = sites[i].wide.iter().map(|b| *b as u64).sum::<u64>();
                    state[i].closed = state[i].solid >= sites[i].threshold as u64 + extra;
                }
            }
            assert_eq!(
                stock + state.iter().map(Cell::mass).sum::<u64>(),
                initial + m as u64
            );
            ledger.epochs.push(Epoch {
                grant,
                received,
                stock,
            });
            history.push(state.clone());
        }
        Self {
            s,
            clock,
            ledger,
            history,
        }
    }
}
