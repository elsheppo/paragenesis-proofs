//! Geometric promotion control for a pair of parallel 3D throats.
//! Coordinates are nm externally and twice nm in interval calculations.
//! No floating point, spatial lattice, random probing or PDE is involved.

pub const LAST_TICK: u32 = 1536;
pub const FINE_DEPTH: u8 = 16;
const LENGTH: i64 = 240_000;
const HALF_HEIGHT: i64 = 7_500;
const DETAIL: i64 = 512;

#[derive(Clone, Copy, Debug)]
struct Feature {
    x: i64,
    y: i64,
    // Some(z) describes a pair of pyramidal bulges. None spans the depth.
    z: Option<i64>,
    initial: i64,
    speed: i64,
}

#[derive(Clone, Copy, Debug)]
pub struct Lane {
    half_depth: i64,
    gates: [Feature; 3],
}

#[derive(Clone, Copy, Debug)]
pub struct Envelope {
    nominal: Lane,
    detail_key: u64,
}

fn mix(mut word: u64) -> u64 {
    word = (word ^ (word >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    word = (word ^ (word >> 27)).wrapping_mul(0x94d049bb133111eb);
    word ^ (word >> 31)
}

/// Independent lanes behind a solid septum joining the same two reservoirs.
/// Each lane uses its own local transverse coordinates. The far side ports
/// are assumed wide enough to accommodate every probe considered here.
pub fn pair(seed: u64) -> [Envelope; 2] {
    std::array::from_fn(|lane| {
        let key = mix(seed ^ ((lane as u64 + 1) * 0x393b98e241a32965));
        let draw = |index: u64, lo: i64, hi: i64| {
            let hash = mix(key ^ index.wrapping_mul(0x9e3779b97f4a7c15));
            lo + (hash % ((hi - lo + 1) as u64)) as i64
        };
        let bulge = |i, x, sign| Feature {
            x: x + draw(i, -2000, 2000),
            y: sign * draw(i + 1, 1400, 1800),
            z: Some(sign * draw(i + 2, 2300, 3200)),
            initial: draw(i + 3, 2300, 3000),
            speed: draw(i + 4, 8, 14),
        };
        Envelope {
            nominal: Lane {
                half_depth: draw(1, 7800, 9300),
                gates: [
                    bulge(10, 40000, -1),
                    Feature {
                        x: 120000 + draw(2, -2000, 2000),
                        y: draw(3, -1000, 1000),
                        z: None,
                        initial: draw(4, 5700, 7200),
                        speed: draw(5, 5, 9),
                    },
                    bulge(20, 200000, 1),
                ],
            },
            detail_key: mix(key ^ 0x4bd6353e8b105729),
        }
    })
}

impl Envelope {
    /// Worst admissible growth for any realization of the unresolved tips.
    pub fn inner_fluid(self) -> Lane {
        let mut lane = self.nominal;
        for gate in &mut lane.gates {
            gate.initial -= DETAIL;
        }
        lane
    }

    /// Immutable per-gate subresolution offsets, drawn only on promotion.
    pub fn reveal(self) -> Lane {
        let mut lane = self.nominal;
        for (i, gate) in lane.gates.iter_mut().enumerate() {
            gate.initial -= (mix(self.detail_key ^ i as u64) % (DETAIL as u64 + 1)) as i64;
        }
        lane
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Proof {
    /// Constant (y,z) at each gate, joined transversely midway between gates.
    /// Each component is twice the coordinate in nm.
    Open { offsets_nm2: [[i64; 2]; 3] },
    /// Every path must cross this plane. The full section was excluded.
    Closed { station: usize },
    /// Neither proof succeeded at this budget.
    Unknown,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Certificate {
    pub proof: Proof,
    /// Counts interval bounds including degenerate boxes and connector checks.
    pub bounds: usize,
}

#[derive(Clone, Copy)]
struct Span(i64, i64);
impl Span {
    fn point(x: i64) -> Self {
        Self(x, x)
    }
    fn between(x: i64, y: i64) -> Self {
        Self(x.min(y), x.max(y))
    }
    fn mid(self) -> i64 {
        (self.0 + self.1).div_euclid(2)
    }
    fn distance(self, center: i64, far: bool) -> i64 {
        if far {
            (center - self.0).abs().max((center - self.1).abs())
        } else {
            (self.0 - center).max(center - self.1).max(0)
        }
    }
    fn split(self) -> [Self; 2] {
        [Self(self.0, self.mid()), Self(self.mid(), self.1)]
    }
}

struct Search<'a> {
    lane: &'a Lane,
    tick: i64,
    radius: i64,
    bounds: usize,
}

enum Section {
    Pass([i64; 2]),
    Empty,
    Unresolved,
}

impl Search<'_> {
    // The probe is an axis-aligned cube. Erode each component analytically
    // by its half-width. Upper and lower bounds use signed monotonicity
    // of each absolute distance inside its interval.
    fn bound(&mut self, [x, y, z]: [Span; 3], upper: bool) -> i64 {
        self.bounds += 1;
        let r = self.radius;
        let mut value = (2 * HALF_HEIGHT - y.distance(0, !upper) - r)
            .min(2 * self.lane.half_depth - z.distance(0, !upper) - r);
        for gate in &self.lane.gates {
            let dx = (x.distance(2 * gate.x, upper) - r).max(0);
            let dz = gate.z.map_or(0, |v| (z.distance(2 * v, upper) - r).max(0));
            let clearance = 2 * (gate.initial - gate.speed * self.tick) + dx + dz
                - y.distance(2 * gate.y, !upper)
                - r;
            value = value.min(clearance);
        }
        value
    }

    fn scan(&mut self, region: [Span; 3], upper: i64, depth: u8) -> Section {
        if upper <= 0 {
            return Section::Empty;
        }
        let [x, y, z] = region;
        if self.bound([x, Span::point(y.mid()), Span::point(z.mid())], false) > 0 {
            return Section::Pass([y.mid(), z.mid()]);
        }
        if depth == 0 {
            return Section::Unresolved;
        }
        let [a, b] = y.split();
        let [c, d] = z.split();
        let quadrants = [[x, a, c], [x, a, d], [x, b, c], [x, b, d]];
        let mut children = quadrants.map(|q| (self.bound(q, true), q));
        children.sort_by_key(|(u, _)| std::cmp::Reverse(*u));
        let mut outcome = Section::Empty;
        for (u, child) in children {
            match self.scan(child, u, depth - 1) {
                hit @ Section::Pass(_) => return hit,
                Section::Unresolved => outcome = Section::Unresolved,
                Section::Empty => {}
            }
        }
        outcome
    }

    fn cut(&mut self, station: usize, depth: u8) -> Section {
        let domain = [
            Span::point(2 * self.lane.gates[station].x),
            Span(-2 * HALF_HEIGHT, 2 * HALF_HEIGHT),
            Span(-2 * self.lane.half_depth, 2 * self.lane.half_depth),
        ];
        let u = self.bound(domain, true);
        self.scan(domain, u, depth)
    }

    // Certify the entire path, including each connector between independently
    // chosen transverse offsets. A free point per plane alone is insufficient.
    fn connects(&mut self, points: [[i64; 2]; 3]) -> bool {
        let [a, b, c] = self.lane.gates.map(|f| f.x);
        let spans = [0, a + b, b + c, 2 * LENGTH];
        for (i, [y, z]) in points.into_iter().enumerate() {
            let straight = [Span(spans[i], spans[i + 1]), Span::point(y), Span::point(z)];
            if self.bound(straight, false) <= 0 {
                return false;
            }
            if i > 0 {
                let [v, w] = points[i - 1];
                let turn = [
                    Span::point(spans[i]),
                    Span::between(v, y),
                    Span::between(w, z),
                ];
                if self.bound(turn, false) <= 0 {
                    return false;
                }
            }
        }
        true
    }

    fn prove(&mut self, depth: u8) -> Proof {
        let mut offsets_nm2 = [[0, 0]; 3];
        let mut complete = true;
        for (station, position) in offsets_nm2.iter_mut().enumerate() {
            match self.cut(station, depth) {
                Section::Pass(p) => *position = p,
                Section::Empty => return Proof::Closed { station },
                Section::Unresolved => complete = false,
            }
        }
        if complete && self.connects(offsets_nm2) {
            Proof::Open { offsets_nm2 }
        } else {
            Proof::Unknown
        }
    }
}

impl Lane {
    fn search(&self, tick: u32, radius_nm: i64) -> Search<'_> {
        assert!(tick <= LAST_TICK && (0..=LENGTH).contains(&radius_nm));
        Search {
            lane: self,
            tick: i64::from(tick),
            radius: 2 * radius_nm,
            bounds: 0,
        }
    }

    /// Certify a strictly clear crossing for a cube of given half-width.
    /// Use radius zero for fluid connectivity. Touching rock counts as blocked.
    pub fn certify(&self, tick: u32, radius_nm: i64, depth: u8) -> Certificate {
        assert!(depth <= FINE_DEPTH);
        let mut search = self.search(tick, radius_nm);
        let proof = search.prove(depth);
        Certificate {
            proof,
            bounds: search.bounds,
        }
    }

    /// Bisection using certificates alone. Some(lo) gives a certified feasible
    /// cube half-width. The upper endpoint is always infeasible. A result of
    /// (None, 0) proves disconnection. Any other None signals unresolved
    /// connectivity. Early unknowns leave a correspondingly wider bracket.
    pub fn bracket_nm(&self, tick: u32, depth: u8) -> (Option<i64>, i64) {
        let mut hi = HALF_HEIGHT;
        match self.certify(tick, 0, depth).proof {
            Proof::Closed { .. } => return (None, 0),
            Proof::Unknown => return (None, hi),
            Proof::Open { .. } => {}
        }
        let mut lo = 0;
        while hi - lo > 1 {
            let r = (lo + hi) / 2;
            match self.certify(tick, r, depth).proof {
                Proof::Closed { .. } => hi = r,
                Proof::Open { .. } => lo = r,
                Proof::Unknown => break,
            }
        }
        (Some(lo), hi)
    }

    /// Replay the path proof, useful when checking an independently supplied witness.
    pub fn verify_path(&self, tick: u32, radius_nm: i64, points: [[i64; 2]; 3]) -> bool {
        if points
            .iter()
            .flatten()
            .any(|&p| !(-2 * LENGTH..=2 * LENGTH).contains(&p))
        {
            return false;
        }
        self.search(tick, radius_nm).connects(points)
    }

    /// Independent analytic oracle for this separated family only. The result
    /// is three times the supremal cube half-width in nm. See TOPOLOGY.md.
    pub fn oracle_radius_x3(&self, tick: u32) -> i64 {
        assert!(tick <= LAST_TICK);
        let mut limit = 3 * HALF_HEIGHT.min(self.half_depth);
        for f in &self.gates {
            let g = f.initial - f.speed * i64::from(tick);
            let local = match f.z {
                Some(z) => (3 * g).max(g + self.half_depth + z.abs()),
                None => 3 * g,
            };
            limit = limit.min(local);
        }
        limit.max(0)
    }

    /// First integer tick of opposing tip contact.
    pub fn first_touch(&self) -> u32 {
        self.gates
            .iter()
            .map(|g| ((g.initial + g.speed - 1) / g.speed) as u32)
            .min()
            .unwrap()
    }

    /// First integer tick of true disconnection, and a separating station.
    pub fn oracle_seal(&self) -> (u32, usize) {
        self.gates
            .iter()
            .enumerate()
            .map(|(i, g)| {
                let needed = g.initial + g.z.map_or(0, |z| self.half_depth + z.abs());
                (((needed + g.speed - 1) / g.speed) as u32, i)
            })
            .min()
            .unwrap()
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Promotion {
    pub at_tick: u32,
    pub trigger: Proof,
    pub first_closed_tick: u32,
    pub coarse_queries: usize,
    pub fine_queries: usize,
    pub bounds: usize,
}

impl Envelope {
    /// Before committing each step, try to certify the entire interval using
    /// its worst endpoint, a guard radius and the inner fluid envelope.
    /// Reveal offsets once the coarse proof fails. Err reports an unresolved
    /// tick, never an assumed seal. This assumes irreversible monotone growth.
    pub fn promote(&self, step: u32, guard_nm: i64, coarse_depth: u8) -> Result<Promotion, u32> {
        assert!((1..=LAST_TICK).contains(&step));
        let candidate = self.inner_fluid();
        let mut safe = 0;
        let mut coarse_queries = 0;
        let mut bounds = 0;
        let trigger = loop {
            let end = (safe + step).min(LAST_TICK);
            let result = candidate.certify(end, guard_nm, coarse_depth);
            coarse_queries += 1;
            bounds += result.bounds;
            if !matches!(result.proof, Proof::Open { .. }) {
                break result.proof;
            }
            if end == LAST_TICK {
                return Err(end);
            }
            safe = end;
        };
        let lane = self.reveal();
        let mut fine_queries = 0;
        let mut probe = |t| {
            let result = lane.certify(t, 0, FINE_DEPTH);
            fine_queries += 1;
            bounds += result.bounds;
            match result.proof {
                Proof::Open { .. } => Ok(true),
                Proof::Closed { .. } => Ok(false),
                Proof::Unknown => Err(t),
            }
        };
        let mut lo = safe;
        let mut hi = LAST_TICK;
        if !probe(lo)? {
            return Err(lo);
        }
        if probe(hi)? {
            return Err(hi);
        }
        while hi - lo > 1 {
            let mid = lo + (hi - lo) / 2;
            if probe(mid)? {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(Promotion {
            at_tick: safe,
            trigger,
            first_closed_tick: hi,
            coarse_queries,
            fine_queries,
            bounds,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tip_contact_is_not_a_seal_and_a_second_lane_survives() {
        let [a, b] = pair(0).map(Envelope::reveal);
        assert_eq!((a.first_touch(), b.first_touch()), (187, 152));
        assert_eq!((a.oracle_seal(), b.oracle_seal()), ((1067, 2), (886, 1)));
        for lane in [a, b] {
            assert!(matches!(
                lane.certify(lane.first_touch(), 0, FINE_DEPTH).proof,
                Proof::Open { .. }
            ));
        }
        assert!(matches!(
            a.certify(886, 0, FINE_DEPTH).proof,
            Proof::Open { .. }
        ));
        assert_eq!(
            b.certify(886, 0, FINE_DEPTH).proof,
            Proof::Closed { station: 1 }
        );
        assert_eq!(
            a.certify(1067, 0, FINE_DEPTH).proof,
            Proof::Closed { station: 2 }
        );
    }

    #[test]
    fn neither_transverse_coordinate_can_stay_constant() {
        // Opposite tip pairs at x1 and x3 have identical g and opposite
        // offsets. Every admissible crossing at r=4499 has to turn twice.
        let mut lane = pair(0)[0].reveal();
        lane.half_depth = 8000;
        for (i, sign) in [(0, -1), (2, 1)] {
            lane.gates[i].initial = 2500;
            lane.gates[i].z = Some(sign * 3000);
            lane.gates[i].y = sign * 1600;
        }
        // |z| < 3501, |z - z_i| > 6498. The z offsets must have opposite
        // signs. Also |y - y_i| < 3 at each gate, forcing a y change.
        assert_eq!(lane.bracket_nm(0, FINE_DEPTH), (Some(4499), 4500));
        let Proof::Open { offsets_nm2: p } = lane.certify(0, 4499, FINE_DEPTH).proof else {
            panic!()
        };
        assert!(p[0][0] < 0 && p[2][0] > 0 && p[0][1] > 0 && p[2][1] < 0);
        assert!(lane.verify_path(0, 4499, p));
        assert!(!lane.verify_path(0, 4499, [p[0]; 3]));
    }

    #[test]
    fn unknowns_force_promotion_instead_of_committing() {
        let env = pair(0)[0];
        let event = env.promote(64, 250, 0).unwrap();
        assert_eq!(event.trigger, Proof::Unknown);
        assert!(event.at_tick < event.first_closed_tick);
        assert_eq!(event.first_closed_tick, env.reveal().oracle_seal().0);
        assert_eq!(event, env.promote(64, 250, 0).unwrap());
    }

    #[test]
    fn conservative_envelope_covers_unrevealed_growth() {
        for seed in 0..64 {
            for env in pair(seed) {
                let lane = env.reveal();
                let event = env.promote(64, 250, 5).unwrap();
                assert!(event.at_tick < event.first_closed_tick);
                assert_eq!(event.first_closed_tick, lane.oracle_seal().0);
                for t in (64..=event.at_tick).step_by(64) {
                    let proof = env.inner_fluid().certify(t, 250, 5).proof;
                    let Proof::Open { offsets_nm2: p } = proof else {
                        panic!()
                    };
                    assert!(lane.verify_path(t, 250, p));
                    assert!(lane.verify_path(t - 64, 250, p));
                }
            }
        }
    }

    #[test]
    fn brackets_contain_the_analytic_supremum() {
        for seed in 0..16 {
            for lane in pair(seed).map(Envelope::reveal) {
                for t in (0..=LAST_TICK).step_by(64) {
                    let x3 = lane.oracle_radius_x3(t);
                    for d in [0, 5, FINE_DEPTH] {
                        let (lo, hi) = lane.bracket_nm(t, d);
                        assert!(x3 <= 3 * hi);
                        if let Some(r) = lo {
                            assert!(3 * r < x3);
                        }
                        if d == FINE_DEPTH {
                            if x3 == 0 {
                                assert_eq!((lo, hi), (None, 0));
                            } else {
                                assert_eq!(lo, Some(hi - 1));
                            }
                        }
                    }
                }
            }
        }
    }
}
