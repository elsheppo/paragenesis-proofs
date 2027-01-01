//! Event-driven growth in cumulative exposure. Only one scalar needs quadrature.
use crate::{
    bridge,
    dose::Dose,
    model::{Case, Summary},
    transport::{Clock, State},
};
use serde::{Deserialize, Serialize};
use std::array::from_fn;

pub const BREAKS: [f64; 3] = [100., 250., 500.];
const VERSION: u32 = 2;

#[derive(Clone, Copy, Debug, Serialize, Deserialize, PartialEq)]
pub struct Accuracy {
    pub nodes: usize,
    pub modes: usize,
    pub panels: usize,
}
impl Default for Accuracy {
    fn default() -> Self {
        Self {
            nodes: 256,
            modes: 64,
            panels: 12,
        }
    }
}

struct Bundle {
    gap: f64,
    transition: f64,
    before: Clock,
    after: [Clock; 2],
    switch: f64,
}
impl Bundle {
    fn at(&self, kind: usize, e: f64) -> State {
        if e < self.switch {
            let mut v = self.before.at(self.before.total - e);
            v.w = if e == 0. {
                self.gap
            } else {
                v.w.clamp(self.transition, self.gap)
            };
            v
        } else {
            let mut v = self.after[kind].at(self.seal(kind) - e);
            v.w = if e == self.switch {
                self.transition
            } else {
                v.w.min(self.transition)
            };
            v
        }
    }
    fn seal(&self, kind: usize) -> f64 {
        self.switch + self.after[kind].total
    }
}

pub struct Engine {
    case: Case,
    accuracy: Accuracy,
    bundles: [Bundle; 2],
}

#[derive(Clone, Copy, Debug, Serialize, Deserialize, Default, PartialEq)]
pub struct Event {
    pub exposure: f64,
    pub time: f64,
    pub wall: f64,
    pub downstream: f64,
}
#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Ledger {
    forced: bool,
    version: u32,
    pub case: Case,
    pub accuracy: Accuracy,
    pub seed: u64,
    pub fast: [usize; 2],
    pub events: Vec<Event>,
    pub summary: Summary,
}

/// The short serialized ledger determines the in-memory integration panels.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Tape {
    #[serde(flatten)]
    ledger: Ledger,
    #[serde(skip)]
    doses: Vec<Dose>,
}
impl std::ops::Deref for Tape {
    type Target = Ledger;
    fn deref(&self) -> &Ledger {
        &self.ledger
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Frame {
    pub point: Event,
    pub widths: [f64; 4],
    pub ca: f64,
    pub cb: f64,
}

impl Engine {
    pub fn new(case: Case, accuracy: Accuracy) -> Self {
        case.validate();
        assert!(accuracy.panels > 0);
        let bundles = from_fn(|i| {
            let clock =
                |w, ell| Clock::new(case.lengths[i], w, ell, accuracy.nodes, accuracy.modes);
            let before = clock(case.gap, case.initial);
            // Invert this same interpolant at the switch so both sides meet.
            let (mut low, mut high) = (0., before.total);
            for _ in 0..60 {
                let mid = (low + high) * 0.5;
                if before.at(before.total - mid).w > case.switch {
                    low = mid;
                } else {
                    high = mid;
                }
            }
            let switch = high;
            assert!(switch > 0.);
            Bundle {
                gap: case.gap,
                transition: case.switch,
                before,
                switch,
                after: [clock(case.switch, case.fast), clock(case.switch, case.slow)],
            }
        });
        Self {
            case,
            accuracy,
            bundles,
        }
    }
    pub fn grow(&self, seed: u64) -> Tape {
        let fast = from_fn(|i| bridge::birth(seed, i, self.case.counts[i]));
        let mut tape = self.conditioned(fast);
        tape.ledger.seed = seed;
        tape.ledger.forced = false;
        tape
    }
    /// Solve given branch counts, including rare outcomes without rejection.
    pub fn conditioned(&self, fast: [usize; 2]) -> Tape {
        let case = self.case;
        let mut points = vec![];
        let mut seals = [0.; 4];
        for i in 0..2 {
            let n = case.counts[i];
            assert!(fast[i] <= n);
            if n == 0 {
                continue;
            }
            let b = &self.bundles[i];
            points.push(b.switch);
            for (j, k) in [fast[i], n - fast[i]].into_iter().enumerate() {
                if k > 0 {
                    seals[2 * i + j] = b.seal(j);
                    points.push(b.seal(j));
                }
            }
        }
        points.sort_by(f64::total_cmp);
        points.dedup();
        let mut tape = Tape {
            doses: Vec::new(),
            ledger: Ledger {
                forced: true,
                case,
                accuracy: self.accuracy,
                version: VERSION,
                fast,
                seed: 0,
                events: vec![Event::default()],
                summary: Summary::default(),
            },
        };
        let mut start = Event::default();
        let mut first = f64::INFINITY;
        for x in points {
            let dose = Dose::integrate(start.exposure, x, self.accuracy.panels, |u| {
                let (g, a, _, _) = self.moment(fast, u);
                case.sink * g / (case.sink + a + 2. * g)
            });
            let point = self.advance(fast, start.downstream + dose.total, x);
            tape.doses.push(dose);
            assert!(point.time > start.time);
            for (index, &seal) in seals.iter().enumerate() {
                if x == seal {
                    tape.ledger.summary.seals[index] = point.time;
                    first = first.min(point.time);
                }
            }
            tape.ledger.events.push(point);
            start = point;
        }
        let mut prev = 0.;
        for (i, time) in BREAKS.into_iter().enumerate() {
            let mass = self.point(&tape, time).downstream;
            tape.ledger.summary.bands[i] = mass - prev;
            prev = mass;
        }
        tape.ledger.summary.bands[3] = start.downstream - prev;
        tape.ledger.summary.first = first;
        tape.ledger.summary.end = start.time;
        tape.ledger.summary.b = start.downstream;
        tape.ledger.summary.feed = start.wall + start.downstream;
        tape
    }
    fn moment(&self, fast: [usize; 2], e: f64) -> (f64, f64, f64, [f64; 4]) {
        // Aggregate within each bundle first. Swapping the two ports' lane
        // bundles must not round an event to the opposite side of a switch.
        let mut totals = [[0.; 3]; 2];
        let mut widths = [0.; 4];
        for (i, &k) in fast.iter().enumerate() {
            let n = self.case.counts[i];
            if n == 0 {
                continue;
            }
            for (j, count) in [k, n - k].into_iter().enumerate() {
                if count == 0 {
                    continue;
                }
                let state = self.bundles[i].at(j, e);
                let d = self.case.depths[i] * (count as f64 / n as f64);
                widths[2 * i + j] = state.w;
                totals[i][0] += d * state.p.g;
                totals[i][1] += d * state.p.a;
                totals[i][2] += d * self.case.lengths[i] * (self.case.gap - state.w);
            }
        }
        (
            totals[0][0] + totals[1][0],
            totals[0][1] + totals[1][1],
            totals[0][2] + totals[1][2],
            widths,
        )
    }
    // Integrate only B/(ca+cb). For the two well-mixed balances, integration
    // of ca+cb = 1-feed'/s+B'/b gives the physical time exactly from volumes.
    fn advance(&self, fast: [usize; 2], downstream: f64, e: f64) -> Event {
        let (b, s) = (self.case.sink, self.case.supply);
        let wall = self.moment(fast, e).2;
        let time = e + wall / s + (1. / s - 1. / b) * downstream;
        Event {
            exposure: e,
            time,
            wall,
            downstream,
        }
    }
    fn point(&self, tape: &Tape, time: f64) -> Event {
        assert!(time >= 0. && time.is_finite());
        let i = tape.events.partition_point(|v| v.time < time);
        if i == tape.events.len() {
            return tape.events[i - 1];
        }
        let end = tape.events[i];
        if time == end.time {
            return end;
        }
        let start = tape.events[i - 1];
        let (mut lo, mut hi) = (start.exposure, end.exposure);
        let read = |e: f64| {
            // An interior time cannot borrow the right event through rounding.
            let x = e.min(end.exposure.next_down()).max(start.exposure);
            self.advance(tape.fast, start.downstream + tape.doses[i - 1].at(x), x)
        };
        let mut x = lo + (hi - lo) * (time - start.time) / (end.time - start.time);
        for _ in 0..60 {
            let point = read(x);
            let delta = point.time - time;
            if delta.abs() <= 1e-12 * time.max(1.) {
                return point;
            }
            if delta < 0. {
                lo = x
            } else {
                hi = x
            }
            let (g, a, _, _) = self.moment(tape.fast, x);
            let (s, b) = (self.case.supply, self.case.sink);
            let slope = 1. + a / s + (b / s - 1.) * g / (b + a + 2. * g);
            let trial = x - delta / slope;
            x = if trial > lo && trial < hi {
                trial
            } else {
                (lo + hi) / 2.
            };
        }
        read(x)
    }
    pub fn frame(&self, tape: &Tape, time: f64) -> Frame {
        assert!(
            tape.case == self.case && tape.version == VERSION && tape.accuracy == self.accuracy
        );
        let point = self.point(tape, time);
        let (g, a, _, widths) = self.moment(tape.fast, point.exposure);
        let (s, b) = (self.case.supply, self.case.sink);
        let cb = g / (b + a + g);
        let ca = s / (s + a + g * (1. - cb));
        Frame {
            point,
            widths,
            ca,
            cb: ca * cb,
        }
    }
    /// Only accept tapes that reproduce all branch counts and ledgers.
    pub fn restore(&self, data: &[u8]) -> Result<Tape, &'static str> {
        let saved: Ledger = serde_json::from_slice(data).map_err(|_| "invalid tape JSON")?;
        if saved.fast.iter().zip(self.case.counts).any(|(&k, n)| k > n) {
            return Err("invalid counts");
        }
        let tape = if saved.forced {
            self.conditioned(saved.fast)
        } else {
            self.grow(saved.seed)
        };
        if saved != tape.ledger {
            return Err("incompatible history");
        }
        Ok(tape)
    }
}

impl Tape {
    /// Compact canonical bytes for a same-build replay. Preserve the identity
    /// separately from the file when a particular realization matters.
    pub fn archive(&self) -> (Vec<u8>, [u8; 32]) {
        use sha2::{Digest, Sha256};
        let data = serde_json::to_vec(self).expect("finite ledger");
        let pin = Sha256::digest(&data).into();
        (data, pin)
    }
}
impl Engine {
    /// The caller supplies its original trusted pin, e.g. from an edition
    /// manifest. Checking consistency alone allows same-count substitutions.
    pub fn restore_pinned(&self, data: &[u8], pin: [u8; 32]) -> Result<Tape, &'static str> {
        use sha2::{Digest, Sha256};
        if <[u8; 32]>::from(Sha256::digest(data)) != pin {
            return Err("wrong realization");
        }
        self.restore(data)
    }
}
