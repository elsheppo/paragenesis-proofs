use causal_matter::topology::{pair, Lane, Proof, FINE_DEPTH, LAST_TICK};

#[derive(Default, Debug)]
struct Score {
    open: usize,
    closed: usize,
    unknown: usize,
    wrong: usize,
    bounds: usize,
    worst_bounds: usize,
}

impl Score {
    fn check(&mut self, lane: &Lane, t: u32, r: i64, depth: u8) {
        let certificate = lane.certify(t, r, depth);
        let truth = lane.oracle_radius_x3(t) > 3 * r;
        self.bounds += certificate.bounds;
        self.worst_bounds = self.worst_bounds.max(certificate.bounds);
        match certificate.proof {
            Proof::Open { offsets_nm2 } => {
                self.open += 1;
                assert!(lane.verify_path(t, r, offsets_nm2));
                if !truth {
                    self.wrong += 1;
                }
            }
            Proof::Closed { .. } => {
                self.closed += 1;
                if truth {
                    self.wrong += 1;
                }
            }
            Proof::Unknown => self.unknown += 1,
        }
    }
    fn report(&self, name: &str) {
        let total = self.open + self.closed + self.unknown;
        println!(
            "{name}\t{total}\t{}\t{}\t{}\t{}\t{:.3}\t{}",
            self.open,
            self.closed,
            self.unknown,
            self.wrong,
            self.bounds as f64 / total as f64,
            self.worst_bounds
        );
        assert_eq!(self.wrong, 0);
    }
}

fn main() {
    let seeds: u64 = std::env::args()
        .nth(1)
        .map(|s| s.parse().unwrap())
        .unwrap_or(512);
    assert!(seeds > 0);
    let mut coarse = Score::default();
    let mut fine = Score::default();
    let mut narrow = Score::default();
    let mut near = Score::default();
    let mut ridge = 0;
    let mut contact_lead = Vec::new();
    let mut lead = Vec::new();
    let mut bypass = Vec::new();
    let mut changes = 0;
    let mut brackets = 0;
    let mut early = 0;
    let mut event_bounds = 0;
    let mut coarse_count = 0;
    let mut fine_count = 0;
    let mut unknown_trigger = 0;
    let start = std::time::Instant::now();
    for seed in 0..seeds {
        let envelopes = pair(seed);
        let mut times = [0; 2];
        for (i, env) in envelopes.into_iter().enumerate() {
            let event = env.promote(64, 250, 5).expect("unresolved fine proof");
            let lane = env.reveal();
            let touch = lane.first_touch();
            let (seal, station) = lane.oracle_seal();
            ridge += usize::from(station == 1);
            assert_eq!(event.first_closed_tick, seal);
            assert!(event.at_tick < seal);
            assert!(matches!(
                lane.certify(touch, 0, FINE_DEPTH).proof,
                Proof::Open { .. }
            ));
            contact_lead.push(seal - touch);
            lead.push(seal - event.at_tick);
            early += usize::from(event.at_tick < touch);
            unknown_trigger += usize::from(event.trigger == Proof::Unknown);
            event_bounds += event.bounds;
            coarse_count += event.coarse_queries;
            fine_count += event.fine_queries;
            times[i] = seal;
            for t in [0, touch, seal - 1, seal] {
                let (lo, hi) = lane.bracket_nm(t, FINE_DEPTH);
                let truth = lane.oracle_radius_x3(t);
                if t == seal {
                    assert_eq!((lo, hi), (None, 0));
                } else {
                    let feasible = lo.expect("expected positive connectivity");
                    assert!(3 * feasible < truth && truth <= 3 * hi && hi - feasible == 1);
                    brackets += 1;
                }
            }
            if seed == 0 {
                println!("seed {seed} lane {i} first contact {touch}, promotion {}, seal {seal}, station {station}",event.at_tick);
            }
            for t in (0..=LAST_TICK).step_by(32) {
                coarse.check(&lane, t, 0, 5);
                fine.check(&lane, t, 0, FINE_DEPTH);
                let x3 = lane.oracle_radius_x3(t);
                if x3 > 0 {
                    // Probe just below and at/above the analytic supremum.
                    let below = (x3 - 1) / 3;
                    for r in [below, below + 1] {
                        narrow.check(&lane, t, r, 5);
                        near.check(&lane, t, r, FINE_DEPTH);
                    }
                    if let Proof::Open { offsets_nm2: p } = lane.certify(t, below, FINE_DEPTH).proof
                    {
                        changes += usize::from(p[0][0] != p[2][0] && p[0][1] != p[2][1]);
                    }
                }
            }
        }
        let before = times[0].min(times[1]);
        let after = times[0].max(times[1]);
        bypass.push(after - before);
        for t in [before, after - 1, after] {
            let case = envelopes.map(|e| e.reveal().certify(t, 0, FINE_DEPTH).proof);
            assert!(!case.contains(&Proof::Unknown));
            assert_eq!(
                case.iter().any(|p| matches!(p, Proof::Open { .. })),
                t < after
            );
        }
    }
    println!("control\tn\topen\tclosed\tunknown\twrong\tmean_bounds\tmax_bounds");
    coarse.report("connectivity-depth5");
    fine.report("connectivity-depth16");
    narrow.report("threshold-depth5");
    near.report("threshold-depth16");
    for (label, mut values) in [
        ("touch to seal", contact_lead),
        ("promotion to seal", lead),
        ("bypass remains open", bypass),
    ] {
        values.sort_unstable();
        println!(
            "{label} (ticks) min {}, median {}, max {}, nonzero {}/{}",
            values[0],
            values[values.len() / 2],
            values.last().unwrap(),
            values.iter().filter(|&&v| v > 0).count(),
            values.len()
        );
    }
    let lanes = 2. * seeds as f64;
    println!("open widest-path brackets at 1 nm resolution {brackets}");
    println!("ridge seals {ridge}, unknown promotions {unknown_trigger}, pre-touch promotions {early}, open witnesses changing both transverse coordinates {changes}");
    println!(
        "per lane {:.2} coarse queries, {:.2} refined queries, {:.1} bounds",
        coarse_count as f64 / lanes,
        fine_count as f64 / lanes,
        event_bounds as f64 / lanes
    );
    eprintln!("{seeds} pairs in {:?}", start.elapsed());
}
