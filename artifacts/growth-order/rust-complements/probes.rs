//! Four-offset regression probe for known radial chronology. Choose positions
//! from radii or a calibration scan. Score them on separate directions.
use super::{bind, fixture, BotryoidField, Vec3};
use std::array::from_fn;
use std::f64::consts::TAU;

type Row = [f64; 7];
type Stack = [f64; 8];
type Plan = [f64; 4];

fn ideal(r: &Stack, p: f64) -> Row {
    let chord = |radius: f64| 2. * (radius * radius - p * p).max(0.).sqrt();
    from_fn(|i| chord(r[i + 1]) - chord(r[i]))
}

// All nonzero differences of two binary labelings, modulo an overall sign.
// Exactly 1,093 constraints are needed for all 8,128 unordered pairs.
fn patterns() -> Vec<Row> {
    (0..3usize.pow(7))
        .map(|n| from_fn(|i| ((n / 3usize.pow(i as u32)) % 3) as f64 - 1.))
        .filter(|v: &Row| v.iter().find(|&&s| s != 0.) == Some(&1.))
        .collect()
}

fn signals(row: &Row, pats: &[Row]) -> Vec<f64> {
    pats.iter()
        .map(|s| s.iter().zip(row).map(|(x, y)| x * y).sum::<f64>().abs())
        .collect()
}

fn score(cols: [&[f64]; 4], floor: f64) -> f64 {
    let mut worst = f64::INFINITY;
    for i in 0..cols[0].len() {
        let value = cols[0][i].max(cols[1][i]).max(cols[2][i]).max(cols[3][i]);
        worst = worst.min(value);
        if worst <= floor {
            break;
        }
    }
    worst
}

fn controls(r: &Stack) -> [Plan; 3] {
    let p = |t: f64| ((1. - t) * r[7].powi(2) + t * r[0].powi(2)).sqrt();
    let t = |i: usize| (i + 1) as f64 / 4.;
    [
        from_fn(|i| (1. - t(i)) * r[7] + t(i) * r[0]),
        from_fn(|i| p(t(i))),
        from_fn(|i| p(t(i).powi(3))),
    ]
}

fn optimize(r: &Stack, column: impl Fn(f64) -> Vec<f64>) -> (Plan, f64, usize) {
    let mut sites = r[..7].to_vec();
    for i in 1..=16 {
        let z = i as f64 / 16.;
        sites.push(((1. - z) * r[7].powi(2) + z * r[0].powi(2)).sqrt());
    }
    sites.extend(controls(r).into_iter().flatten());
    sites.sort_by(f64::total_cmp);
    sites.dedup_by(|a, b| (*a - *b).abs() < 1e-10);
    let cols: Vec<_> = sites.iter().map(|&p| column(p)).collect();
    let mut best = -1.;
    let mut plan = [0.; 4];
    let n = sites.len();
    let mut count = 0;
    for i in 0..n {
        for j in (i + 1)..n {
            for k in (j + 1)..n {
                for l in (k + 1)..n {
                    count += 1;
                    let margin = score([i, j, k, l].map(|a| cols[a].as_slice()), best);
                    if margin > best {
                        best = margin;
                        plan = [sites[i], sites[j], sites[k], sites[l]];
                    }
                }
            }
        }
    }
    (plan, best, count)
}

fn textured(
    field: &BotryoidField,
    grain: usize,
    center: f64,
    p: f64,
    angle: f64,
    steps: usize,
) -> Row {
    let mut row = [0.; 7];
    let x = (center + p * angle.cos()) as f32;
    let y = (p * angle.sin()) as f32;
    let step = 6.6 / steps as f64;
    for j in 0..steps {
        let z = (-3.3 + (j as f64 + 0.5) * step) as f32;
        if let Some(o) = field.evaluate(Vec3::new(x, y, z)).and_then(|hit| hit.owner) {
            assert_eq!(o.nucleus as usize, grain);
            if (1..=7).contains(&o.event) {
                row[o.event - 1] += step;
            }
        }
    }
    row
}

// Deliberately use a second scoring implementation on measured data.
fn all_pairs(rows: [Row; 4]) -> f64 {
    let samples = words(rows);
    let mut least = f64::INFINITY;
    for (i, a) in samples.iter().enumerate() {
        for b in &samples[..i] {
            least = least.min(distance(a, b));
        }
    }
    least
}

// Full codebook, with a separate entry for every possible seven-bit history.
fn words(rows: [Row; 4]) -> Vec<Plan> {
    (0..128)
        .map(|mask| rows.map(|v| (0..7).filter(|j| mask & (1 << j) != 0).map(|j| v[j]).sum()))
        .collect()
}

fn distance(a: &Plan, b: &Plan) -> f64 {
    (0..4).map(|j| (a[j] - b[j]).abs()).fold(0., f64::max)
}

#[derive(Clone, Copy)]
struct Decoder {
    gap: f64,
    errors: usize,
    ties: usize,
    total: usize,
}

impl Decoder {
    fn new() -> Self {
        Self {
            gap: f64::INFINITY,
            errors: 0,
            ties: 0,
            total: 0,
        }
    }

    // Positive gap means the true label is strictly closest. Half that
    // gap bounds the allowable extra error in each of the four readings.
    fn observe(&mut self, templates: &[Plan], rows: [Row; 4]) {
        let actual = words(rows);
        assert_eq!(templates.len(), actual.len());
        for (i, a) in actual.iter().enumerate() {
            let right = distance(a, &templates[i]);
            let wrong = templates
                .iter()
                .enumerate()
                .filter(|(j, _)| i != *j)
                .map(|(_, b)| distance(a, b))
                .fold(f64::INFINITY, f64::min);
            let gap = wrong - right;
            self.gap = self.gap.min(gap);
            self.errors += usize::from(gap < -1e-10);
            self.ties += usize::from(gap.abs() <= 1e-10);
            self.total += 1;
        }
    }
}

fn report_decode(name: &str, decoders: [[Decoder; 6]; 2]) {
    for (index, row) in decoders.into_iter().enumerate() {
        println!(
            "DECODE {name} steps={} labels={} errors={:?} ties={:?} min_gap_mm={:.7?}",
            4096 << index,
            row[0].total,
            row.map(|d| d.errors),
            row.map(|d| d.ties),
            row.map(|d| d.gap)
        );
    }
}

type Scores = [f64; 6];

fn report(name: &str, results: &[(Scores, Scores)]) {
    for index in [0, 1] {
        let rows: Vec<Scores> = results
            .iter()
            .map(|&(a, b)| if index == 0 { a } else { b })
            .collect();
        let total = rows.len();
        let mins: Scores = from_fn(|i| rows.iter().map(|v| v[i]).fold(f64::INFINITY, f64::min));
        let medians: Scores = from_fn(|i| {
            let mut col: Vec<_> = rows.iter().map(|v| v[i]).collect();
            col.sort_by(f64::total_cmp);
            (col[(total - 1) / 2] + col[total / 2]) / 2.
        });
        let wins = [3, 4, 5].map(|i| {
            rows.iter()
                .filter(|v| v[i] > v[0].max(v[1]).max(v[2]) + 1e-10)
                .count()
        });
        let zeros: [usize; 6] = from_fn(|i| rows.iter().filter(|v| v[i] < 1e-10).count());
        println!("SUMMARY {name} steps={} views={total} wins={wins:?} min_mm={mins:.7?} median_mm={medians:.7?} zeros={zeros:?}",4096<<index);
    }
}

fn shifted_plan(r: &Stack, pats: &[Row]) -> Plan {
    let shifted = r.map(|v| v + 0.050);
    optimize(r, |p| signals(&ideal(&shifted, p), pats)).0
}

fn calibration_angles() -> [f64; 8] {
    from_fn(|j| TAU * j as f64 / 8.)
}

fn mean_templates(plan: Plan, sample: &impl Fn(f64, f64, usize) -> Row) -> Vec<Plan> {
    words(plan.map(|p| {
        let scans = calibration_angles().map(|a| sample(p, a, 2048));
        from_fn(|i| scans.iter().map(|r| r[i]).sum::<f64>() / 8.)
    }))
}

// Small regression for chronology changes. The full audit below exercises
// every stack, all placement controls, and two integration resolutions.
#[test]
fn four_chords_identify_fixture_labels_from_separate_views() {
    let f = fixture();
    let field = bind(f.x, &f.first);
    let r = f.first.map(|a| a[0]);
    let plan = shifted_plan(&r, &patterns());
    let sample = |p, a, n| textured(&field, 0, f.x[0], p, a, n);
    let templates = mean_templates(plan, &sample);
    let mut decoder = Decoder::new();
    for j in 0..4 {
        let az = TAU * (j as f64 + 0.25) / 4.;
        decoder.observe(&templates, plan.map(|p| sample(p, az, 4096)));
    }
    assert_eq!(decoder.total, 512);
    assert!(decoder.gap > 0.);
}

#[test]
fn seven_layer_differences_match_direct_enumeration() {
    let pats = patterns();
    assert_eq!(pats.len(), 1093);
    let r = fixture().first.map(|a| a[0]);
    for plan in controls(&r) {
        let rows = plan.map(|p| ideal(&r, p));
        let cols = rows.map(|v| signals(&v, &pats));
        assert!((score(cols.each_ref().map(Vec::as_slice), 0.) - all_pairs(rows)).abs() < 1e-10);
    }
    assert_eq!(all_pairs([[0.; 7]; 4]), 0.);
}

#[test]
#[ignore = "Study of four ray offsets on six seven-layer textured stacks"]
fn four_chord_audit() {
    let f = fixture();
    let pats = patterns();
    let mut original = Vec::new();
    let mut held = Vec::new();
    let mut extra = Vec::new();
    let mut decoders = [[[Decoder::new(); 6]; 2]; 3];
    for (name, history) in [("A", &f.first), ("B", &f.second)] {
        let field = bind(f.x, history);
        for g in 0..3 {
            let r = history.map(|a| a[g]);
            let (plan, margin, count) = optimize(&r, |p| signals(&ideal(&r, p), &pats));
            // The same four offsets must work across all calibration angles.
            // Each angle has a separate set of contrast constraints.
            let calibration = calibration_angles();
            let sample = |p, angle, steps| textured(&field, g, f.x[g], p, angle, steps);
            let (calibrated, fitted, count2) = optimize(&r, |p| {
                calibration
                    .iter()
                    .flat_map(|&a| signals(&sample(p, a, 2048), &pats))
                    .collect()
            });
            assert_eq!(count, count2);
            let check = calibration
                .iter()
                .map(|&a| all_pairs(calibrated.map(|p| sample(p, a, 2048))))
                .fold(f64::INFINITY, f64::min);
            assert!((fitted - check).abs() < 1e-10);
            let [uniform, squared, cubic] = controls(&r);
            // Exploratory control for common outward bias in this unattached field.
            let shifted = shifted_plan(&r, &pats);
            let plans = [uniform, squared, cubic, plan, calibrated, shifted];
            // Fit the same mean geometry codebook for every plan, never using
            // a held-out direction to fit a row or to select an offset.
            let templates = plans.map(|q| mean_templates(q, &sample));

            let predicted = plans.map(|q| all_pairs(q.map(|p| ideal(&r, p))));
            assert!((margin - predicted[3]).abs() < 1e-10);
            assert!(predicted.iter().all(|v| *v <= margin + 1e-10));
            assert!(margin > 0.);
            println!("STACK {name}{g} choices={count} smooth_mm={plan:.7?} calibrated_mm={calibrated:.7?} shifted_mm={shifted:.7?} fit_mm={fitted:.7} ideal_mm={predicted:.7?}");
            for (idx, (set, views, shift, results)) in [
                ("original", 4, 0.25, &mut original),
                ("held", 8, 0.25, &mut held),
                ("extra", 16, 0.375, &mut extra),
            ]
            .into_iter()
            .enumerate()
            {
                for az in 0..views {
                    let angle = TAU * (az as f64 + shift) / views as f64;
                    let mut measure = |index: usize| {
                        from_fn(|i| {
                            let rows = plans[i].map(|p| sample(p, angle, 4096 << index));
                            decoders[idx][index][i].observe(&templates[i], rows);
                            all_pairs(rows)
                        })
                    };
                    let coarse = measure(0);
                    let fine = measure(1);
                    println!("VIEW {name}{g} {set} {az} coarse_mm={coarse:.7?} fine_mm={fine:.7?}");
                    results.push((coarse, fine));
                }
            }
        }
    }
    report("original", &original);
    report("held", &held);
    report("extra", &extra);
    for (name, data) in ["original", "held", "extra"].into_iter().zip(decoders) {
        report_decode(name, data);
        for row in data {
            assert!(
                row[5].gap > 0.,
                "shifted design lost label separation in {name}"
            );
        }
    }
}
