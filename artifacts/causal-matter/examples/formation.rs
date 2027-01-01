//! Cold formation from a supplied physical program. No reference oracle.
//! stdin and stdout are single JSON documents. See FORMATION.md.
#[allow(dead_code)]
#[path = "active/budget.rs"]
mod policy;
#[path = "active/economy.rs"]
mod stage;
#[path = "active/tight.rs"]
mod tube;

#[path = "active/exposures.rs"]
mod exposures;
#[cfg(test)]
use causal_matter::mineral::PATCHES;
use exposures::Job;
use policy::{Mode, Stats};
use serde_json::{json, Value};
use std::io;
use std::process::ExitCode;

fn report(n: usize, s: &Stats) -> Result<Value, String> {
    let mut balance = [0.; 3];
    let mut drift = 0.0_f64;
    let mut readings = vec![];
    if s.rows.is_empty() || !(0.0..=0.01).contains(&s.bound) || s.exact + s.skipped != s.full {
        return Err("inconsistent time or error accounting".into());
    }
    for row in &s.rows {
        if !row.iter().all(|v| v.is_finite()) {
            return Err("nonfinite reading".into());
        }
        for face in row[..72].chunks_exact(3) {
            for (m, w) in balance.iter_mut().zip(face) {
                *m += 0.05 * w;
            }
        }
        for j in 0..3 {
            let m = if j == 2 { 0. } else { row[75] * 0.25 };
            drift = drift.max((balance[j] - row[72 + j] - m).abs());
        }
        readings.push(json!({
            "fresh_minus_spent":row[..72].chunks_exact(3).collect::<Vec<_>>(),
            "mean_dissolved":&row[72..75],
            "mean_fill":row[75],
        }));
    }
    if drift >= 1e-9 {
        return Err("inventory balance check failed".into());
    }
    let full = s.full * n.pow(3);
    let charged = s.charge(n);
    Ok(json!({
        "readings":readings,
        "work":{
            "ordinary_cell_steps":full,
            "charged":charged,
            "saving_fraction":1.-charged as f64/full as f64,
            "direct_steps":s.exact,
            "attempted_steps":s.attempted,
            "replaced_steps":s.skipped,
            "proposal_stages":s.stages,
            "blocks":s.blocks,
            "monitors":s.monitors,
            "checks":s.checks,
            "restored":s.failed,
        },
        "real_arithmetic_reading_bound":s.bound,
        "numerical_balance_residual":drift
    }))
}
fn solve() -> Result<Value, String> {
    if std::env::args().len() != 1 {
        return Err("supply one JSON program on stdin".into());
    }
    let job: Job = serde_json::from_reader(io::stdin().lock()).map_err(|e| e.to_string())?;
    let program = job.program()?;
    let result = policy::run(job.side, job.seed, &program, Mode::Protected);
    if result.rows.len() != program.len() {
        return Err("incomplete reading sequence".into());
    }
    report(job.side, &result)
}
fn main() -> ExitCode {
    match solve() {
        Ok(data) => {
            println!("{data}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("formation: {e}");
            ExitCode::FAILURE
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn supplied_mixed_baths_and_a_rewindable_prefix() {
        let mut b = [None; PATCHES];
        b[0] = Some([0., 1., 0.]);
        b[5] = Some([1., 0., 1.]);
        let input = json!({"side":32,"seed":99,"pulses":[
            {"duration":0.011,"baths":b},
            {"duration":0.264,"uniform":[0.54,0.8,0.6]}
        ]});
        let j: Job = serde_json::from_value(input).unwrap();
        let p = j.program().unwrap();
        let mut x = policy::run(j.side, j.seed, &p, Mode::Protected);
        let before = report(j.side, &x).unwrap();
        let first = policy::run(j.side, j.seed, &p[..1], Mode::Protected);
        assert_eq!(first.rows[0], x.rows[0]);
        assert!(x.skipped > 0 && x.charge(j.side) < x.full * j.side.pow(3));
        let rows = policy::dense(j.side, j.seed, &p, &mut x);
        policy::validate(&rows, &x, Mode::Protected);
        assert_eq!(before, report(j.side, &x).unwrap());
    }
    #[test]
    fn reject_bad_programs_and_missing_debits() {
        let good = json!({"side":8,"seed":42,"pulses":[{"duration":0.011,"uniform":[1.,0.4,1.]}]});
        for (field, bad) in [
            ("side", json!(9)),
            ("side", json!(258)),
            ("pulses", json!([])),
            ("pulses", json!([{"duration":0.5}])),
            ("pulses", json!([{"duration":0.5,"uniform":[1.,-0.1,0.]}])),
        ] {
            let mut j = good.clone();
            j[field] = bad;
            assert!(serde_json::from_value::<Job>(j).unwrap().program().is_err());
        }
        let mut j = good;
        j["oracle"] = json!(44);
        assert!(serde_json::from_value::<Job>(j).is_err());
        let mut s = Stats {
            rows: vec![[0.; 76]],
            ..Stats::default()
        };
        s.rows[0][75] = 0.1;
        assert!(report(8, &s).is_err());
        s.rows[0][75] = f64::NAN;
        assert!(report(8, &s).is_err());
    }
}
