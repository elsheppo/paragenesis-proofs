//! Post-lock tests on the supplied programs with unusually sparse contacts or long histories.
#[path = "active/exposures.rs"]
mod exposures;
#[path = "active/budget.rs"]
mod policy;
#[path = "active/economy.rs"]
mod stage;
#[path = "active/tight.rs"]
mod tube;
use exposures::Job;
use policy::Mode;

fn main() {
    let mut args = std::env::args().skip(1);
    let op = args.next().expect("expected --input or --check");
    assert!(matches!(op.as_str(), "--input" | "--check"));
    let list: Vec<_> = include_str!("../inputs/off_support.jsonl")
        .lines()
        .collect();
    assert_eq!(list.len(), 6);
    if op == "--check" {
        println!("n\tcase\tpulses\tfull\tcharged\taccepted\tfailed\tbound\terror\tbalance\tmovement\tuneven");
    }
    for key in args {
        let (n, i) = key.split_once(':').unwrap();
        let n: usize = n.parse().unwrap();
        let i: usize = i.parse().unwrap();
        assert!([16, 32, 64].contains(&n) && (600..606).contains(&i));
        let job: Job = serde_json::from_str(list[i - 600]).unwrap();
        assert_eq!(job.side, 32);
        let p = job.program().unwrap();
        let last = p.last().unwrap();
        if i >= 603 {
            assert!((6..=12).contains(&p.len()) && last.duration >= 0.26);
        } else {
            assert!((0.32..=0.60).contains(&last.duration));
        }
        assert!(p.iter().map(|q| q.duration).sum::<f64>() <= 1. + 1e-12);
        for q in [&p[0], last] {
            assert!(q.baths.iter().flatten().any(|w| w.a > 0.));
            assert!(q.baths.iter().flatten().any(|w| w.b > 0.));
        }
        if op == "--input" {
            policy::packet(n, job.seed, &p, true);
            continue;
        }
        let mut s = policy::run(n, job.seed, &p, Mode::Protected);
        let direct = policy::dense(n, job.seed, &p, &mut s);
        let (error, balance) = policy::validate(&direct, &s, Mode::Protected);
        println!(
            "{n}\t{i}\t{}\t{}\t{}\t{}\t{}\t{:.10e}\t{error:.10e}\t{balance:.10e}\t{:.10e}\t{:.10e}",
            p.len(),
            s.full * n.pow(3),
            s.charge(n),
            s.skipped,
            s.failed,
            s.bound,
            s.growth,
            s.uneven
        );
    }
}
