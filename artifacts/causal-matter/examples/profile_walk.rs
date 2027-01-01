//! Sample each BEM shape independently using only the prescribed ports,
//! reaction length and vertices. BEM values are read as comparison targets.
use causal_matter::walk::profile::Profile;

fn main() {
    let mut args = std::env::args().skip(1);
    let file = args
        .next()
        .unwrap_or_else(|| "out/nonplanar-profile.tsv".into());
    let walks: usize = args.next().map(|s| s.parse().unwrap()).unwrap_or(65536);
    let level: u32 = args.next().map(|s| s.parse().unwrap()).unwrap_or(0);
    let seed: u64 = args.next().map(|s| s.parse().unwrap()).unwrap_or(51737);
    let selection = args.next();
    assert!(matches!(
        selection.as_deref(),
        None | Some("inlet" | "corner")
    ));
    assert!(level <= 4);
    let h = 0.016 * 0.25f64.powi(level as i32);
    let corner = 1e-5 * 0.1f64.powi(level.min(1) as i32);
    let shell = 1e-9 * 0.1f64.powi(level.min(1) as i32);
    let fraction = 0.5 * 0.25f64.powi(level.saturating_sub(1) as i32);
    let data = std::fs::read_to_string(&file).expect("first export nonplanar --profile");
    let rows: Vec<Vec<_>> = data
        .lines()
        .skip(1)
        .map(|s| s.split('\t').collect())
        .collect();
    let start = std::time::Instant::now();
    eprintln!("{file} walks={walks} seed={seed} h={h} fraction={fraction} corner={corner:.2e} shell={shell:.2e}");
    println!("class\tn\tkind\tindex\tx\ty\tBEM\twalk\tSE\tz_score\tsteps\tcorners\tcorner_allowance\tshell_bound");
    let mut key = seed;
    for class in ["fast", "slow"] {
        let entries: Vec<_> = rows.iter().filter(|r| r[1] == class).collect();
        let num = |row: &Vec<&str>, i: usize| row[i].parse::<f64>().unwrap();
        let point = |row: &Vec<&str>| [num(row, 4), num(row, 5)];
        let n: usize = entries[0][2].parse().unwrap();
        let ell = num(entries[0], 6);
        let ports = [num(entries[0], 7), num(entries[0], 8)];
        let vertices: Vec<_> = entries
            .iter()
            .filter(|r| r[0] == "vertex")
            .map(|r| point(r))
            .collect();
        assert_eq!(vertices.len(), n + 1);
        let profile = Profile::new(&vertices, ell, h, corner, shell).with_panel_fraction(fraction);
        let mut cases = vec![];
        for x in [1.0, 7.5, 15.] {
            cases.push(
                *entries
                    .iter()
                    .filter(|r| r[0] == "wall")
                    .min_by(|a, b| (num(a, 4) - x).abs().total_cmp(&(num(b, 4) - x).abs()))
                    .unwrap(),
            );
        }
        cases.extend(
            entries
                .iter()
                .filter(|r| r[0] == "probe" && r[3].parse::<usize>().unwrap() < 3)
                .copied(),
        );
        if let Some(focus) = selection.as_deref() {
            if class != "fast" {
                continue;
            }
            let first = *entries
                .iter()
                .find(|r| r[0] == "wall" && r[3] == "0")
                .unwrap();
            cases = vec![first, cases[0], cases[4]];
            if focus == "corner" {
                cases.truncate(1);
            }
        }
        for row in cases {
            let [x, y] = point(row);
            let e = if row[0] == "wall" {
                profile.wall(x, ports, walks, key)
            } else {
                profile.fluid([x, y], ports, walks, key)
            };
            key += 1;
            let v = e.sample;
            let bem = num(row, 9);
            println!("{class}\t{n}\t{}\t{}\t{x:.6}\t{y:.6}\t{bem:.8}\t{:.8}\t{:.8}\t{:.3}\t{:.2}\t{:.4}\t{:.3e}\t{:.3e}",row[0],row[3],v.mean,v.stderr,(v.mean-bem)/v.stderr,v.mean_steps,e.corner_restarts,e.corner_allowance,e.shell_bound);
        }
    }
    eprintln!(
        "{} threads, {:?}",
        rayon::current_num_threads(),
        start.elapsed()
    );
}
