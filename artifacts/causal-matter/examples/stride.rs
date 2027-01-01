#[path = "active/replicate.rs"]
mod drives;
#[path = "active/stride.rs"]
mod policy;
#[path = "active/stable.rs"]
mod stage;
#[path = "active/tight.rs"]
mod tube;
use policy::*;
use std::time::Instant;
fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let print = args[0] == "--input";
    if !print {
        println!("n\tcase\tmode\tfull\tdirect\tattempted\taccepted\tstages\tblocks\tmonitors\tchecks\tcharged\tbound\terror\tdrift\toccupancy\tuneven\tabs_change\tchange\tfail\tus")
    }
    for a in &args[1..] {
        let (n, id) = a.split_once(':').unwrap();
        let n = n.parse::<usize>().unwrap();
        let id = id.parse::<usize>().unwrap();
        let (seed, ps) = drives::protocol(id);
        if print {
            packet(n, seed, &ps, true);
            continue;
        }
        let start = Instant::now();
        let mut o = run(n, seed, &ps, Mode::Protected);
        let us = start.elapsed().as_micros();
        if args[0] == "--candidate" {
            println!(
                "candidate {n} {id} {} {} {} {} {} {} {} {:.14e} {us}",
                o.full * n.pow(3),
                o.exact,
                o.attempted,
                o.skipped,
                o.stages,
                o.monitors,
                o.charge(n),
                o.bound
            );
            for row in &o.rows {
                println!("{}", row.map(|v| format!("{v:.16e}")).join("\t"))
            }
            continue;
        }
        let r = dense(n, seed, &ps, &mut o);
        let peak = r.iter().map(|x| x[75]).fold(0f64, f64::max);
        let (e, d) = validate(&r, &o, Mode::Protected);
        println!("{n}\t{id}\tprotected\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.9e}\t{e:.9e}\t{d:.4e}\t{peak:.7e}\t{:.7e}\t{:.7e}\t{:.7e}\t{}\t{us}",o.full*n.pow(3),o.exact,o.attempted,o.skipped,o.stages,o.blocks,o.monitors,o.checks,o.charge(n),o.bound,o.uneven,o.growth,o.change,o.failed);
        if args[0] == "--both" {
            let start = Instant::now();
            let o = run(n, seed, &ps, Mode::Probe);
            let us = start.elapsed().as_micros();
            let (e, d) = validate(&r, &o, Mode::Probe);
            println!("{n}\t{id}\tprobe\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t-\t{e:.9e}\t{d:.4e}\t{peak:.7e}\t-\t-\t-\t{}\t{us}",o.full*n.pow(3),o.exact,o.attempted,o.skipped,o.stages,o.blocks,o.monitors,o.checks,o.charge(n),o.failed);
        }
    }
}
