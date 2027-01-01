//! Entire slab requests, including cross-axis and signed oblique cuts.
use causal_matter::create::{Block, Geometry, Sections, Spec, World};
use std::time::Instant;
fn main() {
    let opt = std::env::args().nth(1).unwrap_or_default();
    println!("axes\tlog2_m\trequests\tseed_bytes\tTV_upper\tcoded_levels\trun\tfrontier_splits\tcovered_blocks\tselected_sites\tat_tick\tinflux\tplugs\ttrapped\topens\tcapped");
    for axes in [2, 3] {
        for l in [9, 12, 15, 18, 21, 24, 30, 36, 40] {
            for requests in [1, 4] {
                if opt == "--huge" && (axes != 3 || l < 24 || requests != 1) {
                    continue;
                }
                let spec = Spec {
                    sites: 1 << l,
                    pulses: 1,
                    geometry: Geometry::Spatial { axes },
                    after: 4,
                };
                let p = Sections::new(spec, requests);
                let start = Instant::now();
                let prefix = format!(
                    "{axes}\t{l}\t{requests}\t{}\t{:.6e}\t{}",
                    p.bytes(),
                    p.error_budget(),
                    p.coded_levels()
                );
                if (l > 21 && opt != "--huge") || (opt == "--materialize" && p.bytes() > 128 << 20)
                {
                    println!("{prefix}\tplan_only\t-\t-\t-\t-\t-\t-\t-\t-\t-");
                    continue;
                }
                let seed = (axes * 100000 + l * 100 + requests) as u64;
                let tape = match opt.as_str() {
                    "" | "--huge" => p.stress(seed),
                    "--materialize" => {
                        let mut g = causal_matter::create::tape::TestCoins(seed);
                        let bytes: Vec<_> = (0..p.bytes() / 8)
                            .flat_map(|_| g.word().to_le_bytes())
                            .collect();
                        p.read(&bytes[..]).unwrap()
                    }
                    _ => panic!(),
                };
                let w = World::create(spec, tape);
                let [x, y, z] = w.dimensions().anchor();
                let d = 3 * x as i128 - 2 * y as i128 + z as i128;
                let r = w.slab([3, -2, 1], d - 1, d + 1);
                let t = 1 + ((r.initial[2] + w.history()[1].b) % l as u64) as usize;
                let balance = r.balance(t);
                let cap = r.cost.capped || w.capped;
                assert!(!cap);
                if requests == 4 {
                    let v = w.history()[t].open;
                    let site = if v != 0 {
                        w.select(t, balance.trapped % v).unwrap().xyz
                    } else {
                        [x, y, z]
                    };
                    let patch = w.cut(Block::point(site));
                    let s = w.slab([-1, 1, 0], site[1] as i128 - site[0] as i128, i128::MAX);
                    assert!(!patch.cost.capped && !s.cost.capped);
                    assert_eq!(w.slab([3, -2, 1], d - 1, d + 1), r);
                }
                let b = r.cost;
                println!(
                    "{prefix}\tstress\t{}\t{}\t{}\t{t}\t{}\t{}\t{}\t{}\t{cap}",
                    b.blocks,
                    b.paths,
                    r.initial.iter().sum::<u64>(),
                    balance.across,
                    balance.solid,
                    balance.trapped,
                    balance.open
                );
                eprintln!(
                    "D={axes} depth={l} b={requests} elapsed_us={}",
                    start.elapsed().as_micros()
                );
            }
        }
    }
}
