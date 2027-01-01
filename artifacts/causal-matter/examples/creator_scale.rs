//! Macro formation, rank descent and full-path replay at large m.
use causal_matter::create::{tape::Tape, Geometry, Spec, World};
use std::time::Instant;
fn main() {
    let packed = std::env::args().any(|arg| arg == "--packed");
    let opt = std::env::args()
        .skip(1)
        .find(|v| v != "--packed")
        .unwrap_or_default();
    let paths = 4;
    let hdr="axes\tm\tpulses\tkey\tledger_bytes\tseed_bytes\tTV_upper\tformation_trials\tend_live\tfirst_seal_tick\tA_mobile\tB_mobile\tB_solid\tplug_solid\ttrapped\tin_channels\tselected_at_tick\tx\ty\tz\tpath_trials\tmax_trials\tbypass\tpost_B_solid\tcapped";
    println!(
        "{}",
        if packed {
            hdr.replace("_trials", "_columns")
        } else {
            hdr.to_owned()
        }
    );
    for axes in [1, 2, 3] {
        for scale in [10u32, 20, 30, 40] {
            let m = if axes == 1 {
                10u64.pow(scale * 3 / 10)
            } else {
                1u64 << scale
            };
            let spec = Spec {
                sites: m,
                pulses: if axes == 1 { scale as usize } else { 1 },
                geometry: if axes == 1 {
                    Geometry::Parallel
                } else {
                    Geometry::Spatial { axes }
                },
                after: 6,
            };
            let (plan, tv) = if packed {
                (spec.packed_plan(paths), spec.packed_error_budget(paths))
            } else {
                (spec.plan(paths), spec.error_budget(paths))
            };
            let key = 3797 + 100 * axes as u64 + scale as u64;
            let start = Instant::now();
            let seed = match opt.as_str() {
                "--materialize" => Tape::test_seed(plan, key),
                "--random" => {
                    Tape::read(plan, std::fs::File::open("/dev/urandom").unwrap()).unwrap()
                }
                "" => Tape::stress(plan, key),
                _ => panic!("expected --materialize or --random"),
            };
            let seed = if packed { seed.with_packing() } else { seed };
            let seed_us = start.elapsed().as_micros();
            let start = Instant::now();
            let w = World::create(spec, seed);
            let birth_us = start.elapsed().as_micros();
            let t = spec.steps();
            let final_bath = w.history()[t];
            let c = w.global().validate();
            assert_eq!(c[1] + c[2], final_bath.open);
            let seal = w.history().iter().position(|b| b.open == 0).unwrap_or(0);
            let tick = (0..=t).rev().find(|&i| w.history()[i].open > 0).unwrap();
            let start = Instant::now();
            let hit = w.select(tick, 0).unwrap();
            let hit_us = start.elapsed().as_micros();
            assert!(hit.path[tick.saturating_sub(1)].1.output() != 0 || tick == 0);
            assert_eq!(w.point(hit.xyz), hit);
            let mut peak = hit.cost.longest;
            for x in [
                w.dimensions().anchor(),
                [0; 3],
                w.dimensions().hi.map(|i| i - 1),
            ] {
                let p = w.point(x);
                peak = peak.max(p.cost.longest);
                assert!(!p.cost.capped);
            }
            let bypass: u64 = w.global().layers.iter().map(|s| s.receipt().bypass).sum();
            let cap = w.capped || hit.cost.capped;
            assert!(!cap);
            let [x, y, z] = hit.xyz;
            println!("{axes}\t{m}\t{}\t{}\t{}\t{}\t{:.6e}\t{}\t{}\t{seal}\t{}\t{}\t{}\t{}\t{}\t{}\t{tick}\t{x}\t{y}\t{z}\t{}\t{peak}\t{bypass}\t{}\t{cap}",spec.pulses,if opt=="--random"{0}else{key},w.ledger_bytes(),plan.bytes(),tv,w.birth_trials,final_bath.open,final_bath.a,final_bath.b,final_bath.b_solid,final_bath.plugs,final_bath.trapped,final_bath.mobile,hit.cost.trials,w.history().last().unwrap().b_solid);
            eprintln!("axes={axes} m={m} seed_us={seed_us} birth_us={birth_us} rank_us={hit_us}");
        }
    }
}
