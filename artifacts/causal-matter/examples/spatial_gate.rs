//! Public critical gate settings tested on two opposite geometric worlds.
use causal_matter::spatial::{observe, observe_gate, required, slots, Slot};
use std::{hint::black_box, time::Instant};

fn main() {
    println!("n\tslots\tpublic_anchor\tpresent\toffset\tthreshold\tprecompute_updates\twidth\tcut\tmargin_upper\tqueries\tmandatory\tlayers\tupdates\tbuffer_bytes\tmax_width\tmedian_ns");
    for n in [4, 64, 1 << 20] {
        for anchor in [false, true] {
            // Prepare the public threshold on a *specified* reference geometry.
            // No call to the actual oracle. Keep its calculation separate.
            let calibration = observe(n, 16, 1e-12, |_| anchor).unwrap();
            let target = calibration.gate.mid();
            for shift in [1e-4, 1e-8, 1e-10] {
                let width = 1e-3;
                let threshold = if anchor {
                    target + shift
                } else {
                    target - shift
                };
                for open in [false, true] {
                    let mut elapsed = [0u128; 31];
                    let mut last = None;
                    for item in &mut elapsed {
                        let mut calls = 0;
                        let start = Instant::now();
                        let p = observe_gate(n, 16, width, threshold, |u: Slot| {
                            calls += 1;
                            black_box(u);
                            black_box(open)
                        })
                        .unwrap();
                        *item = start.elapsed().as_nanos();
                        assert_eq!(calls, p.queries);
                        assert_eq!(p.cut, if open { 2 } else { 1 });
                        assert!(p.width() <= width);
                        last = Some(p);
                    }
                    elapsed.sort_unstable();
                    let p = last.unwrap();
                    let margin = (p.gate.hi - threshold)
                        .abs()
                        .max((p.gate.lo - threshold).abs())
                        .next_up();
                    // Here every bit is adverse. Its gate leverage is at
                    // least three times the first-tick B leverage.
                    let lower = required(n, width.min((margin / 3.).next_up()));
                    assert!(lower <= p.queries);
                    println!("{n}\t{}\t{}\t{}\t{shift:.0e}\t{threshold:.17}\t{}\t{width:.0e}\t{}\t{margin:.12e}\t{}\t{lower}\t{}\t{}\t{}\t{:.12e}\t{}",slots(n),u8::from(anchor),u8::from(open),calibration.updates,p.cut,p.queries,p.layers,p.updates,p.bytes,p.width(),elapsed[15]);
                }
            }
        }
    }
}
