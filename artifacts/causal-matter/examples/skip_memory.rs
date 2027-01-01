//! Consequences of a small local write on the next measurement.
use causal_matter::mineral::{Model, Pulse, Water};
fn pulse(mask: u32, duration: f64, a: f64, t: f64) -> Pulse {
    Pulse {
        duration,
        baths: std::array::from_fn(|j| (mask & (1 << j) != 0).then_some(Water { a, b: a, t })),
    }
}
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let n = args[0].parse().unwrap();
    let seed = args[1].parse().unwrap();
    let model = Model::new(n, seed);
    let tb = args[2].parse().unwrap();
    let mode = args[3].as_str();
    let mut labels = vec![0u32];
    let ports: usize = args[4].parse().unwrap();
    for j in 0..ports {
        labels.push(1 << j);
    }
    for s in &args[5..] {
        let time: f64 = s.parse().unwrap();
        let mut base = [0f64; 24];
        for mask in &labels {
            let mut x = model.initial();
            let load = model.advance(&mut x, &pulse(*mask, time, 1., 0.));
            let m = load.inventory;
            let probe = model.advance(
                &mut x,
                &pulse(
                    if mode == "all" {
                        (1 << 24) - 1
                    } else {
                        mode.parse().unwrap()
                    },
                    tb,
                    0.,
                    1.,
                ),
            );
            let v = probe.flux.map(|w| w.t / 0.05);
            if *mask == 0 {
                base = v;
            }
            let d = (0..24).map(|j| (base[j] - v[j]).abs()).fold(0., f64::max);
            println!(
                "{n}\t{seed}\t{time}\t{tb}\t{mask}\t{:.8}\t{:.8}\t{:.8}\t{d:.8}\t{}",
                m.a,
                4. * m.m,
                4. * probe.inventory.m,
                v.map(|v| format!("{v:.8}")).join("\t")
            );
        }
    }
}
