use causal_matter::network::exchange::{predict, weighted};
use std::time::Instant;
fn main() {
    let adjusted = std::env::args().nth(1).as_deref() == Some("weighted");
    println!("n\tcase\tspeed\tbits\treads\tnecessary\tpasses\tradius\tg1\tg2\twidth\tupdates\tadjoint\tfront_updates\tbuffer_bytes\tdiagnostic_bytes\tus");
    for n in [1, 4, 32, 1 << 20] {
        for (j, (g, theta)) in [
            ([0.5, 0.875], 13. / 16.),
            ([13. / 16., 9. / 8.], 9. / 16.),
            ([233. / 256., 31. / 32.], 75. / 128.),
        ]
        .into_iter()
        .enumerate()
        {
            for speed in [1., 0.25, 1. / 64., 0.] {
                for bits in [10, 20, 30] {
                    let now = Instant::now();
                    let reader = |tip: [usize; 4], d: usize| {
                        (tip.iter().sum::<usize>() + d).is_multiple_of(2)
                    };
                    let a = if adjusted {
                        weighted(n, g, theta, speed, 2f64.powi(-bits), reader)
                    } else {
                        predict(n, g, theta, speed, 2f64.powi(-bits), reader)
                    };
                    let us = now.elapsed().as_micros();
                    let y = a.output.expect("refusal");
                    let c = a.cost;
                    println!(
                    "{n}\t{j}\t{speed}\t{bits}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.10e}\t{}\t{}\t{}\t{}\t{}\t{us}",
                    c.bits(),
                    c.mandatory,
                    c.passes,
                    c.radius,
                    y.gates[0],
                    y.gates[1],
                    y.width(),
                    c.updates,
                    c.adjoint,
                    c.front_updates,
                    c.bytes,
                    c.diagnostic_bytes
                );
                }
            }
        }
    }
}
