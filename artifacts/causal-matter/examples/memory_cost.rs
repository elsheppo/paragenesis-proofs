use causal_matter::network::memory::read_late;
use std::time::Instant;

fn main() {
    println!("n\ttick\twidth_bits\tpaid_bits\tnecessary\tdepth\tradius\tpasses\tupdates\tadjoint\tfront_updates\tbuffer_bytes\tdiagnostic_bytes\tlo\thi\tus");
    for n in [1, 4, 32, 1 << 20] {
        for bits in [10, 15, 20, 25, 30] {
            for t in [4, 7, 12, 18] {
                let now = Instant::now();
                let r = read_late(n, t, 2f64.powi(-bits), |[arm, x, y, z], d| {
                    // Spatially varying fixed inputs. Every site has z=1/3
                    // or 2/3. No promise is made to the query strategy.
                    (arm + x + 3 * y + 5 * z + d) % 2 == 0
                });
                let us = now.elapsed().as_micros();
                let c = r.cost;
                let y = r.increment.expect("failed to price the late increment");
                println!("{n}\t{t}\t{bits}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.16e}\t{:.16e}\t{us}",c.bits(),c.mandatory,r.depth,c.radius,c.passes,c.updates,c.adjoint,c.front_updates,c.bytes,c.diagnostic_bytes,y.lo,y.hi);
            }
        }
    }
}
