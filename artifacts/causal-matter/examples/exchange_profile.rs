use causal_matter::network::exchange::profile::ratios;
fn main() {
    println!("speed\tradius\tlower\tupper");
    for speed in [0., 1. / 64., 0.25, 1.] {
        for (i, r) in ratios(65, speed).iter().enumerate() {
            println!("{speed}\t{i}\t{:.17e}\t{:.17e}", r.lo, r.hi);
        }
    }
}
