//! Public diagnostic inputs only.
#[path = "active/long.rs"]
mod drives;
fn main() {
    for k in std::env::args().skip(1) {
        let (n, i) = k.split_once(':').unwrap();
        let (seed, ps) = drives::protocol(i.parse().unwrap());
        println!("{n} {seed} {}", ps.len());
        for p in ps {
            print!("{:.17e}", p.duration);
            for w in p.baths {
                if let Some(q) = w {
                    print!(" {:.17e} {:.17e} {:.17e}", q.a, q.b, q.t)
                } else {
                    print!(" -1 -1 -1")
                }
            }
            println!();
        }
    }
}
