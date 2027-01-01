use causal_matter::{
    history::{Accuracy, Engine},
    model::Case,
    oracle::Oracle,
};
fn main() {
    for counts in [[1, 0], [8, 8]] {
        let c = Case {
            counts,
            ..Case::default()
        };
        let r = Engine::new(c, Accuracy::default());
        let f = Oracle::new(c, 256, 256);
        for k in [[0, 0], counts, counts.map(|n| n / 2)] {
            let t = r.conditioned(k);
            let flags: [Vec<bool>; 2] =
                std::array::from_fn(|i| (0..counts[i]).map(|j| j < k[i]).collect());
            let o = f.run([&flags[0], &flags[1]], 2.);
            println!(
                "{counts:?} {k:?}:\nreduced {:?}\nfull    {:?}",
                t.summary, o
            );
        }
    }
}
