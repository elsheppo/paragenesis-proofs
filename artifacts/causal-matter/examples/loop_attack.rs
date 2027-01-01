//! Pre-specified, paired negative controls with *independent* full and lazy worlds.
use causal_matter::create::tape::TestCoins;
use causal_matter::loops::{reference::Full, Cell, Field, Ledger, Point, Spec, World, MAX_H};
use rayon::prelude::*;
const N: u64 = 8192;
const Q: usize = 22;
const LABELS: [&str; Q] = [
    "majority",
    "bonus",
    "outlet_empty",
    "outlet_pair",
    "outlet_asym",
    "crossed",
    "shared_exact",
    "exchange",
    "face_both",
    "cross_and_bonus",
    "same_mass",
    "curl",
    "large_curl",
    "positive_cycle",
    "visited_both_sides",
    "paired_closure",
    "sealed",
    "supply_starved",
    "revisit",
    "corner_film",
    "corner_release",
    "post_seal",
];
fn probe(s: Spec, l: &Ledger, at: impl Fn(Point, usize) -> Cell) -> [bool; Q] {
    let t = s.pulses;
    let e = l.epochs[0];
    let bonus = l.epochs.iter().any(|x| x.grant == 3);
    let mut a = s.center();
    a[0] -= 1;
    let u = at(a, 1);
    let b = s.neighbor(a, 0).unwrap();
    let v = at(b, 1);
    // Choose an orthogonal turn using the revealed endpoint and pump history.
    let j = if s.dim == 2 {
        1
    } else {
        1 + ((e.received[0] + u.mass()) % 2) as usize
    };
    let d = 2 * j + (v.held() % 2) as usize;
    let c = s.neighbor(b, d).unwrap();
    let f = s.neighbor(a, d).unwrap();
    let w = at(c, 1);
    let y = at(f, 1);
    let edges = [(u, 0), (v, d), (w, 1), (y, d ^ 1)];
    let curl = edges.iter().map(|(z, k)| -z.inward(*k)).sum::<i64>();
    let h = if curl > 0 { c } else { f };
    let late = at(h, t);
    let adj = at(if h == c { f } else { c }, t);
    let mid = at(h, if late.closed { t - 1 } else { 1 });
    let again = at(a, 1);
    [
        l.wash.high(),
        bonus,
        e.received[0] == 0,
        e.received.iter().all(|&v| v > 0),
        e.received[1] > e.received[0],
        u.sent[0] > 0,
        u.sent[0] == v.received[1] && u.received[0] == v.sent[1],
        u.inward(0) != 0,
        v.sent[1] > 0 && u.sent[0] > 0,
        u.sent[0] > 0 && bonus,
        u.mass() == v.mass(),
        curl > 0,
        curl.abs() >= 4,
        edges.iter().all(|(z, k)| z.sent[*k] > 0),
        u.sent[0] + v.sent[1] > 0 && w.sent[1] + y.sent[0] > 0,
        late.closed && adj.closed,
        late.closed,
        late.solid < 4,
        again == u,
        mid.held() > 0,
        late.due.contains(&u8::MAX),
        mid.closed && late.trapped > mid.trapped,
    ]
}
fn run(s: Spec, key: u64) -> [[u64; Q]; 4] {
    let mut rng = TestCoins(key);
    let input = Field::stress(s, rng.word());
    let mut reagent = TestCoins(rng.word());
    let sample = World::form(input, || reagent.word() & 1 != 0);
    let law = Spec {
        hops: MAX_H,
        shell: s.n,
        ..s
    };
    let independent = rng.word();
    let full = Full::independent(law, independent, false);
    let cut = Full::independent(law, independent, true);
    let a = probe(s, sample.ledger(), |x, t| sample.point(x, t));
    let b = probe(s, &full.ledger, |x, t| full.point(x, t));
    let c = probe(s, &cut.ledger, |x, t| cut.point(x, t));
    let d = probe(s, &full.ledger, |mut x, t| {
        if x[0] < s.n / 2 {
            x[0] = s.n / 2 - 1 - x[0];
        }
        full.point(x, t)
    });
    [a, b, c, d].map(|r| r.map(u64::from))
}
fn main() {
    println!("dim\tprobe\ttrials\tlazy\tfull\tblocked\tpermuted");
    // Two-sample Hoeffding cutoff 0.041 across 44 probes.
    for dim in [2, 3] {
        let s = Spec {
            recurring: std::env::args().any(|x| x == "--film"),
            dim,
            n: if dim == 2 { 28 } else { 12 },
            pulses: 3,
            hops: 24,
            wide: if dim == 2 { 6 } else { 3 },
            shell: 4,
            reads: 8,
        };
        let [a, b, c, d] = (0..N)
            .into_par_iter()
            .map(|key| run(s, key ^ 0x371f00999515))
            .reduce(
                || [[0; Q]; 4],
                |a, b| std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j])),
            );
        for i in 0..Q {
            println!(
                "{dim}\t{}\t{N}\t{}\t{}\t{}\t{}",
                LABELS[i], a[i], b[i], c[i], d[i]
            );
        }
        assert_eq!(a[6], N);
        assert_eq!(b[6], N);
        assert_eq!(a[18], N);
        assert!(b[5] > N / 8 && c[5] == 0 && d[6] < N * 9 / 10);
        assert!(a[1] > N / 10 && a[1] < 9 * N / 10);
        assert!(a[16] > N / 20 && a[21] > 0);
        assert!((0..Q).all(|i| a[i].abs_diff(b[i]) * 1000 <= 41 * N));
    }
}
