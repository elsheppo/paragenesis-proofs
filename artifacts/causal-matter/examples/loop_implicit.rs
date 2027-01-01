//! Certify every reference flux, then compare a seam loop and its supply history.
//! Same primitive inputs at every depth, including the interval reference.
use causal_matter::loops::implicit::{
    oracle::{pos, Dense},
    Field, Law, World,
};
use rayon::prelude::*;
const REPS: u64 = 4096;
const LEVELS: [usize; 8] = [1, 2, 4, 8, 16, 32, 64, 128];
fn challenge(s: Law, key: u64, fixed: bool) -> [[u64; 8]; 8] {
    let f = Field::stress(s, key);
    let dense = if fixed {
        Dense::quenched(&f)
    } else {
        Dense::coupled(&f)
    };
    let n = s.n;
    LEVELS.map(|depth| {
        let law = Law { depth, ..s };
        let g = Field::stress(law, key);
        assert!(law.width() == n);
        let w = if fixed {
            World::form_quenched(g)
        } else {
            World::form(g)
        };
        let mut log_diff = 0;
        let mut flip = 0;
        for (l, r) in w.ledger().iter().zip(&dense.log) {
            log_diff |= (l != r) as u64;
            flip |= (l.grant != r.grant) as u64;
        }
        let mut changed = 0;
        let mut closure = 0;
        let mut seals = 0;
        let mut crossing = 0;
        let mut points = [s.port(); 4];
        points[0][0] -= 1;
        points[0][1] -= 1;
        points[1][1] -= 1;
        points[3][0] -= 1;
        let reads = points.map(|p| w.history(p));
        for (j, v) in reads.iter().enumerate() {
            let i = (0..s.volume()).find(|&i| pos(s, i) == points[j]).unwrap();
            let mut paid = 0;
            for t in 1..=s.epochs {
                let a = v[t];
                let b = dense.history[t][i];
                paid += w.ledger()[t - 1].grant;
                assert!(a.balance(paid));
                changed |= (a != b) as u64;
                closure |= (a.local.closed != b.local.closed) as u64;
                seals += b.local.closed as u64;
                let face = [0, 2, 1, 3][j];
                let next = reads[(j + 1) % 4][t];
                assert_eq!(a.local.sent[face], next.local.received[face ^ 1]);
                assert_eq!(a.local.received[face], next.local.sent[face ^ 1]);
                crossing += b.local.sent[face];
            }
        }
        [
            dense.certified as u64,
            dense.iterations as u64,
            log_diff,
            flip,
            changed,
            closure,
            seals,
            crossing,
        ]
    })
}
fn main() {
    let fixed = std::env::args().nth(1).is_some_and(|a| a == "--quenched");
    let reps = if fixed { 1024 } else { REPS };
    println!("dim\tz\tdepth\ttrials\tcertified_edges\tinterval_sweeps\tledger_change\tgrant_change\tloop_change\tseal_change\tclosed_site_ticks\toriented_sent_site_ticks");
    for dim in [2, 3] {
        for z in [(6 * dim) as i64, 2 * dim as i64, 1] {
            let s = Law {
                dim,
                n: if dim == 2 { 8 } else { 6 },
                epochs: 4,
                z,
                depth: 1,
                reads: 4,
            };
            let a = (0..reps)
                .into_par_iter()
                .map(|i| challenge(s, i ^ if fixed { 0x71a5ca } else { 0xd71c35 }, fixed))
                .reduce(
                    || [[0; 8]; 8],
                    |a, b| std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j])),
                );
            for (depth, [cert, it, ledger, grant, loop_diff, plug, seals, cross]) in
                LEVELS.into_iter().zip(a)
            {
                println!("{dim}\t{z}\t{depth}\t{reps}\t{cert}\t{it}\t{ledger}\t{grant}\t{loop_diff}\t{plug}\t{seals}\t{cross}");
            }
            assert!(a[0][4] > reps / 2 && a[0][3] > 0 && a[0][5] > 0);
            assert_eq!(&a[7][2..6], &[0; 4]);
            if z >= 2 * dim as i64 {
                assert_eq!(&a[5][2..6], &[0; 4]);
            }
        }
    }
}
