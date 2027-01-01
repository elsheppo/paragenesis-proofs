//! Actually allocate the complete point tape, including the trillion-site case.
use causal_matter::create::tape::TestCoins;
use causal_matter::loops::implicit::{Field, Law, World};
use sha2::{Digest, Sha256};
use std::io::{Read, Result};
struct Stream(TestCoins);
impl Read for Stream {
    fn read(&mut self, buf: &mut [u8]) -> Result<usize> {
        assert!(buf.len().is_multiple_of(8));
        for word in buf.chunks_exact_mut(8) {
            word.copy_from_slice(&self.0.word().to_le_bytes());
        }
        Ok(buf.len())
    }
}
fn main() {
    let fixed = std::env::args().nth(1).is_some_and(|x| x == "--quenched");
    println!("dim\tm\tT\tdepth\tz\tbytes\tsites_envelope\tflux_err\tfilm_err\tseed_err\ttv_err\tport\tbonus\tcross\tclosed\tsha256");
    let stochastic = [
        Law {
            dim: 2,
            n: 1_000_000,
            epochs: 5,
            z: 4,
            depth: 48,
            reads: 4,
        },
        Law {
            dim: 3,
            n: 10_000,
            epochs: 2,
            z: 18,
            depth: 24,
            reads: 4,
        },
    ];
    let permanent = [
        Law {
            dim: 2,
            n: 1_000_000,
            epochs: 4,
            z: 12,
            depth: 50,
            reads: 4,
        },
        Law {
            dim: 3,
            n: 10_000,
            epochs: 2,
            z: 18,
            depth: 36,
            reads: 4,
        },
    ];
    let cases: &[Law] = if fixed { &permanent } else { &stochastic };
    for &law in cases {
        let field = Field::read(law, Stream(TestCoins(805))).unwrap();
        let w = if fixed {
            World::form_quenched(field)
        } else {
            World::form(field)
        };
        let mut bound = law.bound();
        if fixed {
            let risk = law.quenched_bound();
            bound.flux = risk.edges;
            bound.tv = risk.tv;
            assert_eq!((bound.seed, bound.films), (risk.seed, risk.films));
        }
        assert!(bound.tv < 1e-4);
        let mut a = law.port();
        a[0] /= 2;
        a[0] -= 1;
        a[1] -= 1;
        let mut coords = [a; 4];
        coords[1][0] += 1;
        coords[2][0] += 1;
        coords[2][1] += 1;
        coords[3][1] += 1;
        let frames = coords.map(|x| w.history(x));
        let mut cross = 0;
        let mut closed = 0;
        for i in (0..4).rev() {
            let read = w.history(coords[i]);
            assert_eq!(read, frames[i]);
            let mut paid = 0;
            for (t, v) in read.iter().enumerate() {
                if t != 0 {
                    paid += w.ledger()[t - 1].grant;
                }
                assert!(v.balance(paid));
                let d = [0, 2, 1, 3][i];
                assert_eq!(
                    v.local.sent[d],
                    frames[(i + 1) % 4][t].local.received[d ^ 1]
                );
                assert_eq!(
                    v.local.received[d],
                    frames[(i + 1) % 4][t].local.sent[d ^ 1]
                );
                if t == law.epochs {
                    cross += v.local.sent[d] + v.local.received[d];
                    closed += v.local.closed as u64;
                }
            }
        }
        let hash = Sha256::digest(format!("{:?} {frames:?}", w.ledger()));
        let port = w.ledger().iter().map(|e| e.returned).sum::<u64>();
        let bonus = w
            .ledger()
            .iter()
            .filter(|e| e.grant > 4 * law.dim as u64 + 2)
            .count();
        println!("{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6e}\t{:.6e}\t{:.6e}\t{:.6e}\t{port}\t{bonus}\t{cross}\t{closed}\t{hash:x}",
         law.dim,law.volume(),law.epochs,law.depth,law.z,law.plan().bytes(),bound.sites,bound.flux,bound.films,bound.seed,bound.tv);
    }
}
