//! Paired full-physics challenges. Each policy receives a bit callback only.
use causal_matter::branching::{policy, Decision, Kernel, Model, Probe, Reading, GAMMA};
use causal_matter::certificate::Range;
use rayon::prelude::*;

struct Draw(u64);
impl Draw {
    fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut x = self.0;
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((x ^ (x >> 31)) >> 11) as f64 * 2f64.powi(-53)
    }
    fn many(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.uniform()).collect()
    }
}
fn read(w: &Model, b: &Kernel, q: usize, shared: bool, staged: bool) -> Reading {
    let n = w.m * w.k;
    let mut depth = vec![0; 2 * n + w.m];
    let mut paid = 0;
    let r = policy(b, w.m, shared, q, staged, |p| {
        let (i, v) = match p {
            Probe::X(i) => (i, w.x[i]),
            Probe::Y(i) => (n + i, w.y[i]),
            Probe::Z(i) => {
                assert!(shared);
                (2 * n + i, w.z[i])
            }
        };
        depth[i] += 1;
        paid += 1;
        (v * 2f64.powi(depth[i])) as u64 & 1 != 0
    });
    assert_eq!(paid, r.local_bits + r.supply_bits);
    assert!(paid <= q);
    r
}

type Counts = [u64; 14];
fn trial(b: &Kernel, m: usize, seed: u64, shared: bool, staged: bool) -> Vec<Counts> {
    let k = b.k();
    let n = m * k;
    let mut random = Draw(seed);
    let w = Model {
        m,
        k,
        x: random.many(n),
        y: random.many(n),
        z: random.many(m),
    };
    let mut bath = w.start(shared);
    let initial = bath.mass();
    bath.tick(&w.x, true);
    let first = bath.paths();
    bath.tick(&w.x, true);
    let paths = bath.paths();
    assert!(first >= paths);
    let open = paths > 0;
    let pulse = bath.pulse();
    let residue = (pulse.iter().sum::<f64>() - 1.).abs();
    assert!(residue < 1e-9);
    assert_eq!(pulse[n + 1] > 0.25, open);
    let actual_g = if shared {
        GAMMA * (w.z.iter().sum::<f64>() / m as f64 - 0.5)
    } else {
        0.
    };
    let mut nominal = 0;
    let mut certain = 0;
    let mut potential = 0;
    for (r, chunk) in w.x.chunks_exact(k).enumerate() {
        if chunk.iter().any(|&x| x >= 0.5) {
            continue;
        }
        let points = |s: &[f64]| {
            s.iter()
                .map(|&x| Range { lo: x, hi: x })
                .collect::<Vec<_>>()
        };
        let test = b.score(&points(chunk), &points(&w.y[r * k..r * k + k]));
        let found = bath.live[r * k..r * k + k].iter().all(|v| *v);
        assert!((test.lo <= actual_g || found) && (test.hi > actual_g || !found));
        certain += usize::from(test.lo > actual_g);
        potential += usize::from(test.hi > actual_g);
        let wins = (0..k).all(|i| {
            chunk[i] + actual_g
                < b.bias[i].mid()
                    + b.a[i]
                        .iter()
                        .enumerate()
                        .map(|(j, a)| a.mid() * (1. - w.y[r * k + j]))
                        .sum::<f64>()
        });
        nominal += usize::from(wins);
    }
    assert!(certain <= paths && paths <= potential);
    bath.tick(&w.x, false);
    let leak = (bath.mass() / initial - 1.).abs();
    assert!(leak < 1e-9);
    budgets(k, m, shared)
        .map(|q| {
            let r = read(&w, b, q, shared, staged);
            let yes = r.answer == Decision::Open;
            let no = r.answer == Decision::Closed;
            assert!(!yes || open);
            assert!(!no || !open);
            [
                1,
                first as u64,
                paths as u64,
                open as u64,
                ((nominal > 0) != open) as u64,
                (certain == 0 && potential > 0) as u64,
                yes as u64,
                no as u64,
                (r.answer == Decision::Refuse) as u64,
                r.local_bits as u64,
                r.supply_bits as u64,
                r.paths as u64,
                (leak * 1e15).ceil() as u64,
                (residue * 1e15).ceil() as u64,
            ]
        })
        .to_vec()
}
fn budgets(k: usize, m: usize, shared: bool) -> [usize; 4] {
    let base = if shared { (k as f64).log2() } else { 1.5 };
    [0., 1., 6., 20.].map(|d| ((base + d) * m as f64).floor() as usize)
}
fn run(k: usize, trials: usize, shared: bool, print: bool, staged: bool, hold: bool) {
    let b = Kernel::new(k);
    let m = (1. / b.pressure(0., 0).p.mid()).round() as usize;
    let initial = (if hold {
        0x51279a43b002de9bu64
    } else {
        0x1a82a39d1755af31u64
    }) ^ ((k as u64) << 48);
    let counts = (0..trials)
        .into_par_iter()
        .map(|t| {
            trial(
                &b,
                m,
                initial.wrapping_add(t as u64 * 1000003),
                shared,
                staged,
            )
        })
        .reduce(
            || vec![[0; 14]; 4],
            |mut acc, b| {
                for (c, x) in acc.iter_mut().zip(b) {
                    for (i, v) in c.iter_mut().enumerate() {
                        if i < 12 {
                            *v += x[i];
                        } else {
                            *v = (*v).max(x[i]);
                        }
                    }
                }
                acc
            },
        );
    for (q, c) in budgets(k, m, shared).into_iter().zip(counts) {
        assert_eq!(c[6] + c[7] + c[8], trials as u64);
        if print {
            print!("{}\t{k}\t{m}\t{q}", shared as usize);
            for n in c {
                print!("\t{n}");
            }
            println!();
        }
    }
}
fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    let staged = !args.iter().any(|a| a == "full");
    let hold = args.iter().any(|a| a == "hold");
    println!("shared\tk\tm\tq\tworlds\tfirst_paths\tsecond_paths\topen\tnominal_disagrees\tenvelope_undecided\tproved_open\tproved_closed\trefused\tlocal_bits\tsupply_bits\trows_scanned\tmax_mass_err_1e15\tmax_label_err_1e15");
    for (k, n) in [(2, 4096), (4, 4096), (6, 2048), (8, 1024), (10, 256)] {
        for shared in [false, true] {
            run(k, n, shared, true, staged, hold);
        }
    }
}
#[test]
fn paired_challenge() {
    for k in [2, 4, 6] {
        for shared in [true, false] {
            run(k, 128, shared, false, true, false);
        }
    }
}
