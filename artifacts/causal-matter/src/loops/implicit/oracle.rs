//! Full-volume comparison by monotone outward-rounded Gauss-Seidel.
//! Refuse an ambiguous transfer. The certificate is for the implicit solve
//! with the supplied discrete noise or persistent mobility intervals.
use super::{Field, Input, Law, Pore, Receipt, Q};
use crate::loops::{Cell, Point};
pub struct Dense {
    pub log: Vec<Receipt>,
    pub history: Vec<Vec<Pore>>,
    pub iterations: usize,
    pub certified: usize,
}
fn id(s: Law, [a, b, c]: Point) -> usize {
    a + s.n * (b + s.n * c)
}
pub fn pos(s: Law, i: usize) -> Point {
    [i % s.n, i / s.n % s.n, i / s.n / s.n]
}
// Enclose an entire 60-bit mobility bin from the top 60 input bits.
// This is deliberately independent of the local 96-bit multiply.
const W: i128 = 1 << 60;
fn bracket(input: &[Input], i: usize, j: usize, k: usize) -> i128 {
    let p = &input[i.min(j)];
    let top = i128::from(p.noise[0][k]);
    let tail = i128::from(p.noise[1][k]);
    W / 2 + (top % (1 << 47)) * 4096 + (tail >> 36)
}
impl Dense {
    pub fn coupled(f: &Field) -> Self {
        let s = f.law();
        Self::run(s, (0..s.volume()).map(|i| f.input(pos(s, i))).collect())
    }
    pub fn quenched(f: &Field) -> Self {
        let s = f.law();
        assert!(s.epochs >= 2);
        Self::simulate(
            s,
            (0..s.volume()).map(|i| f.input(pos(s, i))).collect(),
            true,
        )
    }
    /// Vary an input in isolation to test the history slicing argument.
    pub fn run_quenched(s: Law, input: Vec<Input>) -> Self {
        assert!(s.epochs >= 2);
        assert!(input
            .iter()
            .all(|x| x.noise[..2].iter().flatten().all(|&k| (0..Q).contains(&k))));
        Self::simulate(s, input, true)
    }
    pub fn run(s: Law, input: Vec<Input>) -> Self {
        Self::simulate(s, input, false)
    }
    fn simulate(s: Law, input: Vec<Input>, fixed: bool) -> Self {
        s.validate();
        let m = s.volume();
        assert_eq!(m, input.len());
        let mut a: Vec<_> = input
            .iter()
            .map(|v| Pore {
                dissolved: v.load,
                local: Cell {
                    precursor: 64 - v.load,
                    ..Cell::default()
                },
            })
            .collect();
        let mut result = Self {
            log: vec![],
            history: vec![a.clone()],
            iterations: 0,
            certified: 0,
        };
        let port = id(s, s.port());
        let base = (4 * s.dim + 2) as u64;
        let supply = base * s.epochs as u64 + 10 * s.epochs.div_ceil(2) as u64;
        let mut stock = supply * m as u64;
        let mut last = 0;
        let mut reserved = vec![vec![0u64; m]; s.epochs + 1];
        for t in 1..=s.epochs {
            let left = stock / m as u64 - base * (s.epochs + 1 - t) as u64;
            let grant = if last < 20 || left < 10 {
                base
            } else {
                base + 10
            };
            let mut live = vec![Vec::new(); m];
            for i in 0..m {
                stock -= grant;
                let addition = reserved[t][i] + grant;
                for v in &mut a[i].local.due {
                    if *v as usize == t {
                        *v = u8::MAX;
                    }
                }
                if a[i].local.closed {
                    a[i].local.trapped += addition;
                    continue;
                }
                a[i].dissolved += addition;
                let x = pos(s, i);
                for (j, &v) in x.iter().enumerate().take(s.dim) {
                    let k = i + s.n.pow(j as u32);
                    if v + 1 < s.n && !a[k].local.closed {
                        live[i].push((k, 2 * j));
                        live[k].push((i, 2 * j + 1));
                    }
                }
            }
            let z = s.z;
            let mut lower = vec![0i64; m];
            let mut upper = vec![a.iter().map(|p| p.dissolved).max().unwrap() as i64 * Q; m];
            for j in 1..=2048 {
                let mut width = 0;
                let mut visit = |i: usize| {
                    if fixed {
                        let den = W * i128::from(z);
                        let mut lo = i128::from(a[i].dissolved) * den * i128::from(Q);
                        let mut hi = lo;
                        let mut mass = den;
                        for &(k, d) in &live[i] {
                            let c = bracket(&input, i, k, d / 2);
                            mass += c;
                            lo += c * i128::from(lower[k]);
                            hi += (c + 1) * i128::from(upper[k]);
                        }
                        lower[i] = (lo / (mass + live[i].len() as i128)) as i64;
                        upper[i] = ((hi + mass - 1) / mass) as i64;
                    } else {
                        let mut lo = a[i].dissolved as i64 * z * Q;
                        let mut hi = lo;
                        for &(k, _) in &live[i] {
                            lo += lower[k];
                            hi += upper[k];
                        }
                        let scale = z + live[i].len() as i64;
                        lower[i] = lo / scale;
                        upper[i] = (hi + scale - 1) / scale;
                    }
                    assert!(upper[i] >= lower[i]);
                    width = width.max(upper[i] - lower[i]);
                };
                if j % 2 == 0 {
                    for i in 0..m {
                        visit(i);
                    }
                } else {
                    for i in (0..m).rev() {
                        visit(i);
                    }
                }
                if width <= 32 {
                    result.iterations += j;
                    break;
                }
                assert!(j < 2048);
            }
            let mut transfers = vec![[0u64; 6]; m];
            for i in 0..m {
                for &(j, d) in &live[i] {
                    if j < i {
                        continue;
                    }
                    let round = |x: i64, high: bool| {
                        if fixed {
                            let c = bracket(&input, i, j, d / 2) + i128::from((x >= 0) == high);
                            let denom = W * i128::from(z) * i128::from(Q);
                            ((c * i128::from(x) + denom / 2).div_euclid(denom)) as i64
                        } else {
                            let noise = input[i].noise[t - 1][d / 2];
                            (x + noise * z).div_euclid(z * Q)
                        }
                    };
                    let lo = round(lower[i] - upper[j], false);
                    let hi = round(upper[i] - lower[j], true);
                    assert_eq!(
                        lo, hi,
                        "implicit reference interval straddles a rounding boundary"
                    );
                    result.certified += 1;
                    if lo > 0 {
                        transfers[i][d] = lo as u64;
                    } else {
                        transfers[j][d ^ 1] = lo.unsigned_abs();
                    }
                }
            }
            for i in 0..m {
                if a[i].local.closed {
                    continue;
                }
                let mut y = a[i].dissolved;
                let mut sent = 0;
                for &(j, d) in &live[i] {
                    a[i].local.sent[d] += transfers[i][d];
                    sent += transfers[i][d];
                    let arrival = transfers[j][d ^ 1];
                    y += arrival;
                    a[i].local.received[d] += arrival;
                    let v = &mut a[i].local.due[d];
                    if arrival != 0 && (*v == 0 || *v == u8::MAX) {
                        let tick = (t..s.epochs)
                            .find(|&r| input[i].hold[d] & (1 << r) == 0)
                            .unwrap_or(s.epochs)
                            + 1;
                        *v = tick as u8;
                        if tick <= s.epochs {
                            reserved[tick][i] += 1;
                        }
                        y -= 1;
                    }
                }
                y -= sent;
                assert!(y >= 1);
                if i == port {
                    last = y / 2;
                    stock += last;
                    a[i].local.returned += last;
                    a[i].dissolved = y - last;
                } else {
                    a[i].dissolved = y * 2 / 3;
                    a[i].local.solid += y - a[i].dissolved;
                    if a[i].local.solid >= input[i].limit {
                        a[i].local.closed = true;
                        a[i].local.trapped += a[i].dissolved;
                        a[i].dissolved = 0;
                    }
                }
            }
            assert_eq!(
                stock + a.iter().map(|p| p.local.mass() + p.dissolved).sum::<u64>(),
                (supply + 64) * m as u64
            );
            result.history.push(a.clone());
            result.log.push(Receipt {
                grant,
                returned: last,
                remaining: stock,
            });
        }
        result
    }
}
