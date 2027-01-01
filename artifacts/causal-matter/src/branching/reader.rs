//! A budgeted policy with no access to hidden kinetic state.
use super::{ratio, sub, Kernel, GAMMA, I};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Probe {
    X(usize),
    Y(usize),
    Z(usize),
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Decision {
    Open,
    Closed,
    Refuse,
}
#[derive(Debug)]
pub struct Reading {
    pub answer: Decision,
    pub paths: usize,
    pub candidates: usize,
    pub local_bits: usize,
    pub supply_bits: usize,
}
fn next(v: &mut I, bit: bool) {
    // Only dyadic endpoints of depth at most 52 enter here.
    let mid = (v.lo + v.hi) * 0.5;
    if bit {
        v.lo = mid;
    } else {
        v.hi = mid;
    }
}
const EMPTY: I = I { lo: 0., hi: 1. };

/// The callback returns the *next* binary digit for the named variable.
/// No early branch is accepted on an estimated mean. Only directed
/// interval tests on the actual transcript can authorize an answer.
pub fn observe(
    kernel: &Kernel,
    m: usize,
    shared: bool,
    q: usize,
    bit: impl FnMut(Probe) -> bool,
) -> Reading {
    policy(kernel, m, shared, q, true, bit)
}
/// Set staged=false to reproduce the fixed-depth fallback control.
pub fn policy(
    kernel: &Kernel,
    m: usize,
    shared: bool,
    q: usize,
    staged: bool,
    bit: impl FnMut(Probe) -> bool,
) -> Reading {
    scan(kernel, m, shared, q, staged, (0..m).map(|i| (i, 0.)), bit)
}
/// Public entrance height differences. No uncertain common precharge here.
pub fn ranked(
    kernel: &Kernel,
    offsets: &[f64],
    q: usize,
    bit: impl FnMut(Probe) -> bool,
) -> Reading {
    let mut order: Vec<_> = offsets.iter().copied().enumerate().collect();
    assert!(offsets.iter().all(|d| d.abs() <= super::W));
    order.sort_by(|a, b| b.1.total_cmp(&a.1));
    scan(
        kernel,
        offsets.len(),
        false,
        q,
        true,
        order.into_iter(),
        bit,
    )
}
fn scan(
    kernel: &Kernel,
    m: usize,
    shared: bool,
    q: usize,
    staged: bool,
    order: impl Iterator<Item = (usize, f64)>,
    mut bit: impl FnMut(Probe) -> bool,
) -> Reading {
    let k = kernel.k();
    assert!(m > 0 && m <= 1 << 50 && k <= 1 << 13 && k.checked_mul(m).is_some());
    let depth = 4 * k.max(2).next_power_of_two().ilog2() as usize;
    let mut report = Reading {
        answer: Decision::Refuse,
        paths: 0,
        candidates: 0,
        local_bits: 0,
        supply_bits: 0,
    };
    let mut best = I::point(-1.);
    let mut x = vec![EMPTY; k];
    let mut y = vec![EMPTY; k];
    'scan: for (row, offset) in order {
        let start = row * k;
        for j in start..start + k {
            if report.local_bits == q {
                return report;
            }
            report.local_bits += 1;
            if bit(Probe::X(j)) {
                report.paths += 1;
                continue 'scan;
            }
        }
        report.candidates += 1;
        x.fill(I { lo: 0., hi: 0.5 });
        y.fill(EMPTY);
        let (mut dx, mut dy) = (1, 0);
        let score = loop {
            let tx = if staged { (dx + 2).min(depth) } else { depth };
            let ty = if tx == depth {
                depth
            } else {
                tx.saturating_sub(3)
            };
            let cost = k * (tx - dx + ty - dy);
            if cost > q - report.local_bits {
                return report;
            }
            for j in 0..k {
                for _ in dx..tx {
                    next(&mut x[j], bit(Probe::X(start + j)));
                }
                for _ in dy..ty {
                    next(&mut y[j], bit(Probe::Y(start + j)));
                }
            }
            report.local_bits += cost;
            (dx, dy) = (tx, ty);
            let score = kernel.score_marked(&x, &y, offset);
            let edge = if shared { GAMMA / 2. } else { 0. };
            if dx == depth || score.hi <= -edge || score.lo > edge {
                break score;
            }
        };
        report.paths += 1;
        best.lo = best.lo.max(score.lo);
        best.hi = best.hi.max(score.hi);
        let left = q - report.local_bits;
        let width =
            2f64.powi(-((left / m).min(52) as i32)) * (1. - 0.5 * (left % m) as f64 / m as f64);
        if best.lo
            > if shared {
                GAMMA * (0.5 * width + 1. / (k * k) as f64).min(if staged { 0.5 } else { 1. })
            } else {
                0.
            }
        {
            break;
        }
    }
    let mut g = I::default();
    if shared && best.lo <= GAMMA / 2. && best.hi > -GAMMA / 2. {
        let left = q - report.local_bits;
        let mut total = I::default();
        for i in 0..m {
            let mut z = EMPTY;
            let d = ((left / m) + usize::from(i < left % m)).min(52);
            for _ in 0..d {
                next(&mut z, bit(Probe::Z(i)));
            }
            total = total.add(z);
            report.supply_bits += d;
        }
        g = sub(ratio(total, I::point(m as f64)), I::point(0.5));
        g = I {
            lo: (g.lo * GAMMA).next_down(),
            hi: (g.hi * GAMMA).next_up(),
        };
    } else if shared {
        g = I {
            lo: -GAMMA / 2.,
            hi: GAMMA / 2.,
        };
    }
    if best.lo > g.hi {
        report.answer = Decision::Open;
    } else if report.paths == m && best.hi <= g.lo {
        report.answer = Decision::Closed;
    }
    report
}
