//! The same 92-bit budget can include a seal clock in a reactive receiver.
//! The two formats are different. Both parties must agree which one to use.
//! See RECEIVER.md. No output decisions are made by testing rounded heights.
use super::*;
mod exact;
pub use exact::{adversary, allocate, flips, observe, Audit, Query};
const STEP2: i128 = 240 << 11;
const RADIX: [i128; 3] = [4_400_000_000_001, 5_700_000_001, 170_001];
const A: i128 = 600_000_000_000;
const B: i128 = 1_250_000_000_000;
const BASE: i128 = RADIX[0] * RADIX[1] * RADIX[2];
pub const COUNT: i128 = BASE + (B - A) * RADIX[1] * RADIX[2];
pub const UNIT: i128 = 1 << 56;
pub const TOL: i128 = UNIT >> 44;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Seal {
    Four,
    Five,
}
impl Seal {
    pub fn tick(self) -> usize {
        match self {
            Self::Four => 4,
            Self::Five => 5,
        }
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Unresolved;
#[derive(Debug)]
pub struct Forecast {
    pub clock: Seal,
    /// Fixed-point estimates in units of 2^-56. Index zero is the first solve.
    pub increments: [i128; 5],
    /// Height immediately after each update.
    pub remaining: [i128; 5],
}
impl Forecast {
    pub fn increment(&self, tick: usize) -> i128 {
        assert!(tick >= 1);
        if tick <= 5 {
            return self.increments[tick - 1];
        }
        let mut q = self.increments[4];
        for _ in 5..tick {
            q = nearest(q, 129);
            if q == 0 {
                break;
            }
        }
        q
    }
}

fn run(y: &[i128; 5], clock: Option<Seal>) -> Forecast {
    let mut q = [0; 5];
    let mut remaining = [0; 5];
    let mut height = UNIT;
    let lambda = nearest(CURRENT, 64);
    for i in 0..5 {
        let supply = match i {
            3 => 8240 * UNIT,
            4 => 128 * UNIT,
            _ => 0,
        };
        let prev = if i > 0 { q[i - 1] } else { 0 };
        let mut load = 128 * y[i];
        for j in 0..i {
            load += nearest(nearest(M[i - 1 - j], 64) * q[j], UNIT);
        }
        let numerator = supply + prev + nearest(height * load, UNIT);
        let denominator = 129 * UNIT + nearest(lambda * height, UNIT);
        q[i] = nearest(numerator * UNIT, denominator);
        height = (height - nearest(q[i], 64)).max(0);
        if i == 3 {
            height = match clock {
                Some(Seal::Four) => 0,
                Some(Seal::Five) => height.max(1),
                None => height,
            }
        }
        if i == 4 {
            height = 0
        }
        remaining[i] = height;
    }
    Forecast {
        clock: clock.unwrap_or(if remaining[3] == 0 {
            Seal::Four
        } else {
            Seal::Five
        }),
        increments: q,
        remaining,
    }
}

fn label(base: i128, first: i128, clock: Seal) -> Option<[u8; 12]> {
    if (A..B).contains(&first) && clock == Seal::Four {
        return Some(serialize(BASE + (first - A) + (B - A) * (base / RADIX[0])));
    }
    if (first >= B) != (clock == Seal::Four) {
        return None;
    }
    Some(serialize(base))
}
/// For retrospective use with the actual clock, or an exact comparison at
/// the encoder. Caller supplies the trusted result. Obvious conflicts with
/// the numerical part are rejected, without claiming to certify a near tie.
pub fn recorded(past: &[f64], clock: Seal) -> Option<[u8; 12]> {
    let x = inputs(past);
    let (base, first) = bins(&x, STEP2, RADIX);
    if let Ok(inferred) = compare(&x, first) {
        if inferred != clock {
            return None;
        }
    }
    label(base, first, clock)
}
fn compare(x: &[u64; HORIZON], first: i128) -> Result<Seal, Unresolved> {
    if first < A {
        return Ok(Seal::Five);
    }
    if first >= B {
        return Ok(Seal::Four);
    }
    let mut y = [0; 5];
    for (i, s) in y.iter_mut().enumerate() {
        let a = M[i..].iter().zip(x).map(|(&v, &u)| v * i128::from(u)).sum();
        *s = nearest(a, Q * 64);
    }
    // On this path no grid rounding is used. The first four increments
    // have error <32 units each, so 128 units of clearance suffice.
    let a = run(&y, None);
    let gap = a.increments[..4].iter().sum::<i128>() - 64 * UNIT;
    if gap > 128 {
        Ok(Seal::Four)
    } else if gap < -128 {
        Ok(Seal::Five)
    } else {
        Err(Unresolved)
    }
}
/// Prospective encoder. Returns Unresolved if the threshold cannot be
/// separated even before coding the concentrations.
pub fn try_encode(past: &[f64]) -> Result<[u8; 12], Unresolved> {
    let x = inputs(past);
    let (base, first) = bins(&x, STEP2, RADIX);
    let clock = compare(&x, first)?;
    Ok(label(base, first, clock).expect("inconsistent clock"))
}
/// Prospective form for any finite list of binary64 values in [0,1].
/// The clock is decided at the sender. Refine the *whole* history when
/// the first 18 controls do not separate it. See RECEIVER.md for termination.
pub fn encode_complete(past: &[f64]) -> [u8; 12] {
    assert!(past.iter().all(|v| (0.0..=1.).contains(v)));
    if let Ok(msg) = try_encode(past) {
        return msg;
    }
    let clock = exact::decide(past);
    recorded(past, clock).expect("inconsistent refined clock")
}

pub fn forecast(msg: [u8; 12]) -> Option<Forecast> {
    let mut raw = [0; 16];
    raw[..12].copy_from_slice(&msg);
    let label = i128::from_le_bytes(raw);
    if label >= COUNT {
        return None;
    }
    let extra = label >= BASE;
    let code = if extra {
        let index = label - BASE;
        A + index % (B - A) + RADIX[0] * (index / (B - A))
    } else {
        label
    };
    let (values, first) = unpack(code, STEP2, RADIX);
    let clock = if extra || first >= B {
        Seal::Four
    } else {
        Seal::Five
    };
    let y = std::array::from_fn(|i| nearest(values[i], 64 * P));
    Some(run(&y, Some(clock)))
}
pub fn check() -> Certificate {
    const {
        assert!(COUNT < 1 << BITS);
    }
    let c = verify(STEP2, RADIX);
    assert!(c.fixed_error.iter().all(|&err| err + 32 < 3851 * 64));
    let center = M.iter().sum::<i128>() / 2;
    assert!((center + STEP2 * A + EPS + 1) * 100 < 30 * Q);
    assert!((center + STEP2 * B - EPS) * 100 > 36 * Q);
    c
}
