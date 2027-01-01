//! Pulse-boundary state for the frozen finite-bath model. See CODING.md.
use causal_matter::mineral::{Cell, CAPACITY};
use sha2::{Digest, Sha256};

const MAGIC: &[u8; 3] = b"CM1";
const HEADER: usize = 16;
const HASH: usize = 32;
const LIMITS: [f64; 4] = [1.3, 1.3, 1.0, CAPACITY];
const DIFFERENCE: f64 = 1.25;

fn size(side: usize, bits: u8) -> Option<usize> {
    if side < 4 || !side.is_multiple_of(2) || !matches!(bits, 8 | 12 | 16 | 64) {
        return None;
    }
    let payload = side.checked_pow(3)?.checked_mul(usize::from(bits / 2))?;
    payload.checked_add(HEADER + HASH + if bits == 64 { 0 } else { 32 })
}

fn fields(c: Cell) -> [f64; 4] {
    [c.a, c.b, c.t, c.m]
}

fn cell([a, b, t, m]: [f64; 4]) -> Cell {
    Cell { a, b, t, m }
}

// Mirror Model::advance's admission test, including its roundoff tolerance.
fn valid(c: Cell) -> bool {
    (0.0..=LIMITS[0]).contains(&c.a)
        && (0.0..=LIMITS[1]).contains(&c.b)
        && (c.a - c.b).abs() <= DIFFERENCE + 1e-12
        && (0.0..=LIMITS[2] + 1e-12).contains(&c.t)
        && (0.0..=CAPACITY).contains(&c.m)
}

// Restrict one contiguous physical block at a time. Compensated sums keep
// large reductions accurate without allocating a second field.
fn block(cells: &[Cell], n: usize, side: usize, i: usize) -> Cell {
    if side == n {
        assert!(valid(cells[i]));
        return cells[i];
    }
    let k = n / side;
    let [x, y, z] = [i % side, i / side % side, i / (side * side)].map(|q| k * q);
    let mut sum = [0.0; 4];
    let mut lost = [0.0; 4];
    for iz in z..z + k {
        for iy in y..y + k {
            let row = x + n * (iy + n * iz);
            for &c in &cells[row..row + k] {
                assert!(valid(c));
                for (j, v) in fields(c).into_iter().enumerate() {
                    let add = v - lost[j];
                    let s = sum[j] + add;
                    lost[j] = (s - sum[j]) - add;
                    sum[j] = s;
                }
            }
        }
    }
    let mut mean = sum;
    for (v, cap) in mean.iter_mut().zip(LIMITS) {
        *v = (*v / k.pow(3) as f64).clamp(0.0, cap);
    }
    cell(mean)
}

/// Restrict n³ cells to side³ and pack at a pulse boundary. The geometry
/// seed specifies only the fixed, public substrate. No history is needed.
pub fn encode(n: usize, seed: u64, cells: &[Cell], side: usize, bits: u8) -> Vec<u8> {
    let len = size(side, bits).expect("invalid output mesh or precision");
    assert!(n >= side && n.is_multiple_of(side) && n.checked_pow(3) == Some(cells.len()));
    let mut bytes = Vec::with_capacity(len);
    bytes.extend(MAGIC);
    bytes.push(bits);
    bytes.extend(u32::try_from(side).unwrap().to_le_bytes());
    bytes.extend(seed.to_le_bytes());
    let mut carry = [0.0; 4];
    for i in 0..side.pow(3) {
        let values = fields(block(cells, n, side, i));
        if bits == 64 {
            for v in values {
                bytes.extend(v.to_le_bytes());
            }
        } else {
            // Error feedback keeps the total rounding error within a half
            // quantum across any prefix. At exact endpoints retain the carry.
            let levels = ((1_u64 << bits) - 1) as f64;
            let mut word = 0_u64;
            for (j, v) in values.into_iter().enumerate() {
                let q = if v == 0.0 {
                    0.0
                } else if v >= LIMITS[j] {
                    levels
                } else {
                    let x = v / LIMITS[j] * levels + carry[j];
                    let q = x.round().clamp(0.0, levels);
                    carry[j] = x - q;
                    q
                };
                word |= (q as u64) << (usize::from(bits) * j);
            }
            bytes.extend_from_slice(&word.to_le_bytes()[..usize::from(bits / 2)]);
        }
    }
    if bits != 64 {
        // Together with the sum of integer codes this is the inventory of
        // each field in quanta. Preserve even a sub-quantum tracer dose.
        for r in carry {
            bytes.extend(r.to_le_bytes());
        }
    }
    bytes.extend(Sha256::digest(&bytes));
    debug_assert_eq!(bytes.len(), len);
    bytes
}

fn doubles(bytes: &[u8]) -> [f64; 4] {
    std::array::from_fn(|i| f64::from_le_bytes(bytes[8 * i..8 * i + 8].try_into().unwrap()))
}

#[derive(Default, Clone, Copy)]
struct Counts {
    sum: u128,
    interior: usize,
    zeros: usize,
}

fn unpack(payload: &[u8], bits: u8, carry: [f64; 4]) -> Result<Vec<Cell>, String> {
    let levels = (1_u64 << bits) - 1;
    let chunks = payload.chunks_exact(usize::from(bits / 2));
    let count = chunks.len();
    let mut out = Vec::with_capacity(count);
    let mut bins = [Counts::default(); 4];
    for bytes in chunks {
        let mut buf = [0; 8];
        buf[..bytes.len()].copy_from_slice(bytes);
        let word = u64::from_le_bytes(buf);
        let values = std::array::from_fn(|j| {
            let q = (word >> (usize::from(bits) * j)) & levels;
            bins[j].sum += u128::from(q);
            bins[j].interior += usize::from(q > 0 && q < levels);
            bins[j].zeros += usize::from(q == 0);
            q as f64 / levels as f64 * LIMITS[j]
        });
        out.push(cell(values));
    }

    // Interior bins can move either way by at least one quantum. If there
    // are none, move the endpoints that have room in the required direction.
    let mut shift = [0.0; 4];
    let mut mean = [0.0; 4];
    for j in 0..4 {
        let r = carry[j];
        if !(-0.5..=0.5).contains(&r) {
            return Err("invalid rounding residual".into());
        }
        let b = bins[j];
        let quantum = LIMITS[j] / levels as f64;
        mean[j] = ((b.sum as f64 + r) / count as f64 * quantum).clamp(0.0, LIMITS[j]);
        if r == 0.0 {
            continue;
        }
        let free = if b.interior != 0 {
            b.interior
        } else if r > 0.0 {
            b.zeros
        } else {
            count - b.zeros
        };
        if free == 0 {
            return Err("infeasible inventory".into());
        }
        shift[j] = r * quantum / free as f64;
    }

    let mut extreme = [0.0_f64; 2];
    for c in &mut out {
        let mut values = fields(*c);
        for j in 0..4 {
            let x = values[j];
            let movable = if bins[j].interior != 0 {
                x > 0.0 && x < LIMITS[j]
            } else {
                (x == 0.0 && shift[j] > 0.0) || (x == LIMITS[j] && shift[j] < 0.0)
            };
            if movable {
                values[j] += shift[j];
            }
        }
        *c = cell(values);
        extreme[0] = extreme[0].max(c.a - c.b);
        extreme[1] = extreme[1].max(c.b - c.a);
    }

    // Reachable states have |a-b| <= 1. External checkpoints may touch
    // 1.25. If rounding crosses that boundary, a common contraction of
    // a and b toward their own means preserves both inventories.
    if extreme.iter().any(|&d| d > DIFFERENCE) {
        let mut factor = 1.0_f64;
        for (d, center) in extreme
            .into_iter()
            .zip([mean[0] - mean[1], mean[1] - mean[0]])
        {
            if center.abs() > DIFFERENCE + 2e-12 {
                return Err("infeasible reactant means".into());
            }
            if d > DIFFERENCE {
                factor = factor.min(if center >= DIFFERENCE {
                    0.0
                } else {
                    (DIFFERENCE - center) / (d - center)
                });
            }
        }
        for c in &mut out {
            c.a = (mean[0] + factor * (c.a - mean[0])).clamp(0.0, LIMITS[0]);
            c.b = (mean[1] + factor * (c.b - mean[1])).clamp(0.0, LIMITS[1]);
            // At most roundoff or the input tolerance remains.
            if c.a - c.b > DIFFERENCE {
                c.a = (c.b + DIFFERENCE).next_down();
            } else if c.b - c.a > DIFFERENCE {
                c.b = (c.a + DIFFERENCE).next_down();
            }
        }
    }
    Ok(out)
}

/// Decode a complete record and validate it before handing cells to the solver.
pub fn decode(bytes: &[u8]) -> Result<(usize, u64, Vec<Cell>), String> {
    if bytes.len() < HEADER + HASH || &bytes[..3] != MAGIC {
        return Err("invalid record header".into());
    }
    let bits = bytes[3];
    let side = u32::from_le_bytes(bytes[4..8].try_into().unwrap()) as usize;
    let seed = u64::from_le_bytes(bytes[8..16].try_into().unwrap());
    if size(side, bits) != Some(bytes.len()) {
        return Err("invalid precision, dimensions or length".into());
    }
    let (data, hash) = bytes.split_at(bytes.len() - HASH);
    if &Sha256::digest(data)[..] != hash {
        return Err("record digest mismatch".into());
    }
    let cells = if bits == 64 {
        data[HEADER..]
            .chunks_exact(32)
            .map(|b| cell(doubles(b)))
            .collect()
    } else {
        let (body, tail) = data.split_at(data.len() - 32);
        unpack(&body[HEADER..], bits, doubles(tail))?
    };
    if cells.iter().all(|&c| valid(c)) {
        Ok((side, seed, cells))
    } else {
        Err("invalid decoded state".into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use causal_matter::mineral::{Model, Pulse, Water, PATCHES};

    const SEED: u64 = 17;
    const MODES: [u8; 4] = [8, 12, 16, 64];

    fn same_inventory(n: usize, x: &[Cell], s: usize, y: &[Cell]) {
        let a = fields(Model::new(n, SEED).inventory(x));
        let b = fields(Model::new(s, SEED).inventory(y));
        for (u, v) in a.into_iter().zip(b) {
            assert!((u - v).abs() < 2e-13, "{u} vs {v}");
        }
    }

    #[test]
    fn bit_layout_and_record_lengths() {
        let mut cells = vec![Cell::default(); 64];
        cells[0] = Cell {
            a: 1.3 * 0x321 as f64 / 4095.0,
            b: 1.3 * 0xabc as f64 / 4095.0,
            t: 0xfe7 as f64 / 4095.0,
            m: 0.25 * 0x654 as f64 / 4095.0,
        };
        cells[1].a = -0.0;
        for bits in MODES {
            let bytes = encode(4, SEED, &cells, 4, bits);
            let overhead = if bits == 64 { 48 } else { 80 };
            assert_eq!(bytes.len(), overhead + 64 * usize::from(bits / 2));
            if bits == 12 {
                assert_eq!(&bytes[16..22], &[0x21, 0xc3, 0xab, 0xe7, 0x4f, 0x65]);
            }
            let (s, key, y) = decode(&bytes).unwrap();
            assert_eq!((s, key), (4, SEED));
            if bits == 64 {
                assert_eq!(y[1].a.to_bits(), (-0.0_f64).to_bits());
                assert_eq!(bytes, encode(s, key, &y, s, 64));
            }
            same_inventory(4, &cells, s, &y);
        }
    }

    #[test]
    fn restriction_keeps_coordinates_and_all_four_integrals() {
        for n in [8_usize, 12, 32] {
            let x = (0..n.pow(3))
                .map(|i| {
                    let [u, v, w] =
                        [i % n, i / n % n, i / (n * n)].map(|j| (j as f64 + 0.5) / n as f64);
                    Cell {
                        a: u,
                        b: v,
                        t: w,
                        m: u * w * CAPACITY,
                    }
                })
                .collect::<Vec<_>>();
            for bits in MODES {
                let bytes = encode(n, SEED, &x, 4, bits);
                let (s, key, y) = decode(&bytes).unwrap();
                assert_eq!((s, key), (4, SEED));
                same_inventory(n, &x, s, &y);
                if bits == 64 {
                    for (i, c) in y.iter().enumerate() {
                        let [u, v, w] = [i % 4, i / 4 % 4, i / 16].map(|j| (j as f64 + 0.5) / 4.0);
                        assert_eq!([c.a, c.b, c.t, c.m], [u, v, w, CAPACITY * u * w]);
                    }
                }
            }
        }
    }

    #[test]
    fn subquantum_material_and_empty_fields() {
        for bits in MODES {
            let mut x = vec![Cell::default(); 64];
            let (_, _, y) = decode(&encode(4, SEED, &x, 4, bits)).unwrap();
            assert_eq!(x, y);
            x.fill(Cell {
                m: CAPACITY,
                ..Cell::default()
            });
            x[0].t = 1e-7;
            x[1].m -= 1e-7;
            let (_, _, y) = decode(&encode(4, SEED, &x, 4, bits)).unwrap();
            same_inventory(4, &x, 4, &y);
            assert!(y
                .iter()
                .all(|c| c.a == 0.0 && c.b == 0.0 && c.m <= CAPACITY));
            assert!(y.iter().any(|c| c.t > 0.0));
        }
    }

    #[test]
    fn extreme_admitted_states_stay_in_the_model() {
        for bits in MODES {
            for period in [1, 2, 7, 64] {
                let x = (0..64)
                    .map(|i| {
                        let b = (i % 6) as f64 * 0.01;
                        let a = b + DIFFERENCE;
                        let (a, b) = if i % period == 0 { (b, a) } else { (a, b) };
                        Cell {
                            a,
                            b,
                            t: f64::from(i % 2 == 0),
                            m: CAPACITY,
                        }
                    })
                    .collect::<Vec<_>>();
                let (_, _, mut y) = decode(&encode(4, SEED, &x, 4, bits)).unwrap();
                same_inventory(4, &x, 4, &y);
                assert!(y.iter().all(|c| (c.a - c.b).abs() <= DIFFERENCE));
                Model::new(4, SEED).advance(&mut y, &Pulse::default());
            }
        }
    }

    #[test]
    fn exact_restart_after_clogging_and_compact_repeatability() {
        let model = Model::new(8, SEED);
        let mut x = model.initial();
        let both = Pulse {
            baths: [Some(Water {
                a: 1.0,
                b: 1.0,
                t: 0.0,
            }); PATCHES],
            ..Pulse::default()
        };
        for _ in 0..4 {
            model.advance(&mut x, &both);
        }
        assert!(x.iter().any(|c| c.m > CAPACITY * 0.95));
        let wash = Pulse {
            baths: [Some(Water::default()); PATCHES],
            ..Pulse::default()
        };
        let direct = model.advance(&mut x.clone(), &wash);
        for bits in MODES {
            let checkpoint = encode(8, SEED, &x, 8, bits);
            assert_eq!(checkpoint, encode(8, SEED, &x, 8, bits));
            let (s, key, mut y) = decode(&checkpoint).unwrap();
            same_inventory(8, &x, s, &y);
            let (_, _, mut z) = decode(&checkpoint).unwrap();
            let report = Model::new(s, key).advance(&mut y, &wash);
            assert_eq!(report, model.advance(&mut z, &wash));
            assert_eq!(y, z);
            if bits == 64 {
                assert_eq!(report, direct);
            }
        }
    }

    fn resign(bytes: &mut [u8]) {
        let (data, hash) = bytes.split_at_mut(bytes.len() - HASH);
        hash.copy_from_slice(&Sha256::digest(data));
    }

    #[test]
    fn reject_illegal_source_dimensions_and_nonphysical_fields() {
        use std::panic::catch_unwind;
        let mut x = vec![Cell::default(); 8_usize.pow(3)];
        assert!(catch_unwind(|| encode(0, SEED, &[], 4, 8)).is_err());
        assert!(catch_unwind(|| encode(8, SEED, &x, 6, 16)).is_err());
        assert!(catch_unwind(|| encode(8, SEED, &x[..64], 4, 64)).is_err());
        assert!(catch_unwind(|| encode(8, SEED, &x, 4, 32)).is_err());
        x[511].m = CAPACITY + 1e-7;
        assert!(catch_unwind(|| encode(8, SEED, &x, 4, 8)).is_err());
        x[511].m = f64::NAN;
        assert!(catch_unwind(|| encode(8, SEED, &x, 8, 64)).is_err());
    }

    #[test]
    fn corruption_invalid_dimensions_and_impossible_states_are_rejected() {
        let empty = vec![Cell::default(); 64];
        let original = encode(4, SEED, &empty, 4, 12);
        for end in 0..original.len() {
            assert!(decode(&original[..end]).is_err());
        }
        for i in 0..original.len() {
            let mut bad = original.clone();
            bad[i] ^= 1;
            assert!(decode(&bad).is_err());
        }
        let mut bad = original.clone();
        bad.push(0);
        assert!(decode(&bad).is_err());
        for side in [0_u32, 2, 5, 8, u32::MAX - 1] {
            let mut bad = original.clone();
            bad[4..8].copy_from_slice(&side.to_le_bytes());
            resign(&mut bad);
            assert!(decode(&bad).is_err());
        }
        for value in [f64::NAN, 0.5001, -0.01] {
            let mut bad = original.clone();
            let at = bad.len() - HASH - 32;
            bad[at..at + 8].copy_from_slice(&value.to_le_bytes());
            resign(&mut bad);
            assert!(decode(&bad).is_err());
        }
        for value in [f64::INFINITY, f64::NAN, 1.26, -0.01] {
            let mut bad = encode(4, SEED, &empty, 4, 64);
            bad[HEADER..HEADER + 8].copy_from_slice(&value.to_le_bytes());
            resign(&mut bad);
            assert!(decode(&bad).is_err());
        }
    }
}
