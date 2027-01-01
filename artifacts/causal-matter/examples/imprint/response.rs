//! Worst-case error over an entire cube of tracer boundary concentrations.
use super::{fit::Table, setup::*, Cell, Model, PATCHES as P};
use causal_matter::mineral::{Pulse, Water, BATH_VOLUME};
use rayon::prelude::*;

type Matrix = [[f64; P]; P]; // columns = experiment initiated on one bath
const DEN: u64 = 1 << 36;
struct Map {
    columns: Vec<Table>,
}
impl Map {
    fn train(degree: u32, rows: &[(usize, Matrix)]) -> Self {
        Self {
            columns: (0..P)
                .map(|j| {
                    Table::fit(
                        degree,
                        rows.iter()
                            .filter(|(i, _)| i.count_ones() <= degree)
                            .map(|(i, ref_matrix)| (*i, ref_matrix[j])),
                    )
                })
                .collect(),
        }
    }
    // Each input has 24 return paths and one retention account.
    fn operator(&self, key: usize) -> [[u64; P + 1]; P] {
        std::array::from_fn(|j| {
            let mut col = [0; P + 1];
            let raw: [f64; P] = std::array::from_fn(|i| self.columns[j].predict(key, i).0.max(0.));
            let divisor = raw.iter().sum::<f64>().max(1.);
            for (v, a) in col[..P].iter_mut().zip(raw) {
                *v = (DEN as f64 * a / divisor).floor() as u64;
            }
            col[P] = DEN.checked_sub(col[..P].iter().sum()).unwrap();
            col
        })
    }
}
fn evaluate(q: &[[u64; P + 1]; P], t: [u32; P]) -> [u128; P + 1] {
    let mut result = [0; P + 1];
    for (col, label) in q.iter().zip(t) {
        for (x, w) in result.iter_mut().zip(col) {
            *x += u128::from(*w) * u128::from(label);
        }
    }
    assert_eq!(
        result.iter().sum::<u128>(),
        u128::from(DEN) * t.into_iter().map(u128::from).sum::<u128>()
    );
    result
}
fn challenge(mode: usize) -> Pulse {
    let mut p = drive(|_| S, 0., 0.06);
    match mode {
        0 => (),
        1 => p = drive(|_| 0., 0., 0.06),
        2 => {
            for (i, b) in p.baths.iter_mut().enumerate() {
                *b = Some(if i / 4 % 2 == 0 {
                    Water {
                        a: 1.,
                        b: 0.,
                        t: 0.,
                    }
                } else {
                    Water {
                        a: 0.,
                        b: 0.8,
                        t: 0.,
                    }
                });
            }
        }
        _ => panic!(),
    }
    p
}
fn solve(model: &Model, base: &[Cell], key: usize, modes: usize) -> Vec<Matrix> {
    let mut x = write(model, base, key, 0.45);
    for _ in 0..24 {
        model.advance(&mut x, &drive(|_| S, 0., 0.12));
    }
    (0..modes)
        .map(|mode| {
            let p = challenge(mode);
            let cols: Matrix = std::array::from_fn(|j| {
                let mut drive = p;
                drive.baths[j].as_mut().unwrap().t = 1.;
                let report = model.advance(&mut x.clone(), &drive);
                let col = report.spent.map(|w| w.unwrap().t);
                assert!(
                    (col.iter().sum::<f64>() + report.inventory.t / BATH_VOLUME - 1.).abs() < 1e-10
                );
                col
            });
            // Test a nonbinary mixture by direct nonlinear integration.
            let mut mixed = p;
            for (i, v) in mixed.baths.iter_mut().enumerate() {
                v.as_mut().unwrap().t = ((5 * i + key) % 19) as f64 / 18.;
            }
            let r = model.advance(&mut x.clone(), &mixed);
            for (i, v) in r.spent.iter().enumerate() {
                let y: f64 = cols
                    .iter()
                    .zip(mixed.baths)
                    .map(|(col, b)| col[i] * b.unwrap().t)
                    .sum();
                assert!((v.unwrap().t - y).abs() < 1e-11);
            }
            cols
        })
        .collect()
}
// Exact maximum of a linear functional on [0,1]^P and its negative.
fn cube(coefficients: impl Iterator<Item = f64>) -> f64 {
    let (mut pos, mut neg) = (0., 0.);
    for x in coefficients {
        assert!(x.is_finite());
        pos += x.max(0.);
        neg += (-x).max(0.);
    }
    pos.max(neg)
}
fn measure(n: usize, mode: usize, rows: &[(usize, Matrix)], degree: u32) {
    let mut trained = 0;
    let cal: Vec<_> = rows
        .iter()
        .filter(|(i, _)| i.count_ones() <= degree)
        .copied()
        .collect();
    let t = if degree == depth(n) && matches!(n, 8 | 16) {
        unpack(&pack(n, mode, &cal)).unwrap().2
    } else {
        Map::train(degree, &cal)
    };
    let mut fail = 0;
    let mut worst = 0_f64;
    let mut stored = 0_f64;
    let mut where_id = 0;
    for &(id, ref target) in rows {
        let q = t.operator(id);
        let input = std::array::from_fn(|i| u32::MAX - (id * P + i) as u32);
        let _ = evaluate(&q, input);
        let residual = |i: usize| {
            cube((0..P).map(|j| {
                q[j][i] as f64 / DEN as f64
                    - if i < P {
                        target[j][i]
                    } else {
                        1. - target[j].iter().sum::<f64>()
                    }
            }))
        };
        let one = (0..P).map(residual).fold(0., f64::max);
        let total = BATH_VOLUME * residual(P);
        if id.count_ones() <= degree {
            assert!(one.max(total) < 1e-8);
            trained += 1;
            continue;
        }
        if one > worst {
            worst = one;
            where_id = id;
        }
        stored = stored.max(total);
        fail += usize::from(one.max(total) > 0.01);
    }
    assert_eq!(trained, cal.len());
    println!(
        "{n}\t{mode}\t{degree}\t{trained}\t{}\t{}\t{fail}\t{worst:.9}\t{stored:.9}\t{where_id}",
        rows.len() - trained,
        trained * P * P * 8
    );
}
pub(super) fn run() {
    let n = std::env::args().nth(2).unwrap().parse::<usize>().unwrap();
    let modes = if n == 8 { 3 } else { 1 };
    let model = Model::new(n, 17);
    let b = warm(&model);
    // All words on small grids. Large grids include every degree-3 calibration and a fixed slice.
    let rows: Vec<_> = (0usize..4096)
        .into_par_iter()
        .filter(|i| n <= 16 || i.count_ones() <= 3 || *i % 31 == 3)
        .map(|i| (i, solve(&model, &b, i, modes)))
        .collect();
    println!("side\tmode\tdegree\tcalibrations\tother\tshared_bytes\tfail_1pct\tworst_bath\tworst_inventory\tworst_id");
    for mode in 0..modes {
        let data: Vec<_> = rows.iter().map(|(i, y)| (*i, y[mode])).collect();
        for d in [1, 2, 3] {
            measure(n, mode, &data, d);
        }
    }
}
#[test]
fn signs_are_exact() {
    let v = [0.32, -0.5, 0.12, 0.2, -0.05];
    let all = (0..32)
        .map(|i| {
            v.iter()
                .enumerate()
                .filter(|(j, _)| i & (1 << j) != 0)
                .map(|(_, x)| x)
                .sum::<f64>()
                .abs()
        })
        .fold(0., f64::max);
    assert_eq!(cube(v.into_iter()), all);
}

// Wire file holds physical calibration columns, with low-order terms recovered on load.
// The file version fixes geometry (17), write protocol, port order and dose.
use sha2::{Digest, Sha256};
fn depth(n: usize) -> u32 {
    if n == 8 {
        2
    } else {
        3
    }
}
fn wire_len(n: usize) -> usize {
    (if n == 8 { 79 } else { 299 }) * P * P * 8
}
fn pack(n: usize, mode: usize, rows: &[(usize, Matrix)]) -> Vec<u8> {
    let mut b = vec![b'M', b'A', b'P', 2, n as u8, mode as u8];
    for ((id, cols), k) in rows
        .iter()
        .zip((0usize..4096).filter(|k| k.count_ones() <= depth(n)))
    {
        assert_eq!(*id, k);
        for v in cols.iter().flatten() {
            b.extend(v.to_le_bytes());
        }
    }
    assert_eq!(b.len(), 6 + wire_len(n));
    b.extend(Sha256::digest(&b));
    b
}
fn unpack(b: &[u8]) -> Option<(usize, usize, Map)> {
    let size = wire_len(*b.get(4)? as usize);
    if b.len() != 6 + size + 32
        || b[..4] != [b'M', b'A', b'P', 2]
        || Sha256::digest(&b[..6 + size])[..] != b[6 + size..]
    {
        return None;
    }
    let (n, mode) = (b[4] as usize, b[5] as usize);
    if !(n == 8 && mode <= 2 || n == 16 && mode == 0) {
        return None;
    }
    let mut vals = b[6..6 + size]
        .chunks_exact(8)
        .map(|v| f64::from_le_bytes(v.try_into().unwrap()));
    let train: Vec<_> = (0usize..4096)
        .filter(|k| k.count_ones() <= depth(n))
        .map(|k| {
            (
                k,
                std::array::from_fn(|_| std::array::from_fn(|_| vals.next().unwrap())),
            )
        })
        .collect();
    if train.iter().any(|(_, m): &(usize, Matrix)| {
        m.iter().any(|col| {
            col.iter().any(|x| !(0.0..=1.0).contains(x)) || col.iter().sum::<f64>() > 1. + 1e-10
        })
    }) {
        return None;
    }
    Some((n, mode, Map::train(depth(n), &train)))
}
pub(super) fn serve() {
    let args: Vec<_> = std::env::args().collect();
    if args[1] == "--build-map" {
        assert_eq!(args.len(), 3);
        let n = args[2].parse::<usize>().unwrap();
        assert!(matches!(n, 8 | 16));
        let model = Model::new(n, 17);
        let b = warm(&model);
        let modes = if n == 8 { 3 } else { 1 };
        let rows: Vec<_> = (0usize..4096)
            .into_par_iter()
            .filter(|i| i.count_ones() <= depth(n))
            .map(|i| (i, solve(&model, &b, i, modes)))
            .collect();
        for mode in 0..modes {
            let cal: Vec<_> = rows.iter().map(|(i, y)| (*i, y[mode])).collect();
            let blob = pack(n, mode, &cal);
            let path = format!("out/assay-{n}-{mode}.map");
            println!("{path} {} {:x}", blob.len(), Sha256::digest(&blob));
            std::fs::write(path, blob).unwrap();
        }
    } else {
        assert_eq!(
            args.len(),
            5,
            "--read-map FILE 12_BIT_WORD 24_COMMA_SEPARATED_U32_CONCENTRATIONS"
        );
        let data = std::fs::read(&args[2]).unwrap();
        let (n, mode, map) = unpack(&data).expect("damaged assay");
        let key = args[3].parse::<usize>().unwrap();
        assert!(key < 4096);
        let input: Vec<u32> = args[4].split(',').map(|x| x.parse().unwrap()).collect();
        let q = map.operator(key);
        let res = evaluate(&q, input.try_into().unwrap());
        println!(
            "side={n} mode={mode} word={key} denominator={} spent={:?} retained={} total={}",
            u128::from(u32::MAX) * u128::from(DEN),
            &res[..P],
            res[P],
            res.iter().sum::<u128>()
        );
    }
}
#[test]
fn wire_and_reordered_queries() {
    let col: Matrix =
        std::array::from_fn(|j| std::array::from_fn(|i| if i == j { 0.6 } else { 0.01 }));
    let data: Vec<_> = (0usize..4096)
        .filter(|i| i.count_ones() <= 2)
        .map(|i| (i, col))
        .collect();
    let mut bytes = pack(8, 1, &data);
    let (_, _, map) = unpack(&bytes).unwrap();
    let x = map.operator(2981);
    let _ = map.operator(7);
    assert_eq!(x, map.operator(2981));
    assert_eq!(x, Map::train(2, &data).operator(2981));
    assert!(unpack(&bytes[1..]).is_none());
    bytes[10] ^= 1;
    assert!(unpack(&bytes).is_none());
}
