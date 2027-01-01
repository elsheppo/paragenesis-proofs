//! Exact rational one-voltage attack. Exhaust every interior edge mask,
//! including all hidden fair labels in the inlet component. No floats.
use causal_matter::create::tape::TestCoins;
use rayon::prelude::*;
const N: usize = 9;
const V: usize = 1 << N;
const BITS: [u32; 8] = [0, 2, 4, 8, 12, 16, 24, 32];
fn test(mask: usize, mixed: bool) -> [[u64; 4]; 8] {
    let mut a = [[0i128; N]; N];
    let mut rng = TestCoins(1391823);
    let mut edge = |i: usize, j: usize, on: bool| {
        let w = 128 + if mixed { (rng.word() % 129) as i128 } else { 0 };
        if on {
            a[i][i] += w;
            a[j][j] += w;
            a[i][j] -= w;
            a[j][i] -= w;
        }
    };
    let mut k = 0;
    for i in 0..N {
        for j in [1, 3] {
            if i + j < N && (j == 3 || i % 3 < 2) {
                edge(i, i + j, mask & (1 << k) != 0);
                k += 1;
            }
        }
    }
    assert_eq!(k, 12);
    for pair in [0, 1, 2, 5, 8, 7, 6, 3, 0].windows(2) {
        edge(pair[0], pair[1], true);
    }
    for (i, row) in a.iter_mut().enumerate() {
        row[i] += 128;
    }
    // Expand the first eight columns (excluding the inlet column) by
    // row subsets. Moving column 4 to the end has positive sign.
    let mut minors = [0i128; V];
    minors[0] = 1;
    for rows in 1..V - 1 {
        let j = (rows.count_ones() - 1) as usize;
        let mut v = 0;
        for (i, row) in a.iter().enumerate() {
            if rows & (1 << i) == 0 {
                continue;
            }
            let term = minors[rows ^ (1 << i)] * row[j + usize::from(j >= 4)];
            v += if (rows >> (i + 1)).count_ones() % 2 == 0 {
                term
            } else {
                -term
            };
        }
        minors[rows] = v;
    }
    let cof: [i128; N] = std::array::from_fn(|i| {
        if i % 2 == 0 {
            minors[V - 1 - (1 << i)]
        } else {
            -minors[V - 1 - (1 << i)]
        }
    });
    let det = cof
        .iter()
        .enumerate()
        .map(|(i, v)| a[i][4] * v)
        .sum::<i128>();
    assert!(det > 0 && cof.iter().all(|&x| x >= 0));
    assert_eq!(det, 128 * cof.iter().sum::<i128>());
    let mut sums = vec![0i128];
    for w in cof.into_iter().filter(|x| *x != 0) {
        for i in 0..sums.len() {
            sums.push(sums[i] + w * 128);
        }
    }
    let k = if mask & ((1 << 3) | (1 << 5) | (1 << 7) | (1 << 8)) == 0 {
        2
    } else {
        V
    };
    // Four interior incident edges. With the boundary cycle active,
    // reaching any of its vertices reaches every boundary vertex.
    assert_eq!(sums.len(), k, "mask {mask}");
    sums.sort_unstable();
    let scale = |mut y: i128, b: u32| {
        if b == 0 {
            return y;
        }
        let mut u = 0;
        for _ in 0..b {
            y *= 2;
            u *= 2;
            if y >= det {
                y -= det;
                u += 1;
            }
        }
        u
    };
    BITS.map(|b| {
        let mut prev = -1;
        let mut count = 0;
        for &v in &sums {
            let u = scale(v, b);
            count += u64::from(u != prev);
            prev = u;
        }
        [
            1,
            sums.len() as u64,
            count,
            u64::from(count as usize == sums.len()),
        ]
    })
}
fn main() {
    println!("profile\tfraction_bits\tgraphs\tlabelings\tdistinct_within_graph\tinjective_graphs");
    for mixed in [false, true] {
        let totals = (0..4096)
            .into_par_iter()
            .map(|mask| test(mask, mixed))
            .reduce(
                || [[0; 4]; 8],
                |a, b| std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j])),
            );
        for (j, [graphs, labels, unique, exact]) in totals.into_iter().enumerate() {
            let profile = if mixed { "heterogeneous" } else { "equal" };
            let precision = if j == 0 {
                "exact".to_owned()
            } else {
                BITS[j].to_string()
            };
            println!("{profile}\t{precision}\t{graphs}\t{labels}\t{unique}\t{exact}");
        }
        if mixed {
            assert_eq!(totals[0][3], 4096);
            assert!(totals[1][3] < 4096);
        } else {
            assert!(totals[0][3] < 4096);
        }
    }
}
