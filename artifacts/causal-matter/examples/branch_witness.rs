//! Exact second-gate witness by Cramer's rule. A matched pair moves the
//! first capture to the opposite end of the same competing passage.
use causal_matter::branching::Model;
type Matrix = [[i128; 8]; 8];

fn det(mut a: Matrix) -> i128 {
    let mut old = 1;
    let mut sign = 1;
    for i in 0..7 {
        if a[i][i] == 0 {
            let Some(j) = (i + 1..8).find(|&j| a[j][i] != 0) else {
                return 0;
            };
            a.swap(i, j);
            sign = -sign;
        }
        for j in i + 1..8 {
            for r in i + 1..8 {
                let v = a[i][i] * a[j][r] - a[i][r] * a[j][i];
                assert_eq!(v % old, 0);
                a[j][r] = v / old;
            }
        }
        old = a[i][i];
    }
    sign * a[7][7]
}
fn step(old: [i128; 8], cut: usize) -> ([i128; 8], i128) {
    let mut a = [[0; 8]; 8];
    let mut rhs = [0; 8];
    for i in 0..8 {
        let v = if i < 6 { 1 } else { 6 };
        a[i][i] = 2 * v;
        if i != cut {
            rhs[i] = old[i] * v;
        }
    }
    for (u, v) in [
        (6, 0),
        (0, 1),
        (1, 2),
        (2, 7),
        (6, 3),
        (3, 4),
        (4, 5),
        (5, 7),
    ] {
        if u == cut || v == cut {
            continue;
        }
        a[u][u] += 1;
        a[v][v] += 1;
        a[u][v] -= 1;
        a[v][u] -= 1;
    }
    let d = det(a);
    assert!(d > 0);
    (
        std::array::from_fn(|j| {
            let mut b = a;
            for i in 0..8 {
                b[i][j] = rhs[i];
            }
            det(b)
        }),
        d,
    )
}
fn witness(cut: usize, tip: i128) -> bool {
    let (first, d1) = step([16, 16, 16, 17, 17, 17, 17, 15], 8);
    let (second, d2) = step(first, cut);
    let den = 16 * d1 * d2;
    let num = first[2] * d2 + second[2];
    let diff = (9 * den / 8 - num) * 65536 - tip * den;
    let survives = diff > 0;
    let mut w = Model {
        m: 2,
        k: 3,
        x: vec![0.; 6],
        y: vec![0.5, 0.5, 0.5, 1., 1., 1.],
        z: vec![0.25, 0.75],
    };
    w.x[cut] = 1.;
    w.x[2] = tip as f64 / 65536.;
    let mut bath = w.start(true);
    let before = bath.mass();
    bath.tick(&w.x, true);
    assert_eq!(bath.paths(), 1);
    for (i, &x) in first[..6].iter().enumerate() {
        let height = if i == cut {
            65536
        } else if i == 2 {
            tip
        } else {
            0
        };
        assert_eq!(height * 16 * d1 + x * 65536 >= 65536 * 18 * d1, i == cut);
    }
    bath.tick(&w.x, true);
    assert_eq!(bath.paths(), usize::from(survives));
    assert!((bath.deposit[2] - num as f64 / den as f64).abs() < 1e-13);
    let b = bath.pulse()[7];
    let old = bath.deposit[7];
    bath.tick(&w.x, false);
    let post = bath.deposit[7] - old;
    assert!(post > 0. && (bath.mass() - before).abs() < 1e-12);
    println!(
        "{cut}\t{tip}\t{num}\t{den}\t{diff}\t{survives}\t{b:.12}\t{post:.12}\t{:.12}",
        bath.trapped
    );
    survives
}
fn main() {
    println!("other_cut\tinitial_tip_over_65536\tdeposited_num\tdeposited_den\tmargin_num_over_den_times_65536\topen\tpulse_B\ttick3_native_B\ttrapped");
    // Same initial height in both rows of the table.
    assert_ne!(witness(3, 25295), witness(5, 25295));
}
#[test]
fn flips() {
    main();
}
