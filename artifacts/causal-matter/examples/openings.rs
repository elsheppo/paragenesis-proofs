//! Replay the complete cut histograms from independent prefix bounds.
//! Geometric inputs are never sampled. A failed test signals a discrepancy.
use causal_matter::aperture::{envelope, Slit, CRITICAL, STEPS};
use rayon::prelude::*;

fn histogram(slits: &mut [Slit], first: usize, depth: usize) -> (u64, u64, u64) {
    let p = envelope(slits);
    let left = slits.len() - first;
    match p.cut {
        [6, 6] => (1 << left, 0, 1),
        [7, 7] => (0, 1 << left, 1),
        [6, 7] if left > 0 => {
            let h = slits[first].height;
            slits[first].height.hi = h.lo;
            let a = histogram(slits, first + 1, depth + 1);
            slits[first].height.lo = h.hi;
            slits[first].height.hi = h.hi;
            let b = histogram(slits, first + 1, depth + 1);
            slits[first].height = h;
            (a.0 + b.0, a.1 + b.1, 1 + a.2 + b.2)
        }
        _ => panic!(
            "numerical refusal at depth {depth}, {:?} {:?}",
            p.cut,
            &slits[1..]
        ),
    }
}
fn make(n: usize, k: usize, q: usize, group: usize) -> Vec<Slit> {
    let (low, high) = if group == 0 {
        (0.0625, 0.1875)
    } else {
        (0.03125, 0.21875)
    };
    let mut slits = vec![Slit::main(CRITICAL)];
    for i in 1..=n {
        let h = if i <= k && q >> (i - 1) & 1 == 1 {
            high
        } else {
            low
        };
        let mut s = Slit::branch(i, h);
        if i > k {
            s.height.hi = high;
        }
        if group == 0 {
            s.beta = i as f64 / 128.;
            s.alpha = 0.75 + s.beta;
        }
        slits.push(s);
    }
    slits
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let n = args[1].parse::<usize>().unwrap();
    let k = args[2].parse::<usize>().unwrap();
    assert!((1..=30).contains(&n) && k <= n && k <= 12);
    let path = std::fs::read_to_string(&args[3]).unwrap();
    let rows: Vec<_> = path.lines().skip(1).collect();
    assert_eq!(rows.len(), 2 << k);
    for group in 0..2 {
        let data: Vec<_> = (0..1 << k)
            .into_par_iter()
            .map(|q| {
                let row = rows[(group << k) + q];
                let v: Vec<_> = row.split('\t').map(|s| s.parse::<f64>().unwrap()).collect();
                assert!(v.iter().all(|f| f.is_finite() && *f >= 0.));
                assert_eq!(v.len(), 6 + 2 * STEPS);
                assert_eq!(v[0], group as f64);
                assert_eq!(v[1], q as f64);
                let mut slits = make(n, k, q, group);
                let (a, b, nodes) = histogram(&mut slits, k + 1, k);
                assert_eq!((v[2], v[3]), (a as f64, b as f64));
                let mut max_err = 0f64;
                for end in [0, 1] {
                    let mut world = slits.clone();
                    for s in &mut world[k + 1..] {
                        if end == 0 {
                            s.height.hi = s.height.lo;
                        } else {
                            s.height.lo = s.height.hi;
                        }
                    }
                    let z = envelope(&world);
                    for t in 1..=STEPS {
                        let x = v[6 + 2 * (t - 1) + end];
                        let expected = z.mass[t];
                        let e = (expected.mid() - x).abs();
                        max_err = max_err.max(e);
                        assert!(e < 1e-12 && expected.width() < 1e-12);
                    }
                }
                assert!(v[5] < 1e-12 && v[4] > 0.);
                (a, b, nodes, max_err, v[4], v[5])
            })
            .collect();
        let sum = |i: usize| data.iter().map(|x| [x.0, x.1, x.2][i]).sum::<u64>();
        let mixed = data.iter().filter(|r| r.0 > 0 && r.1 > 0).count();
        let max_err = data.iter().map(|r| r.3).fold(0., f64::max);
        let drift = data.iter().map(|r| r.5).fold(0., f64::max);
        let margin = data.iter().map(|r| r.4).fold(1., f64::min);
        assert_eq!(sum(0) + sum(1), 1 << n);
        println!("group={group} n={n} prefix={k} cut6={} cut7={} mixed={mixed} nodes={} max_err={max_err:.5e} drift={drift:.5e} min_margin={margin:.5e}",sum(0),sum(1),sum(2));
    }
}
