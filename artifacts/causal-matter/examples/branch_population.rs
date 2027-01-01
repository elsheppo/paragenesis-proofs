//! Heterogeneous first outlets, including a finite storage-only reversal.
use causal_matter::branching::{Kernel, Model, W};

fn charge(k: usize, y: f64, alpha: f64) -> f64 {
    let r = 2. * 3f64.sqrt();
    let rho = 2. - r / 2.;
    let v = alpha * k as f64;
    let d = 2. * v + 1. - rho;
    let a = v * (y / 8.) / d;
    let b = (v + rho / r) * a / d;
    rho * ((1. + 1. / r) * a + b)
}
fn price(g: f64, j: f64) -> f64 {
    let f = |a: f64| ((g + W - a) / (2. * W)).clamp(0., 1.);
    1. + 27. / 28. * (1. - (2. * f(3. / 64. - 0.75 * j) + 3. * f(1. / 64.)) / 56.)
}
fn mark(i: usize, m: usize) -> f64 {
    W * ((2 * i + 1) as f64 / m as f64 - 1.)
}

#[cfg(test)]
fn enumerate(g: f64, j: f64, n: usize) -> f64 {
    let mut fail = 0;
    for r in 0..n {
        let u = mark(r, n);
        for x in 0..14 {
            for y in 0..4 {
                // Try one more geometry bit or use both digits on fluid.
                let a = x as f64 / 32. + g >= 27. / 64. + u;
                let b = (x / 4) as f64 / 8. + g + j * y as f64 / 4. >= 27. / 64. + u;
                if !a && !b {
                    fail += 1;
                }
            }
        }
    }
    1. + 27. / 28. * fail as f64 / (56 * n) as f64
}

fn storage_pair(k: usize, m: usize) {
    let mut w = Model {
        m,
        k,
        x: vec![0.; m * k],
        y: vec![0.; m * k],
        z: vec![0.; m],
    };
    let u = (0..m).map(|i| mark(i, m)).collect::<Vec<_>>();
    let mid = 0.5 * (charge(k, 0.5, 1.) + charge(k, 0.5, 2.)) - 1. / 64.;
    let i = (0..m)
        .min_by(|&i, &j| (u[i] - mid).abs().total_cmp(&(u[j] - mid).abs()))
        .unwrap();
    for x in w.x.chunks_exact_mut(k) {
        x[0] = 0.5;
    }
    w.x[k * i] = 13. / 32.;
    let kit = Kernel::with_loading(k, 0.5);
    let diag = kit.a[0][0].mid();
    let theta = kit.tilt(0., 0).entrance;
    for alpha in [1., 2.] {
        let g = charge(k, 0.5, alpha);
        let mut bath = w.reservoirs(false, 0.5, [alpha, 3. - alpha]);
        let start = bath.mass();
        assert_eq!(start, (3. + 15. / 16.) * (m * k) as f64);
        bath.grow_marked(&w.x, &u);
        assert_eq!(bath.paths(), m);
        bath.grow_marked(&w.x, &u);
        let measured = bath.deposit[k * i] - 45. / 64.;
        assert!((measured - g).abs() < 2. * (2. - 3f64.sqrt()).powi(k as i32) * k as f64 + 2e-12);
        let open = bath.paths();
        assert_eq!(open, usize::from(alpha == 1.));
        let pulse = bath.pulse()[m * k + 1];
        assert_eq!(pulse > 0.125, open > 0);
        assert!((bath.mass() / start - 1.).abs() < 2e-11);
        println!("{k}\t{m}\t{alpha}\t{i}\t{:.12}\t{g:.12}\t{measured:.12}\t{open}\t{pulse:.10}\t{:.12}\t{:.12}\t{:.12}",u[i],price(g,diag),theta.lo,theta.hi);
    }
}
fn main() {
    println!("k\tm\tA_storage\trow\tfront_offset\tcold_excess\tactual_excess\tpaths\tB_label\tasymptotic_center_coeff\ttheta_lo\ttheta_hi");
    for k in [32, 64, 128, 256, 512] {
        storage_pair(k, 4096);
    }
}

#[test]
fn real_flip() {
    storage_pair(64, 2048);
}
#[test]
fn population_prices() {
    for k in [512, 1024] {
        for y in [0.495, 0.5, 0.505] {
            let a = Kernel::with_loading(k, y);
            let j = a.a[0][0].mid();
            for alpha in [1., 2.] {
                let g = charge(k, y, alpha);
                let n = 4096;
                assert!((enumerate(g, j, n) - price(g, j)).abs() <= 0.09 / n as f64);
                let rear = charge(k, 1. - y, 3. - alpha);
                assert!(rear < 1. / 64. && rear + 0.75 * j > 3. / 64.);
                assert!(g + W + 0.5 * (j + 0.015683) < 3. / 64.);
                assert!(g - W < 3. / 64. - 0.75 * j && g + W > 1. / 64.);
            }
        }
    }
}
#[test]
fn sparse_lower_corners() {
    for k in 10usize..=18 {
        let m = 1 << (k - 3);
        let mut w = Model {
            m,
            k,
            x: vec![0.; m * k],
            y: vec![0.; m * k],
            z: vec![0.; m],
        };
        for x in w.x.chunks_exact_mut(k) {
            x[0] = 0.5;
        }
        // f=8 * 2^-k for this harsher forced perturbation, one fully hot row.
        w.y[..k].fill(1.);
        w.x[0] = 1.;
        for alpha in [1., 2.] {
            let mut b = w.reservoirs(false, 0.5, [alpha, 3. - alpha]);
            let offsets = vec![0.; m];
            b.grow_marked(&w.x, &offsets);
            b.grow_marked(&w.x, &offsets);
            let gap = b.deposit[k] - 45. / 64. - charge(k, 0.5, alpha);
            assert!(gap > 0. && gap < 2f64.powi(-(k as i32)));
        }
    }
}
