//! Independent finite volumes on a half-interval for each pulse age.
//! End reservoir solved by eliminating the interior cells at each tick.
use causal_matter::network::exchange::residence::bundle::{Bundle, Report};
struct Mesh {
    n: usize,
    dx: f64,
    inverse: Vec<f64>,
    lift: Vec<f64>,
}
impl Mesh {
    fn new(n: usize) -> Self {
        let dx = 0.5 / n as f64;
        let g = 1. / dx;
        let mut inverse = vec![0.; n];
        for i in 0..n {
            let diag = dx
                + if i == 0 {
                    3. * g
                } else if i + 1 == n {
                    g
                } else {
                    2. * g
                };
            inverse[i] = (diag - if i == 0 { 0. } else { g * g * inverse[i - 1] }).recip()
        }
        let mut a = Self {
            n,
            dx,
            inverse,
            lift: vec![],
        };
        a.lift = vec![0.; n];
        a.lift[0] = 2. * g;
        Self::solve(&a.inverse, g, &mut a.lift);
        a
    }
    fn solve(p: &[f64], g: f64, v: &mut [f64]) {
        for i in 1..v.len() {
            v[i] += g * p[i - 1] * v[i - 1]
        }
        let mut next = 0.;
        for (x, &u) in v.iter_mut().zip(p).rev() {
            *x = u * (*x + g * next);
            next = *x;
        }
    }
    fn update(&self, v: &mut [f64]) {
        for x in v.iter_mut() {
            *x *= self.dx
        }
        Self::solve(&self.inverse, 1. / self.dx, v)
    }
    fn pulse(&self, v: &mut [f64], y: f64) {
        for (x, u) in v.iter_mut().zip(&self.lift) {
            *x += y * u
        }
    }
    fn simulate(&self, groups: &[(f64, Vec<f64>)], report: &Report) -> [f64; 6] {
        let mut cells: Vec<_> = groups
            .iter()
            .map(|(a, p)| {
                let mut c = vec![0.; self.n];
                for &v in p.iter().rev() {
                    self.update(&mut c);
                    self.pulse(&mut c, v)
                }
                (*a, c)
            })
            .collect();
        let fluid = |v: &[(f64, Vec<f64>)]| {
            self.dx
                * v.iter()
                    .map(|(a, c)| a * c.iter().sum::<f64>())
                    .sum::<f64>()
        };
        let mut expected = fluid(&cells);
        let mut solid = 0.;
        let mut trapped = 0.;
        let mut end = 0.;
        let mut seal = 0;
        let mut out = [0f64; 6];
        for (t, p) in [0., 0., 0., 64.375, 1., 0.].into_iter().enumerate() {
            let mut area = 0.;
            let mut back = 0.;
            for (a, c) in &mut cells {
                area += *a;
                self.update(c);
                back += *a * c[0] * 2. / self.dx;
            }
            end = (end + p + back) / (129. + area * 2. / self.dx * (1. - self.lift[0]));
            let dep = 128. * end;
            solid += dep;
            if t == 3 {
                out[5] = solid - 64. * groups.iter().map(|v| v.0).sum::<f64>()
            }
            expected += p;
            let cut = if area > 0. {
                (dep / (64. * area)).min(1.)
            } else {
                0.
            };
            if cut == 1. {
                seal = t + 1
            }
            for (a, c) in &mut cells {
                self.pulse(c, end);
                trapped += *a * cut * self.dx * c.iter().sum::<f64>();
                *a *= 1. - cut
            }
            out[0] = out[0].max((report.deposit[t].mid() - dep).abs());
            out[1] = out[1].max((report.height[t].mid() - area * (1. - cut)).abs());
            out[2] = out[2].max((expected - (end + solid + trapped + fluid(&cells))).abs())
        }
        out[3] = (trapped - report.trapped.mid()).abs();
        out[4] = f64::from(Some(seal) != report.clock());
        out
    }
}
fn initial() -> [(f64, f64); 2] {
    let lambda = 0.5f64.tanh();
    let m = (1. + 2. * lambda - lambda * lambda) * 0.25;
    [(0.759455, 0.), (0.759455 - (lambda - m) / lambda, 1.)]
}
fn equal() {
    let reports = Bundle::default().same_inventory();
    assert_eq!(reports.map(|r| r.clock()), [Some(4), Some(5)]);
    assert!(
        reports[0].inventory.lo < reports[1].inventory.hi
            && reports[1].inventory.lo < reports[0].inventory.hi
    );
    println!("case\tinventory_lo\tinventory_hi\tgap_lo\tgap_hi\tseal\tq1\tq5\tq6\ttrapped");
    for (i, r) in reports.iter().enumerate() {
        println!(
            "{i}\t{:.16}\t{:.16}\t{:.10e}\t{:.10e}\t{}\t{:.12}\t{:.12}\t{:.12}\t{:.12}",
            r.inventory.lo,
            r.inventory.hi,
            r.gap.0,
            r.gap.1,
            r.clock().unwrap(),
            r.deposit[0].mid(),
            r.deposit[4].mid(),
            r.deposit[5].mid(),
            r.trapped.mid()
        )
    }
}
fn cohorts(x: &[f64]) -> Vec<(f64, Vec<f64>)> {
    let mut v = vec![(0.989, vec![])];
    for i in 0usize..6 {
        let start = i.pow(3);
        let end = (i + 1).pow(3);
        let mut pulse = vec![0.; i + 1];
        pulse[i] = 1.;
        let h = x[start..end].iter().map(|u| 1. - u).sum::<f64>() * 0.01 / 20f64.powi(i as i32);
        v.push((h, pulse))
    }
    v
}
fn worlds(b: &Bundle) -> Vec<Vec<f64>> {
    let mut seed = 9632142u64;
    let mut v = vec![vec![0.; 216], vec![1.; 216]];
    for _ in 0..64 {
        v.push(
            (0..216)
                .map(|_| {
                    seed = seed
                        .wrapping_mul(6364136223846793005)
                        .wrapping_add(1442695040888963407);
                    (seed >> 11) as f64 / (1u64 << 53) as f64
                })
                .collect(),
        );
    }
    let mut x = v[3].clone();
    let (mut l, mut h) = (0., 1.);
    for _ in 0..38 {
        x[0] = (l + h) / 2.;
        let r = b.bundle(6, &x);
        match r.clock() {
            Some(4) => h = x[0],
            Some(5) => l = x[0],
            _ => break,
        }
    }
    for power in [8, 12, 16, 20, 24, 28, 32] {
        for sign in [-1., 1.] {
            x[0] = (l + h) / 2. + sign * 2f64.powi(-power);
            assert_eq!(b.bundle(6, &x).clock(), Some(if sign > 0. { 4 } else { 5 }));
            v.push(x.clone());
        }
    }
    v
}
fn read() {
    let b = Bundle::default();
    println!("case\tseal\treads\tsites\tmax_depth\tgap_lo\tgap_hi");
    for (j, x) in worlds(&b).into_iter().enumerate() {
        let r = b.bundle(6, &x);
        let mut seen = vec![0; 216];
        let mut ask = |i: usize, d: usize| {
            assert_eq!(d, seen[i] + 1);
            seen[i] = d;
            let base = 1u64 << d;
            ((x[i] * base as f64) as u64).min(base - 1) & 1 == 1
        };
        let (count, clock) = b.read_bundle(6, 10000, &mut ask);
        assert!(clock.is_some());
        assert_eq!(clock, r.clock());
        assert_eq!(count, seen.iter().sum::<usize>());
        let used = seen.iter().filter(|&&v| v > 0).count();
        println!(
            "{j}\t{}\t{count}\t{used}\t{}\t{:.8e}\t{:.8e}",
            clock.unwrap(),
            seen.iter().max().unwrap(),
            r.gap.0,
            r.gap.1
        )
    }
}
fn reference() {
    let b = Bundle::default();
    let v = worlds(&b);
    println!("half_cells\tcases\tmissed_seals\tmissed_pair\tmax_q\tmax_h\tbalance\tmax_trapped");
    let mut prior = 1.;
    for n in [4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096] {
        let solver = Mesh::new(n);
        let mut e = [0f64; 5];
        let mut record = |a: [f64; 6]| {
            for k in 0..4 {
                e[k] = e[k].max(a[k])
            }
            e[4] += a[4]
        };
        let mut pair = 0.;
        for ((x, y), r) in initial().into_iter().zip(b.same_inventory()) {
            let a = solver.simulate(&[(1., vec![x, y])], &r);
            pair += a[4];
            record(a)
        }
        for x in &v {
            record(solver.simulate(&cohorts(x), &b.bundle(6, x)))
        }
        println!(
            "{n}\t{}\t{}\t{pair}\t{:.8e}\t{:.8e}\t{:.3e}\t{:.8e}",
            v.len() + 2,
            e[4],
            e[0],
            e[1],
            e[2],
            e[3]
        );
        assert!(e[0] < 0.31 * prior && e[2] < 1e-8);
        if n >= 512 {
            assert_eq!(pair, 0.)
        }
        prior = e[0];
    }
}
// A second cell elimination keeps the shunt rather than the diagonal.
// For an upstream edge k in series with shunt s the equivalent conductance
// is s/(1+s/k). Each step only adds positive masses and conductances.
struct PositiveLine {
    dx: f64,
    pass: Vec<f64>,
    admittance: f64,
}
impl PositiveLine {
    fn new(n: usize) -> Self {
        let dx = 0.5 / n as f64;
        let mut pass = vec![0.; n];
        let mut s = 0.;
        for i in (0..n).rev() {
            let resistance = if i == 0 { dx * 0.5 } else { dx };
            s += dx;
            pass[i] = 1. / (1. + resistance * s);
            s *= pass[i]
        }
        Self {
            dx,
            pass,
            admittance: s,
        }
    }
    // Replace old concentrations with each cell's equivalent upstream load.
    fn eliminate(&self, z: &mut [f64]) -> f64 {
        let mut b = 0.;
        for (x, &p) in z.iter_mut().zip(&self.pass).rev() {
            b = (b + self.dx * *x) * p;
            *x = b
        }
        b
    }
    fn restore(&self, z: &mut [f64], mut upstream: f64) {
        for (i, (x, &p)) in z.iter_mut().zip(&self.pass).enumerate() {
            let resistance = if i == 0 { self.dx * 0.5 } else { self.dx };
            upstream = upstream * p + *x * resistance;
            *x = upstream
        }
    }
    fn run(&self, groups: &[(f64, Vec<f64>)]) -> (f64, f64) {
        let mut cells: Vec<_> = groups
            .iter()
            .map(|(a, p)| {
                let mut z = vec![0.; self.pass.len()];
                for &u in p.iter().rev() {
                    self.eliminate(&mut z);
                    self.restore(&mut z, u);
                }
                (*a, z)
            })
            .collect();
        let fluid = |z: &[f64]| z.iter().sum::<f64>() * self.dx;
        let mut supplied: f64 = cells.iter().map(|(a, z)| a * fluid(z)).sum();
        let mut end = 0.;
        let mut trapped = 0.;
        let mut solid = 0.;
        let mut gap = 0.;
        let mut worst: f64 = 0.;
        let area0: f64 = groups.iter().map(|s| s.0).sum();
        for (t, p) in [0., 0., 0., 64.375, 1., 0.].into_iter().enumerate() {
            let mut area = 0.;
            let mut load = 0.;
            for (a, z) in &mut cells {
                area += *a;
                load += *a * self.eliminate(z)
            }
            end = (p + end + load) / (129. + area * self.admittance);
            solid += 128. * end;
            if t == 3 {
                gap = solid - 64. * area0
            }
            supplied += p;
            let fraction = if area > 0. {
                (2. * end / area).min(1.)
            } else {
                0.
            };
            let mut live = 0.;
            for (a, z) in &mut cells {
                self.restore(z, end);
                let m = fluid(z);
                trapped += fraction * *a * m;
                *a *= 1. - fraction;
                live += *a * m;
            }
            worst = worst.max((supplied - (trapped + solid + live + end)).abs())
        }
        (gap, worst)
    }
}
fn redistributed() {
    let reports = Bundle::default().redistributed();
    assert_eq!(reports.map(|r| r.clock()), [Some(4), Some(5)]);
    for r in reports {
        assert!(r.area.contains(0.99454551686575));
        assert!(
            r.inventory.contains(reports[0].inventory.mid())
                || reports[0].inventory.contains(r.inventory.mid())
        );
    }
    let lambda = 0.5f64.tanh();
    let m0 = (1. + 2. * lambda - lambda * lambda) / 4.;
    let v = ((2. + 2. * lambda) * m0 - 1.) / (8. * m0);
    println!("case\thalf_cells\tarea\tinventory_lo\tinventory_hi\tgap_lo\tgap_hi\tseal\tmesh_wrong\tmax_q\tbalance\tmesh_gap\textrapolated_gap\tpositive_gap\tpositive_drift");
    for (i, r) in reports.iter().enumerate() {
        let delta = if i == 0 { 0.0002 } else { -0.0002 };
        let groups = vec![
            (0.989, vec![]),
            (0.00355801686575 + delta * v, vec![1.]),
            (0.00175 - delta * (1. + v), vec![0., 1.]),
            (0.0002375 + delta, vec![0., 0., 1.]),
        ];
        for n in [8, 32, 128, 512, 2048, 4096, 8192, 16384, 32768] {
            let a = Mesh::new(n).simulate(&groups, r);
            let (stable, drift) = PositiveLine::new(n).run(&groups);
            assert!(drift < 1e-12);
            let diff = (stable - (r.gap.0 + r.gap.1) * 0.5).abs();
            assert!(diff < 0.01 / (n * n) as f64);
            if n >= 16384 {
                assert_eq!(stable > 0., i == 0)
            }
            let extrapolated = (4. * a[5] - Mesh::new(n / 2).simulate(&groups, r)[5]) / 3.;
            println!(
                "{i}\t{n}\t{:.14}\t{:.17}\t{:.17}\t{:.11e}\t{:.11e}\t{}\t{}\t{:.8e}\t{:.4e}\t{:.9e}\t{extrapolated:.9e}\t{stable:.10e}\t{drift:.4e}",
                r.area.mid(),
                r.inventory.lo,
                r.inventory.hi,
                r.gap.0,
                r.gap.1,
                r.clock().unwrap(),
                a[4],
                a[0],
                a[2],
                a[5]
            );
        }
    }
}
fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("equal") => equal(),
        Some("redistributed") => redistributed(),
        Some("mesh") => reference(),
        _ => read(),
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn matched_areas() {
        redistributed()
    }
    #[test]
    fn widths() {
        read()
    }
    #[test]
    fn matched() {
        equal()
    }
    #[test]
    fn refine() {
        reference()
    }
    #[test]
    fn budget() {
        let b = Bundle::default();
        let rows = worlds(&b);
        let x = &rows[rows.len() - 1];
        let (n, k) = b.read_bundle(6, 16, |i, d| ((x[i] * (1u64 << d) as f64) as u64) & 1 != 0);
        assert_eq!((n, k), (16, None))
    }
}
