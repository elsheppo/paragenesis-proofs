//! A stationary first response with positive storage. See FOLD.md.
use super::*;
pub const SIGMA: f64 = 289. / 64.;

pub(super) fn constants(k: &Kernel) -> (R, R, R) {
    let q = excess(k.a, R::point(2.));
    let j = excess(k.b.times(k.b), q.times(q));
    let w = div(excess(q.scale(4.), j.add(q.times(j).scale(1. / 16.))), k.b);
    (q, j, w)
}
pub(super) fn initial(k: &Kernel) -> [R; 3] {
    let (_, j, w) = constants(k);
    let r = div(ONE, R::point(36.));
    [R::point(4.).add(j.scale(1. / 16.)), w, R::point(2.)].map(|v| excess(v, r))
}

// At first solve use the exact quadratic residual. Plain subtraction of
// independent intervals would reintroduce an artificial first derivative.
pub(super) fn centered(
    n: usize,
    radius: usize,
    prefix: &[Prefix],
    limits: [f64; 2],
    residual: f64,
    reset: Reset,
    cost: &mut Cost,
) -> Prediction {
    let mut tubes = Tubes::new(n, radius, prefix, Motion::Fold { residual, reset }, cost);
    let k = tubes.k;
    let (_, j0, w) = constants(&k);
    let g = &mut tubes.geom;
    let mut y = empty();
    for (j, r) in g.rows.iter_mut().enumerate() {
        let i = r.idx;
        g.u[i] = R { lo: 0., hi: 0.004 };
        if j < 3 {
            continue;
        }
        let pair = &g.pairs[j - 3];
        let h = pair.h;
        r.diag = R::point(pair.fixed - 4.)
            .add(hull(k.reduced(R::point(h.lo)), k.reduced(R::point(h.hi))));
        let z = excess(h, R::point(0.5));
        g.rhs[i] = div(j0.times(z).times(z), k.diagonal(h)).add(R {
            lo: 0.,
            hi: (r.exterior as f64 * 0.125 * 0.004).next_up(),
        });
    }
    relax(g, 1, cost);
    for r in &g.rows {
        g.c[r.idx] = ONE.add(g.c[r.idx]);
    }
    y.mass[1] = g.c[0];
    for (a, threshold) in limits.into_iter().enumerate() {
        y.gate_mass[a][1] = g.c[1 + a];
        y.gates[a] = if threshold == 0.75 { 1 } else { 2 };
        g.rows[1 + a].live_through = y.gates[a];
    }
    let mut prec = div(R::point(2.), R::point(9.));
    if y.cut() == 2 {
        for ((p, r), col) in g.pairs.iter_mut().zip(&g.rows[3..]).zip(&mut tubes.columns) {
            let h = p.h;
            let bank = g.c[r.idx];
            let at = |u| div(w.add(k.b.scale(u).times(bank)), k.diagonal(R::point(u)));
            let sat = hull(at(h.lo), at(h.hi));
            if reset != Reset::Both {
                col.ends[1] = [bank, sat]
            }
            p.c = if reset == Reset::Keep {
                sat
            } else {
                R::default()
            };
            p.h = R::point(residual);
        }
        prec = div(prec.scale(8.), R::point(9.));
        tubes.solve(2, prec.scale(0.125), cost);
        let sinks = 1 + y.gates.iter().filter(|&&t| t == 1).count();
        y.mass[2] = y.mass[1].add(tubes.geom.c[0].scale(sinks as f64));
        for a in 0..2 {
            y.gate_mass[a][2] = y.gate_mass[a][1].add(tubes.geom.c[a + 1]);
        }
    }
    let mut u = tubes.geom.c[0];
    for t in (y.cut() + 1)..=TICKS {
        prec = div(prec.scale(8.), R::point(9.));
        u = u.add(prec.scale(0.125)).scale(0.25);
        y.mass[t] = y.mass[t - 1].add(u.scale(3.));
        for a in 0..2 {
            y.gate_mass[a][t] = y.gate_mass[a][t - 1];
        }
    }
    y
}

/// Necessary digits on the all-zero input. Truncate to 52 marginal
/// reductions per site and ground the exterior. Both weaken the bound.
/// Here both gates participate in the same last tick.
pub fn required(
    n: usize,
    late: bool,
    residual: f64,
    reset: Reset,
    width: f64,
    radius: usize,
) -> usize {
    assert!((1..=1 << 20).contains(&n) && width.is_finite() && width > 0.);
    assert!((1..=26).contains(&radius) && (0.0..=0.25).contains(&residual));
    let radius = radius.min(3 * (n - 1) + 1);
    let mut cost = Cost::default();
    let mut count = 0;
    each(n, radius, |_| count += 1);
    let mut patch = Patch::new(n, radius, &vec![Prefix::default(); count], &mut cost, 0);
    let w = weights(
        &mut patch,
        &Kernel::new(SIGMA),
        Some(if late { residual } else { 0.5 }),
        &mut cost,
    );
    let mut gains = Vec::with_capacity(52 * count);
    for u in w {
        let mut a = u.scale(if late { 1. / 512. } else { 1. / 128. });
        let mut b = u.scale(if late && reset != Reset::Both {
            residual / 128.
        } else {
            0.
        });
        for _ in 0..52 {
            gains.push(a.scale(0.75).add(b.scale(0.5)).lo);
            a = a.scale(0.25);
            b = b.scale(0.5);
        }
    }
    necessary(gains, width, &mut cost)
}
