//! Whole-schedule material envelope. No geometry, checkpoint or lookup table.
use super::{Outcome, Pulse};
fn root(d: f64) -> f64 {
    0.5 * (d + (d * d + 0.09).sqrt())
}
pub(super) fn offer(n: usize, ps: &[Pulse]) -> Option<Outcome> {
    let mut o = Outcome::new("supply");
    let (mut a, mut b, mut dye, mut da, mut db) = (0f64, 0f64, 0f64, 0f64, 0f64);
    let mut caps = [0.; 3];
    let mut solid = 0f64;
    for p in ps {
        for w in p.baths.iter().flatten() {
            a = a.max(w.a);
            b = b.max(w.b);
            dye = dye.max(w.t);
            da = da.max(w.a - w.b);
            db = db.max(w.b - w.a);
        }
        // Concentration remains bounded by the larger of feed and reachable
        // equilibrium, using invariance of a-b during the reaction.
        let top = [a.max(root(da)), b.max(root(db)), dye];
        let f = (40. * p.duration / (1. + 4. / n as f64)).min(1.);
        let mut y = [0.; 76];
        for (i, w) in p.baths.iter().enumerate() {
            if let Some(w) = w {
                for (j, v) in [w.a, w.b, w.t].into_iter().enumerate() {
                    y[3 * i + j] = 0.5 * f * v;
                    o.bound = o.bound.max(f * (top[j] - 0.5 * v));
                    caps[j] += 0.05 * f * v;
                }
            }
        }
        // In a closed step the solid can change even without new supply.
        // Bound attainable increase both by stoichiometry and by reaction rate.
        solid = (solid + 32. * p.duration * (caps[0] * top[1]).min(caps[1] * top[0]))
            .min(caps[0])
            .min(caps[1])
            .min(0.25);
        y[72] = 0.5 * (caps[0] - solid);
        y[73] = 0.5 * (caps[1] - solid);
        y[74] = 0.5 * caps[2];
        y[75] = 2. * solid;
        o.bound = o
            .bound
            .max(2. * solid)
            .max(0.5 * caps[2])
            .max(0.5 * (caps[0].max(caps[1]) + solid));
        if o.bound > 0.009999 {
            return None;
        }
        o.rows.push(y);
    }
    Some(o)
}
