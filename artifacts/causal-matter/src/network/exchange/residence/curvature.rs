//! Signed sensitivities with a global quadratic remainder. See CURVATURE.md.
//! No hidden end histories or concentrations are obtained by the reader.
use super::*;

/// Public post-solve disposition of one passage.
#[derive(Debug, Clone, Copy)]
pub struct Site {
    pub height: f64,
    pub reset: Reset,
}
#[derive(Debug, Clone, Copy, Default)]
pub struct Slope {
    // Enclose as positive minus negative, never clip a signed derivative.
    pub positive: R,
    pub negative: R,
}
impl Slope {
    pub fn signed(self) -> (f64, f64) {
        (
            (self.positive.lo - self.negative.hi).next_down(),
            (self.positive.hi - self.negative.lo).next_up(),
        )
    }
    pub fn magnitude(self) -> R {
        let (l, u) = self.signed();
        R {
            lo: l.max(-u).max(0.),
            hi: u.max(-l),
        }
    }
}
#[derive(Debug, Clone, Copy, Default)]
pub struct Jet {
    pub first: Slope,
    pub second: Slope,
    pub k_first: R,
    pub k_second: R,
    pub response: R,
}
#[derive(Debug)]
pub struct Expansion {
    pub first: R,
    pub second: R,
    /// One entry per included bank, in shell order.
    pub jet: Vec<Jet>,
}
#[derive(Clone, Copy)]
struct Data {
    mass: R,
    forcing: R,
    alpha: R,
    ratio: R,
    dg: R,
    ds: R,
    dy_nom: R,
    held: R,
    sat: R,
    next_mass: R,
}
fn data(k: &Kernel, h: R, site: Site) -> Data {
    assert!((0.0..=0.25).contains(&site.height));
    let (q, j, w) = fold::constants(k);
    let z = excess(h, R::point(0.5));
    let d = k.diagonal(h);
    let alpha = div(k.b.times(h), d);
    let ratio = div(w, d);
    let forcing = div(j.times(z).times(z), d);
    let dg = div(excess(j.times(z).scale(2.), q.times(forcing)), d);
    let ds = excess(
        q.add(q.times(alpha).times(alpha)),
        k.b.times(alpha).scale(2.),
    );
    let t = R::point(site.height);
    let r = div(k.b.times(t), k.diagonal(t));
    let lag = if site.reset == Reset::Both {
        R::default()
    } else {
        t
    };
    let held = ONE.add(lag.times(k.same[1].add(r.times(k.far[1]))));
    let mut sat = lag.times(k.far[1].add(r.times(k.same[1])));
    if site.reset == Reset::Keep {
        sat = sat.add(r)
    }
    Data {
        mass: k.reduced(h),
        forcing,
        alpha,
        ratio,
        dg,
        ds,
        dy_nom: d.times(d),
        held,
        sat,
        next_mass: k.reduced(t),
    }
}

fn solve(g: &mut Patch, load: &[R], top: f64, exterior: f64, cost: &mut Cost) -> Vec<R> {
    g.u.fill(R::default());
    for (r, &v) in g.rows.iter().zip(load) {
        g.u[r.idx] = R { lo: 0., hi: top };
        g.rhs[r.idx] = v.add(R {
            lo: 0.,
            hi: exterior * r.exterior as f64 * 0.125,
        });
    }
    relax(g, 1, cost);
    g.rows.iter().map(|r| g.c[r.idx]).collect()
}
fn diagonal(g: &mut Patch, values: &[Data], next: bool) {
    for ((r, p), v) in g.rows[3..].iter_mut().zip(&g.pairs).zip(values) {
        r.diag = R::point(p.fixed - 4.).add(if next { v.next_mass } else { v.mass });
    }
}
fn expand(g: &mut Patch, h: &[R], sites: &[Site], cost: &mut Cost) -> Expansion {
    let k = Kernel::new(fold::SIGMA);
    let (q, _, w) = fold::constants(&k);
    let d: Vec<_> = h.iter().zip(sites).map(|(&h, &p)| data(&k, h, p)).collect();
    let mut unit = vec![R::default(); 3 + d.len()];
    unit[0] = ONE;
    let mut load = vec![R::default(); 3];
    load.extend(d.iter().map(|v| v.forcing));
    diagonal(g, &d, false);
    let v = solve(g, &load, 0.004, 0.004, cost);
    let early = solve(g, &unit, 1., 0., cost);
    let release = div(R::point(2.), R::point(81.));
    for i in 0..3 {
        load[i] = ONE.add(v[i]).add(release);
    }
    for (i, p) in d.iter().enumerate() {
        let s = R::point(sites[i].height);
        let ratio = div(k.b.times(s), k.diagonal(s));
        let c = ONE.add(v[i + 3]);
        let y = p.ratio.add(p.alpha.times(c));
        load[i + 3] = p
            .held
            .times(c)
            .add(p.sat.times(y))
            .add(release.times(ONE.add(ratio)));
    }
    diagonal(g, &d, true);
    let second = solve(g, &load, 5., 5., cost)[0];
    let late = solve(g, &unit, 1., 0., cost);
    load[..3].copy_from_slice(&late[..3]);
    for (i, p) in d.iter().enumerate() {
        load[i + 3] = late[i + 3].times(p.held.add(p.sat.times(p.alpha)));
    }
    diagonal(g, &d, false);
    let response = solve(g, &load, 1., 0., cost);
    let mut jet = Vec::with_capacity(h.len());
    for (i, p) in d.iter().enumerate() {
        let idx = i + 3;
        let dy = div(
            excess(k.b.scale(4.).times(ONE.add(v[idx])), q.times(w)),
            p.dy_nom,
        );
        let minus = p.ds.times(v[idx]);
        jet.push(Jet {
            first: Slope {
                positive: early[idx].times(p.dg).scale(0.5),
                negative: early[idx].times(minus).scale(0.5),
            },
            second: Slope {
                positive: response[idx]
                    .times(p.dg)
                    .add(late[idx].times(p.sat).times(dy))
                    .scale(0.5),
                negative: response[idx].times(minus).scale(0.5),
            },
            k_first: early[idx],
            k_second: late[idx],
            response: response[idx],
        });
    }
    Expansion {
        first: ONE.add(v[0]),
        second,
        jet,
    }
}

/// Full diagnostic at binary64 input points. The observer below does not
/// have access to this function on the hidden input.
pub fn at(n: usize, x: &[f64], sites: &[Site]) -> Expansion {
    assert!((1..=32).contains(&n) && x.len() == 2 * n.pow(3) && sites.len() == x.len());
    let radius = 3 * (n - 1) + 1;
    let mut cost = Cost::default();
    let mut patch = Patch::new(n, radius, &vec![Prefix::default(); x.len()], &mut cost, 0);
    let mut h = vec![];
    let mut disposition = vec![];
    let mut order = vec![];
    each(n, radius, |[a, i, j, k]| {
        let r = i + n * (j + n * (k + n * a));
        assert!((0.0..=1.).contains(&x[r]));
        h.push(ONE.add(R::point(x[r])).scale(0.5));
        disposition.push(sites[r]);
        order.push(r);
    });
    let mut out = expand(&mut patch, &h, &disposition, &mut cost);
    let mut sorted = out.jet.clone();
    for (j, i) in order.into_iter().enumerate() {
        sorted[i] = out.jet[j]
    }
    out.jet = sorted;
    out
}
#[derive(Debug)]
pub struct Readout {
    /// Initial and last live concentrations if late, otherwise the initial
    /// concentration twice. These are the individual targets, not doses.
    pub values: Result<[R; 2], Refusal>,
    pub bits: usize,
    pub updates: usize,
    pub passes: usize,
    pub radius: usize,
    pub positions: usize,
    pub pilot_bits: usize,
}
fn widen(center: R, r: R) -> R {
    R {
        lo: excess(center, r).lo,
        hi: center.add(r).hi,
    }
}
fn certify(y: &Expansion, d: &[Prefix], late: bool) -> [R; 2] {
    let mut e1 = R::default();
    let mut e2 = R::default();
    for (p, j) in d.iter().zip(&y.jet) {
        let half = 0.5 / (1u64 << p.digits) as f64;
        // Gradients in x. The curvature estimates are in h=x/2+1/2.
        e1 = e1
            .add(j.first.magnitude().scale(half))
            .add(j.k_first.scale(0.0625 * half * half * 0.25));
        e2 = e2
            .add(j.second.magnitude().scale(half))
            .add(j.response.scale(0.078125 * half * half * 0.25));
    }
    let first = widen(y.first, e1);
    [first, if late { widen(y.second, e2) } else { first }]
}
fn query(
    p: &mut Prefix,
    amount: f64,
    tip: Tip,
    read: &mut impl FnMut(Tip, usize) -> bool,
    cost: &mut Cost,
) {
    while p.digits < (amount.ceil() as usize).min(48) {
        p.digits += 1;
        p.hi_word = 2 * p.hi_word + u64::from(read(tip, p.digits));
        cost.digits += 1;
    }
}
fn midpoint(d: &[Prefix]) -> Vec<R> {
    d.iter()
        .map(|p| {
            let h = height(p);
            R::point(0.5 * (h.lo + h.hi))
        })
        .collect()
}
/// Public protocol per site. The digit oracle is the only private access.
/// Acquires geometry in a quadratic pilot followed by a signed tangent pass.
pub fn acquire(
    n: usize,
    late: bool,
    width: f64,
    site: impl Fn(Tip) -> Site,
    mut read: impl FnMut(Tip, usize) -> bool,
) -> Readout {
    assert!((1..=1 << 20).contains(&n) && width > 0. && width.is_finite());
    let mut cost = Cost::default();
    let mut d = vec![];
    let mut pilot_bits = 0;
    let l = (-width.log2()).clamp(1., 52.);
    let mut level = l + 3. * (l / 5.).clamp(1., n as f64).log2() - 3.;
    let k = Kernel::new(fold::SIGMA);
    let cap = (3 * (n - 1) + 1).min(26);
    loop {
        cost.passes += 1;
        let radius = cap.min(level as usize / 4 + 3);
        let mut tips = vec![];
        each(n, radius, |tip| tips.push(tip));
        d.resize(tips.len(), Prefix::default());
        let sites: Vec<_> = tips.iter().map(|&tip| site(tip)).collect();
        let mut g = Patch::new(n, radius, &d, &mut cost, 0);
        for (p, s) in g.pairs.iter_mut().zip(&sites) {
            assert!((0.0..=0.25).contains(&s.height));
            p.h = R::point(if late { s.height } else { p.h.lo });
        }
        let pilot = weights(&mut g, &k, None, &mut cost);
        let before = cost.digits;
        for (i, &tip) in tips.iter().enumerate() {
            query(
                &mut d[i],
                0.5 * (level + pilot[i].hi.log2()),
                tip,
                &mut read,
                &mut cost,
            )
        }
        pilot_bits += cost.digits - before;
        let center = expand(&mut g, &midpoint(&d), &sites, &mut cost);
        let after = cost.digits;
        for (i, &tip) in tips.iter().enumerate() {
            let j = center.jet[i];
            let mut m = j.first.magnitude().hi;
            if late {
                m = m.max(j.second.magnitude().hi);
            }
            query(&mut d[i], level + 3. + m.log2(), tip, &mut read, &mut cost);
        }
        let value = if cost.digits == after {
            certify(&center, &d, late)
        } else {
            certify(&expand(&mut g, &midpoint(&d), &sites, &mut cost), &d, late)
        };
        let found = value[0].width().max(value[1].width());
        if found <= width || level >= 108. || (radius == cap && d.iter().all(|p| p.digits == 48)) {
            return Readout {
                values: if found <= width {
                    Ok(value)
                } else {
                    Err(Refusal::Width(found))
                },
                bits: cost.bits(),
                updates: cost.updates,
                passes: cost.passes,
                radius,
                positions: d.len(),
                pilot_bits,
            };
        }
        level += (found / width).log2().clamp(0.5, 6.);
    }
}
