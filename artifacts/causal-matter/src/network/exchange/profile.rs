//! Two-step transport of an initial dose perturbation in a homogeneous
//! bank. The unit B source is invariant under arm swap and permutations
//! of the coordinate axes. Merge only sites in these exact orbits.
use super::*;

struct Orbit {
    near: [usize; 6],
    degree: usize,
}

fn id([x, y, z]: [usize; 3]) -> usize {
    x * (x + 1) * (x + 2) / 6 + y * (y + 1) / 2 + z
}

struct Loads {
    b: R,
    g: R,
    pairs: Vec<[R; 2]>,
}

fn column(graph: &[Orbit], h: f64, source: Option<&Loads>) -> Loads {
    let (b0, g0) = source.map_or((R::point(1.), R::default()), |s| (s.b, s.g));
    let h = R::point(h);
    let f = alpha(h);
    let rows: Vec<_> = graph
        .iter()
        .enumerate()
        .map(|(i, o)| {
            let fixed = 4. + f64::from(i == 0) + o.degree as f64 / 8.;
            let diag = excess(R::point(fixed), f.scale(4.));
            let rhs = source.map_or(R::default(), |s| s.pairs[i][0].add(f.times(s.pairs[i][1])));
            (diag, rhs)
        })
        .collect();
    let mut b = R { lo: 0., hi: 1. };
    let mut g = b;
    let mut v = vec![b; graph.len()];
    for _ in 0..512 {
        b = b0.add(g.scale(2.)).scale(0.25);
        g = g0.add(b).add(v[0]).scale(0.25);
        let mut change = false;
        for (i, o) in graph.iter().enumerate() {
            let (d, mut c) = rows[i];
            if i == 0 {
                c = c.add(g);
            }
            let mut neighbors = R::default();
            for &j in &o.near[..o.degree] {
                neighbors = neighbors.add(v[j]);
            }
            let next = div(c.add(neighbors.scale(0.125)), d);
            let new = R {
                lo: v[i].lo.max(next.lo),
                hi: v[i].hi.min(next.hi),
            };
            assert!(new.lo <= new.hi);
            change |= new.lo > v[i].lo || new.hi < v[i].hi;
            v[i] = new;
        }
        // The outer enclosure remains valid on any early return.
        if !change {
            break;
        }
    }
    let pairs = v
        .into_iter()
        .enumerate()
        .map(|(i, c)| {
            let w0 = source.map_or(R::default(), |s| s.pairs[i][1]);
            [c, div(w0.add(h.times(c)), excess(R::point(4.), h))]
        })
        .collect();
    Loads { b, g, pairs }
}

/// Ratio (K₂ K₁ E_i)_B / (K₁ E_i)_B in the positive two-tick test.
/// K₁ and K₂ are symmetric. Their product is transposed in reverse order.
pub fn ratios(n: usize, speed: f64) -> Vec<R> {
    assert!((1..=80).contains(&n));
    assert!([0., 1. / 64., 0.25, 1.].contains(&speed));
    let mut graph = Vec::new();
    for x in 0..n {
        for y in 0..=x {
            for z in 0..=y {
                let pos = [x, y, z];
                assert_eq!(id(pos), graph.len());
                let mut orbit = Orbit {
                    near: [0; 6],
                    degree: 0,
                };
                for k in 0..3 {
                    for d in [-1isize, 1] {
                        let mut p = pos;
                        if let Some(q) = p[k].checked_add_signed(d).filter(|&v| v < n) {
                            p[k] = q;
                            p.sort_unstable_by(|a, b| b.cmp(a));
                            orbit.near[orbit.degree] = id(p);
                            orbit.degree += 1;
                        }
                    }
                }
                graph.push(orbit);
            }
        }
    }
    let early = column(&graph, 1., None);
    let late = column(&graph, 1. - speed * 0.125, None);
    let both = column(&graph, 1., Some(&late));
    (0..n)
        .map(|x| {
            let i = id([x, 0, 0]);
            let joint = |p: &Loads| p.pairs[i][0].add(p.pairs[i][1]);
            let q = div(joint(&both), joint(&early));
            assert!(q.width() < 1e-9 * q.lo);
            q
        })
        .collect()
}
