//! Blind test. Input: band ORDER on both faces of a slab, plus its thickness.
//! No growth speed, no slopes, no hint of which way the stone grew.
//! slab FIRST_SEED COUNT NOISE UNEVEN [OUT]
use rayon::prelude::*;
use std::io::Write;
const N: usize = 110; const B: usize = 48; const FIELD: f32 = 14.; const PX: f32 = FIELD / N as f32;
type Img = Vec<f32>;
struct R(u64);
impl R { fn f(&mut self) -> f32 { self.0 ^= self.0 << 13; self.0 ^= self.0 >> 7; self.0 ^= self.0 << 17; ((self.0 >> 40) as f32) / 16777216. }
    fn dir(&mut self) -> [f32; 3] { let z = 2. * self.f() - 1.; let p = 6.2831853 * self.f(); let q = (1. - z * z).sqrt(); [q * p.cos(), q * p.sin(), z] } }
fn at(i: usize) -> (f32, f32) { (((i % N) as f32 - N as f32 / 2.) * PX, ((i / N) as f32 - N as f32 / 2.) * PX) }
fn core(i: usize) -> bool { let m = N / 6; let (y, x) = (i / N, i % N); y >= m && y < N - m && x >= m && x < N - m }

/// The clock. Between two band levels the front travelled at most the shortest
/// distance between them on the faces, and exactly that where a growth line shows both.
fn clock(a: &Img, b: &Img, h: f32) -> Vec<f32> {
    let pts: Vec<(f32, f32, f32, f32)> = (0..2 * N * N).step_by(2).map(|k| { let i = k % (N * N); let (x, y) = at(i); if k < N * N { (x, y, 0., a[i]) } else { (x, y, h, b[i]) } }).collect();
    let raw = pts.par_iter().fold(|| vec![f32::MAX; B * B], |mut d, p| { let i = (p.3 * (B - 1) as f32).ceil() as usize;
        for q in &pts { if !(q.3 > p.3) { continue; } let j = (q.3 * (B - 1) as f32).floor() as usize; if j <= i || i >= B { continue; }
            let e = ((p.0 - q.0).powi(2) + (p.1 - q.1).powi(2) + (p.2 - q.2).powi(2)).sqrt(); let c = &mut d[i * B + j]; if e < *c { *c = e; } } d })
        .reduce(|| vec![f32::MAX; B * B], |mut a, b| { for (x, y) in a.iter_mut().zip(b) { *x = x.min(y); } a });
    let mut d = raw; for i in 0..B { for j in (0..B).rev() { if i > 0 { d[i * B + j] = d[i * B + j].min(d[(i - 1) * B + j]); } if j + 1 < B { d[i * B + j] = d[i * B + j].min(d[i * B + j + 1]); } } }
    let mut g = vec![f32::MAX; B]; g[0] = 0.; for j in 1..B { for i in 0..j { if d[i * B + j] < f32::MAX && g[i] < f32::MAX { g[j] = g[j].min(g[i] + (d[i * B + j] - 0.5 * PX).max(0.)); } } if g[j] == f32::MAX { g[j] = g[j - 1]; } } g
}
/// Light smoothing that respects the stone's outline.
fn calm(v: &Img, passes: usize) -> Img { let mut a = v.clone(); for _ in 0..passes { a = (0..N * N).into_par_iter().map(|i| { if a[i].is_nan() { return f32::NAN; } let (y, x) = ((i / N) as i32, (i % N) as i32); let (mut s, mut w) = (0., 0.);
    for (dy, dx, k) in [(0, 0, 4.), (0, 1, 2.), (0, -1, 2.), (1, 0, 2.), (-1, 0, 2.), (1, 1, 1.), (1, -1, 1.), (-1, 1, 1.), (-1, -1, 1.)] { let (p, q) = (y + dy, x + dx); if p < 0 || q < 0 || p >= N as i32 || q >= N as i32 { continue; } let t = a[p as usize * N + q as usize]; if !t.is_nan() { s += k * t; w += k; } } s / w }).collect(); } a }
fn apply(g: &[f32], t: f32) -> f32 { if t.is_nan() { return t; } let q = t.clamp(0., 1.) * (B - 1) as f32; let k = (q as usize).min(B - 2); g[k] + (q - k as f32) * (g[k + 1] - g[k]) }
fn undo(g: &[f32], s: f32) -> f32 { let mut k = 0; while k + 2 < B && g[k + 1] < s { k += 1; } let w = g[k + 1] - g[k]; ((k as f32 + if w > 1e-6 { ((s - g[k]) / w).clamp(0., 1.) } else { 0.5 }) / (B - 1) as f32).clamp(0., 1.) }
/// What both faces allow at depth z: (earliest, latest).
fn allowed(a: &Img, b: &Img, z: f32, h: f32) -> Vec<(f32, f32)> {
    (0..N * N).into_par_iter().map(|i| { let (x, y) = at(i); let (mut u, mut l) = (f32::MAX, f32::MIN);
        for j in 0..N * N { if a[j].is_nan() && b[j].is_nan() { continue; } let (p, q) = at(j); let r = (p - x).powi(2) + (q - y).powi(2); let (da, db) = ((r + z * z).sqrt(), (r + (h - z) * (h - z)).sqrt()); u = u.min(a[j] + da).min(b[j] + db); l = l.max(a[j] - da).max(b[j] - db); } (l, u) }).collect()
}
/// Decide between the two answers. A growth line leaving face A is checked where it should land on face B.
/// Checked points settle their neighbours: within a region the choice cannot flip.
fn decide(a: &Img, b: &Img, h: f32, tol: f32) -> (Img, Vec<bool>) {
    let m = h / 2.;
    let look = |v: &Img, x: f32, y: f32| -> f32 { let (q, p) = ((x / PX + N as f32 / 2.).round() as i32, (y / PX + N as f32 / 2.).round() as i32); if q < 0 || p < 0 || q >= N as i32 || p >= N as i32 { f32::NAN } else { v[p as usize * N + q as usize] } };
    let r: Vec<([f32; 4], [f32; 4])> = (0..N * N).into_par_iter().map(|i| { let (x, y) = at(i); let mut c = [f32::MAX, f32::MIN, f32::MAX, f32::MIN]; let mut w = [0usize; 4];
        for j in 0..N * N { let (p, q) = at(j); let d = ((p - x).powi(2) + (q - y).powi(2) + m * m).sqrt();
            if a[j] + d < c[0] { c[0] = a[j] + d; w[0] = j; } if a[j] - d > c[1] { c[1] = a[j] - d; w[1] = j; } if b[j] + d < c[2] { c[2] = b[j] + d; w[2] = j; } if b[j] - d > c[3] { c[3] = b[j] - d; w[3] = j; } }
        let mut e = [f32::MAX; 4]; for k in 0..4 { let (src, dst) = if k < 2 { (a, b) } else { (b, a) }; let (p, q) = at(w[k]); let land = look(dst, 2. * x - p, 2. * y - q); let d = ((p - x).powi(2) + (q - y).powi(2) + m * m).sqrt();
            let say = src[w[k]] + if k % 2 == 0 { 2. * d } else { -2. * d }; if !land.is_nan() { e[k] = (say - land).abs(); } } (c, e) }).collect();
    let mut out = vec![f32::NAN; N * N]; let mut sure = vec![false; N * N];
    for i in 0..N * N { let (c, e) = &r[i]; let k = (0..4).min_by(|&p, &q| e[p].total_cmp(&e[q])).unwrap(); if e[k] < tol { out[i] = c[k]; sure[i] = true; } }
    if !sure.iter().any(|s| *s) { for i in 0..N * N { out[i] = r[i].0[0].min(r[i].0[2]); } return (out, sure); }
    // grow outward from checked points; keep the choice that stays continuous and inside what both faces allow
    loop { let ring: Vec<(usize, f32)> = (0..N * N).into_par_iter().filter(|&i| out[i].is_nan()).filter_map(|i| { let (y, x) = (i / N, i % N); let mut v = vec![]; if x > 0 { v.push(i - 1) } if x + 1 < N { v.push(i + 1) } if y > 0 { v.push(i - N) } if y + 1 < N { v.push(i + N) }
            let near: Vec<f32> = v.iter().map(|&j| out[j]).filter(|t| !t.is_nan()).collect(); if near.is_empty() { return None; } let t = near.iter().sum::<f32>() / near.len() as f32; let c = r[i].0; let (hi, lo) = (c[0].min(c[2]), c[1].max(c[3]));
            Some((i, if (hi - t).abs() <= (lo - t).abs() { hi } else { lo })) }).collect(); if ring.is_empty() { break; } for (i, v) in ring { out[i] = v; } }
    (out, sure)
}
fn save(p: String, v: &Img) { let mut f = std::fs::File::create(p).unwrap(); write!(f, "P5 {N} {N} 255\n").unwrap(); let b: Vec<u8> = v.iter().map(|t| if t.is_nan() { 0 } else { (140. + 105. * (t * 14. * 6.2831853).cos()) as u8 }).collect(); f.write_all(&b).unwrap(); }
fn main() {
    let a: Vec<String> = std::env::args().collect(); let (s0, n): (u64, u64) = (a[1].parse().unwrap(), a[2].parse().unwrap()); let (noise, uneven): (f32, f32) = (a[3].parse().unwrap(), a[4].parse().unwrap());
    if false { println!("seed slab_mm clock_err% | known% right_when_known% | all: ours% average% nearest_face% | wrong_twin% | TRUE CLOCK known% right% | twin known% | nearer of two%"); } let mut rows: Vec<(f32, [f32; 11])> = vec![];
    for seed in s0..s0 + n {
        let mut r = R(seed.wrapping_mul(0x9E3779B97F4A7C15) | 1); for _ in 0..8 { r.f(); }
        let lumps: Vec<_> = (0..14).map(|_| (r.dir(), 3.2 * (r.f() - 0.4))).collect();
        let wall: Vec<([f32; 3], f32)> = (0..5000).map(|_| { let d = r.dir(); let rad = 13. + lumps.iter().map(|(c, k)| k * (-(1. - d[0] * c[0] - d[1] * c[1] - d[2] * c[2]) * 9.).exp()).sum::<f32>();
            // uneven growth: some stretches of wall feed slower fronts than others
            let v = 1. + uneven * lumps[..5].iter().map(|(c, k)| k / 3.2 * 2. * (-(1. - d[0] * c[0] - d[1] * c[1] - d[2] * c[2]) * 4.).exp()).sum::<f32>().clamp(-1., 1.); ([d[0] * rad, d[1] * rad, d[2] * rad * 0.8], v) }).collect();
        let z0 = 5. * r.f(); let h = { let v = r.f(); let (p, q): (f32, f32) = (a[8].parse().unwrap(), a[9].parse().unwrap()); p + (q - p) * v }; let (ox, oy) = { let q = 6.2831853 * r.f(); let m = 3. + 4. * r.f(); (m * q.cos(), m * q.sin()) };
        let inside = |x: f32, y: f32, z: f32| { let z2 = z / 0.8; let n = (x * x + y * y + z2 * z2).sqrt().max(1e-3); let d = [x / n, y / n, z2 / n]; n < 12.9 + lumps.iter().map(|(c, k)| k * (-(1. - d[0] * c[0] - d[1] * c[1] - d[2] * c[2]) * 9.).exp()).sum::<f32>() };
        let depth = |z: f32| -> Img { (0..N * N).into_par_iter().map(|i| { let (x, y) = at(i); let (x, y) = (x + ox, y + oy); let q = z0 - z; if !inside(x, y, q) { return f32::NAN; } wall.iter().map(|(w, v)| ((w[0] - x).powi(2) + (w[1] - y).powi(2) + (w[2] - q).powi(2)) * v * v).fold(f32::MAX, f32::min).sqrt() }).collect() };
        let (sa, sb, st) = (depth(0.), depth(h), depth(h / 2.));
        // Hide the distances behind an arbitrary clock: only band order survives.
        let (lo, hi) = sa.iter().chain(&sb).fold((f32::MAX, f32::MIN), |m, &s| (m.0.min(s), m.1.max(s))); let (p1, p2, k1) = (6.28 * r.f(), 6.28 * r.f(), 0.6 * r.f());
        let strong = a.get(7).is_some(); let mut cum = vec![0f32; 13]; for e in 0..12 { let w = (1.8 * r.f()).exp(); cum[e + 1] = cum[e] + w; } let tot = cum[12];
        let hide = |s: f32| { if s.is_nan() { return s; } let q = ((s - lo) / (hi - lo)).clamp(0., 1.);
            if strong { let e = ((q * 12.) as usize).min(11); return (cum[e] + (q * 12. - e as f32) * (cum[e + 1] - cum[e])) / tot; }
            let w = |q: f32| q + k1 * 0.12 * ((q * 9. + p1).sin() - p1.sin()) + 0.04 * ((q * 21. + p2).sin() - p2.sin()); w(q) / w(1.) };
        let mut nz = |v: &Img| -> Img { v.iter().map(|&s| if s.is_nan() { s } else { (hide(s) + noise / 14. * (r.f() + r.f() - 1.)).clamp(0., 1.) }).collect() };
        let pass: usize = a.get(6).map_or(0, |v| v.parse().unwrap()); let (ta, tb) = (calm(&nz(&sa), pass), calm(&nz(&sb), pass)); let tt: Img = st.iter().map(|&s| hide(s)).collect();
        let g = clock(&ta, &tb, h); let truth: Vec<f32> = (0..B).map(|b| { let t = b as f32 / (B - 1) as f32; let (mut x, mut y) = (lo, hi); for _ in 0..30 { let m = 0.5 * (x + y); if hide(m) < t { x = m } else { y = m } } x - lo }).collect();
        let ce = (0..B).map(|b| (g[b] - truth[b]).abs()).sum::<f32>() / B as f32 / (hi - lo) * 100.;
        let (ga, gb): (Img, Img) = (ta.iter().map(|&t| apply(&g, t)).collect(), tb.iter().map(|&t| apply(&g, t)).collect());
        let solve = |g: &[f32], ga: &Img, gb: &Img| -> (Img, Vec<bool>) { let w = allowed(ga, gb, h / 2., h); let band = g[B - 1] / 14.; (w.iter().map(|(l, u)| undo(g, 0.5 * (l + u))).collect(), w.iter().map(|(l, u)| (u - l).abs() < 0.5 * band).collect()) };
        let (pred, known) = solve(&g, &ga, &gb); let twin: Img = (0..N * N).map(|i| gb[(N - 1 - i / N) * N + i % N]).collect(); let tr = |v: &Img| -> Img { v.iter().map(|&t| apply(&truth, t)).collect() }; let (po, ko) = solve(&truth, &tr(&ta), &tr(&tb)); let (pw, kw) = solve(&g, &ga, &twin);
        let right = |p: &dyn Fn(usize) -> f32, pick: &dyn Fn(usize) -> bool| { let v: Vec<usize> = (0..N * N).filter(|&i| core(i) && !st[i].is_nan() && !ta[i].is_nan() && !tb[i].is_nan() && st[i] >= lo && st[i] <= hi && pick(i)).collect(); if v.is_empty() { return f32::NAN; } v.iter().filter(|&&i| (p(i) - tt[i]).abs() < 0.5 / 14.).count() as f32 / v.len() as f32 * 100. };
        let c: Vec<usize> = (0..N * N).filter(|&i| core(i) && !st[i].is_nan()).collect(); let share = |k: &Vec<bool>| c.iter().filter(|&&i| k[i]).count() as f32 / c.len() as f32 * 100.; let kn = c.iter().filter(|&&i| known[i]).count() as f32 / c.len() as f32 * 100.;
        let wv = allowed(&ga, &gb, h / 2., h); let near = |i: usize| { let (l, u) = (undo(&g, wv[i].0), undo(&g, wv[i].1)); if (l - tt[i]).abs() < (u - tt[i]).abs() { l } else { u } };
        let either = right(&|i| near(i), &|_| true);
        // Clock error for: both faces, face A alone, and assuming every band is equally thick.
        let err = |g: &[f32]| (0..B).map(|b| (g[b] - truth[b]).abs()).sum::<f32>() / B as f32 / (hi - lo) * 100.; let blank = vec![f32::NAN; N * N];
        let one = clock(&ta, &blank, h); let (q0, q1) = ta.iter().filter(|t| !t.is_nan()).fold((1f32, 0f32), |m, &t| (m.0.min(t), m.1.max(t)));
        let even: Vec<f32> = (0..B).map(|b| b as f32 / (B - 1) as f32 * (hi - lo)).collect();
        let seen = |g: &[f32]| { let v: Vec<usize> = (0..B).filter(|&b| { let t = b as f32 / (B - 1) as f32; t >= q0 && t <= q1 }).collect(); if v.len() < 3 { return f32::NAN; } let (c, d) = (g[v[0]], truth[v[0]]); v.iter().map(|&b| ((g[b] - c) - (truth[b] - d)).abs()).sum::<f32>() / v.len() as f32 / (truth[v[v.len() - 1]] - d) * 100. };
        let wv = allowed(&ga, &gb, h / 2., h); let hi: Img = wv.iter().map(|v| undo(&g, v.1)).collect(); let lw: Img = wv.iter().map(|v| undo(&g, v.0)).collect(); let (dv, ds) = decide(&ga, &gb, h, 0.5 * g[B - 1] / 14.); let dt: Img = dv.iter().map(|&v| undo(&g, v)).collect(); let (dw, _) = decide(&ga, &twin, h, 0.5 * g[B - 1] / 14.); let dwt: Img = dw.iter().map(|&v| undo(&g, v)).collect();
        let hiw: Img = allowed(&ga, &twin, h / 2., h).iter().map(|v| undo(&g, v.1)).collect(); let _ = &dwt; let cavg = |i: usize| undo(&g, 0.5 * (ga[i] + gb[i]));
        let row = [err(&g), right(&|i| hi[i], &|_| true), right(&|i| lw[i], &|_| true), right(&|i| near(i), &|_| true), share(&ds), right(&|i| dt[i], &|i| ds[i]), right(&|i| pred[i], &|_| true), right(&|i| dt[i], &|_| true), right(&|i| cavg(i), &|_| true), right(&|i| 0.5 * (ta[i] + tb[i]), &|_| true), right(&|i| hiw[i], &|_| true)]; let _ = (err(&even), seen(&one), kn);
        let _ = (ce, either, share(&ko), share(&kw), &po);
        println!("{seed} {h:.1} {}", row.iter().map(|v| format!("{v:.1}")).collect::<Vec<_>>().join(" ")); rows.push((h, row));
        if let Some(o) = a.get(5) { if seed == s0 { for (nm, v) in [("face_a", &ta), ("face_b", &tb), ("true_middle", &tt), ("ours", &pred), ("average", &(0..N * N).map(|i| 0.5 * (ta[i] + tb[i])).collect())] { save(format!("{o}/{nm}.pgm"), v); } save(format!("{o}/known.pgm"), &(0..N * N).map(|i| if known[i] { pred[i] } else { f32::NAN }).collect()); } }
    }
    let show = |name: &str, r: &[&(f32, [f32; 11])]| { let m = |k: usize| { let v: Vec<f32> = r.iter().map(|x| x.1[k]).filter(|v| !v.is_nan()).collect(); v.iter().sum::<f32>() / v.len().max(1) as f32 };
        let kw = r.iter().map(|x| x.1[4]).sum::<f32>().max(1e-6); let wt = |k: usize| r.iter().filter(|x| !x.1[k].is_nan()).map(|x| x.1[4] * x.1[k]).sum::<f32>() / kw;
        println!("{name:<8} n={:<3} clock err {:4.1} | always late {:4.1}  always early {:4.1}  perfect choice {:4.1} | checked {:3.0}% right {:5.1} | split {:4.1}  DECIDE {:4.1}  clocked avg {:4.1}  plain avg {:4.1}  twin {:4.1}", r.len(), m(0), m(1), m(2), m(3), m(4), wt(5), m(6), m(7), m(8), m(9), m(10)); };
    let all: Vec<_> = rows.iter().collect(); show("ALL", &all); 
}
