//! Can one face, or both faces, of a slab predict what lies inside it?
//! onecut wall SEED OUT | onecut stone LINEAGE CX CY ZTOP OUT
use rayon::prelude::*;
use std::io::Write;
const N: usize = 220; // samples per side
type Img = Vec<f32>; // NaN = not banded solid

/// Every candidate x on `src` a distance h away. Returns (late, early).
fn envelopes(src: &Img, px: f32, h: f32) -> (Img, Img) {
    let r: Vec<(Vec<f32>,)> = (0..N).map(|_| (vec![],)).collect(); drop(r);
    let out: Vec<(f32, f32)> = (0..N * N).into_par_iter().map(|i| {
        let (y, x) = ((i / N) as f32, (i % N) as f32); let (mut u, mut l) = (f32::MAX, f32::MIN);
        for (j, &s) in src.iter().enumerate() { if s.is_nan() { continue; }
            let (dy, dx) = (((j / N) as f32 - y) * px, ((j % N) as f32 - x) * px);
            let d = (dx * dx + dy * dy + h * h).sqrt(); u = u.min(s + d); l = l.max(s - d); }
        (u, l) }).collect();
    (out.iter().map(|v| v.0).collect(), out.iter().map(|v| v.1).collect())
}
fn core(i: usize) -> bool { let m = N / 6; let (y, x) = (i / N, i % N); y >= m && y < N - m && x >= m && x < N - m }
fn stats(name: &str, truth: &Img, pred: &Img, band: f32) {
    let mut e: Vec<f32> = (0..N * N).filter(|&i| core(i) && !truth[i].is_nan() && !pred[i].is_nan()).map(|i| (truth[i] - pred[i]).abs()).collect();
    if e.is_empty() { println!("  {name:<34} none"); return; }
    e.sort_by(|a, b| a.total_cmp(b)); let q = |p: f32| e[((e.len() - 1) as f32 * p) as usize];
    let ok = e.iter().filter(|v| **v < band / 2.).count() as f32 / e.len() as f32 * 100.;
    println!("  {name:<34} median {:.3} mm  90% {:.3} mm  right band {ok:.1}%", q(0.5), q(0.9));
}
fn save(p: String, v: &Img, band: f32) {
    let mut f = std::fs::File::create(p).unwrap(); write!(f, "P5 {N} {N} 255\n").unwrap();
    let b: Vec<u8> = v.iter().map(|s| if s.is_nan() { 0 } else { (140. + 100. * (s / band * std::f32::consts::TAU).cos()) as u8 }).collect(); f.write_all(&b).unwrap();
}
/// Trust the pair of faces that agree with each other. Uses the two faces only.
fn from_faces(a: &Img, b: &Img, px: f32, h: f32, t: f32) -> (Img, Img) {
    let (ua, la) = envelopes(a, px, h); let (ub, lb) = envelopes(b, px, t - h);
    let mut p = vec![f32::NAN; N * N]; let mut gap = p.clone();
    for i in 0..N * N {
        let (up, dn) = ((ua[i] - lb[i]).abs(), (ub[i] - la[i]).abs()); // front runs a->b, or b->a
        let (g, v) = if up < dn { (up, 0.5 * (ua[i] + lb[i])) } else { (dn, 0.5 * (ub[i] + la[i])) }; p[i] = v; gap[i] = g;
    } (p, gap)
}
fn report(slice: &(dyn Fn(f32) -> Img + Sync), px: f32, band: f32, out: &str) {
    let a = slice(0.); save(format!("{out}/face_a.pgm"), &a, band);
    for h in [0.66f32, 1.5, 3.0] {
        let t = slice(h); let (u, l) = envelopes(&a, px, h);
        println!("one face, looking {h} mm in"); stats("same pattern again (baseline)", &t, &a, band);
        let best: Img = (0..N * N).map(|i| if (t[i] - u[i]).abs() < (t[i] - l[i]).abs() { u[i] } else { l[i] }).collect();
        stats("nearer of the two answers (bound)", &t, &best, band); stats("always 'late'", &t, &u, band); stats("always 'early'", &t, &l, band);
        // control: how good is a two-way choice from the wrong stone's face?
        let flip: Img = (0..N * N).map(|i| a[(N - 1 - i / N) * N + i % N]).collect(); let (uf, lf) = envelopes(&flip, px, h);
        let w: Img = (0..N * N).map(|i| if (t[i] - uf[i]).abs() < (t[i] - lf[i]).abs() { uf[i] } else { lf[i] }).collect(); stats("CONTROL two answers, flipped face", &t, &w, band);
        save(format!("{out}/true_{h}.pgm"), &t, band); save(format!("{out}/late_{h}.pgm"), &u, band); save(format!("{out}/early_{h}.pgm"), &l, band); save(format!("{out}/best_{h}.pgm"), &best, band);
    }
    for th in [2f32, 4.] {
        let b = slice(th); let t = slice(th / 2.); let (p, gap) = from_faces(&a, &b, px, th / 2., th);
        println!("both faces of a {th} mm slab, middle plane"); 
        stats("average the faces (baseline)", &t, &(0..N * N).map(|i| 0.5 * (a[i] + b[i])).collect(), band);
        stats("nearest face (baseline)", &t, &a, band); stats("from both faces, no hints", &t, &p, band);
        for lim in [0.1f32, 0.3] { let k: Img = (0..N * N).map(|i| if gap[i] < lim { p[i] } else { f32::NAN }).collect();
            let c = (0..N * N).filter(|&i| core(i) && !t[i].is_nan()).count().max(1); let g = (0..N * N).filter(|&i| core(i) && !t[i].is_nan() && gap[i] < lim).count();
            stats(&format!("  where faces agree <{lim} ({:.0}%)", g as f32 / c as f32 * 100.), &t, &k, band); }
        save(format!("{out}/mid_true_{th}.pgm"), &t, band); save(format!("{out}/mid_pred_{th}.pgm"), &p, band);
        save(format!("{out}/mid_avg_{th}.pgm"), &(0..N * N).map(|i| 0.5 * (a[i] + b[i])).collect(), band);
    }
}
fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a[1] == "wall" {
        // An uneven cavity wall: 5,000 points on a lumpy surface. Growth is exact distance to it.
        let seed: u64 = a[2].parse().unwrap(); let mut s = seed.wrapping_mul(0x9E3779B97F4A7C15) | 1;
        let mut r = move || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; ((s >> 40) as f32) / 16777216. };
        let lumps: Vec<([f32; 3], f32)> = (0..14).map(|_| { let z = 2. * r() - 1.; let p = 6.2831853 * r(); let q = (1. - z * z).sqrt(); ([q * p.cos(), q * p.sin(), z], 3.2 * (r() - 0.4)) }).collect();
        let wall: Vec<[f32; 3]> = (0..5000).map(|_| { let z = 2. * r() - 1.; let p = 6.2831853 * r(); let q = (1. - z * z).sqrt(); let d = [q * p.cos(), q * p.sin(), z];
            let rad = 13. + lumps.iter().map(|(c, k)| k * (-(1. - d[0] * c[0] - d[1] * c[1] - d[2] * c[2]) * 9.).exp()).sum::<f32>(); [d[0] * rad, d[1] * rad, d[2] * rad * 0.8] }).collect();
        let px = 14. / N as f32;
        let f = |z: f32| -> Img { (0..N * N).into_par_iter().map(|i| { let p = [((i % N) as f32 - N as f32 / 2.) * px, ((i / N) as f32 - N as f32 / 2.) * px, 2.5 - z];
            wall.iter().map(|w| (w[0] - p[0]).powi(2) + (w[1] - p[1]).powi(2) + (w[2] - p[2]).powi(2)).fold(f32::MAX, f32::min).sqrt() }).collect() };
        report(&f, px, 0.6, &a[3]);
    } else {
        use paragenesis::{deposit::Deposit, formation::Formation, math::Vec3};
        let rec = Formation::read(&std::fs::read(&a[2]).unwrap()).unwrap(); let d = Deposit::grow(rec.spec().unwrap(), rec.seed); let mf = d.morphogenesis.as_ref().unwrap();
        let (cx, cy, z0): (f32, f32, f32) = (a[3].parse().unwrap(), a[4].parse().unwrap(), a[5].parse().unwrap()); let px = 12. / N as f32;
        let raw = |z: f32| -> Img { (0..N * N).into_par_iter().map(|i| { let p = Vec3::new(cx + ((i % N) as f32 - N as f32 / 2.) * px, cy + ((i / N) as f32 - N as f32 / 2.) * px, z0 - z);
            if mf.sample_bspline(&mf.phi, p) < 0.05 || mf.sample_bspline(&mf.host_phi, p) > -0.1 { f32::NAN } else { mf.sample_bspline(&mf.birth_s, p).clamp(0., 1.) } }).collect() };
        // Clock from face A alone: a band looks thinnest where it stands square to the cut.
        let face = raw(0.); const B: usize = 40; let mut g: Vec<Vec<f32>> = vec![vec![]; B];
        for y in 2..N - 2 { for x in 2..N - 2 { let k = y * N + x; let v = [face[k + 2], face[k - 2], face[k + 2 * N], face[k - 2 * N]]; if face[k].is_nan() || v.iter().any(|q| q.is_nan()) { continue; }
            let m = ((v[0] - v[1]).powi(2) + (v[2] - v[3]).powi(2)).sqrt() / (4. * px); g[((face[k] * B as f32) as usize).min(B - 1)].push(m); } }
        let mut cum = vec![0f32; B + 1]; let mut last = 1.;
        for b in 0..B { if g[b].len() > 30 { g[b].sort_by(|a, b| a.total_cmp(b)); last = 1. / g[b][(g[b].len() - 1) * 90 / 100].max(0.02); } cum[b + 1] = cum[b] + last / B as f32; }
        println!("clock read from face A alone: total growth {:.2} mm over the stone", cum[B]);
        let f = |z: f32| -> Img { raw(z).iter().map(|&t| if t.is_nan() { t } else { let q = t * B as f32; let b = (q as usize).min(B - 1); cum[b] + (q - b as f32) * (cum[b + 1] - cum[b]) }).collect() };
        // How even is growth here really? |grad S| should be 1.
        let e = 0.12; let mut m: Vec<f32> = (0..N * N).step_by(7).filter_map(|i| { let p = Vec3::new(cx + ((i % N) as f32 - N as f32 / 2.) * px, cy + ((i / N) as f32 - N as f32 / 2.) * px, z0 - 1.5);
            if mf.sample_bspline(&mf.phi, p) < 0.3 || mf.sample_bspline(&mf.host_phi, p) > -0.3 { return None; } let s = |q: Vec3| { let t = mf.sample_bspline(&mf.birth_s, q).clamp(0., 1.) * B as f32; let b = (t as usize).min(B - 1); cum[b] + (t - b as f32) * (cum[b + 1] - cum[b]) };
            let gx = s(p + Vec3::new(e, 0., 0.)) - s(p + Vec3::new(-e, 0., 0.)); let gy = s(p + Vec3::new(0., e, 0.)) - s(p + Vec3::new(0., -e, 0.)); let gz = s(p + Vec3::new(0., 0., e)) - s(p + Vec3::new(0., 0., -e)); Some((gx * gx + gy * gy + gz * gz).sqrt() / (2. * e)) }).collect();
        m.sort_by(|a, b| a.total_cmp(b)); println!("evenness |grad S| (ideal 1): 10% {:.2}  median {:.2}  90% {:.2}", m[m.len() / 10], m[m.len() / 2], m[m.len() * 9 / 10]);
        report(&f, px, 0.6, &a[6]);
    }
}
