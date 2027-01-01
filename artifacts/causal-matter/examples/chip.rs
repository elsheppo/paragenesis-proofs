//! Per-image independent finite-volume tracer test on external optical masks.
//! Run scripts/fetch-chip.sh first. No conversion of inferred conductance into a tracer time.
use rayon::prelude::*;
use std::fs::File;
use std::io::BufReader;

#[derive(Clone, Copy, Default)]
struct Node {
    diagonal: f64,
    inv: f64, // IC(0) pivot inverse
    right: (usize, f64),
    down: (usize, f64),
    top: f64,
    bottom: f64,
}
fn apply(a: &[Node], x: &[f64], y: &mut [f64]) {
    y.fill(0.);
    for (i, row) in a.iter().enumerate() {
        y[i] += row.diagonal * x[i];
        for (j, w) in [row.right, row.down] {
            y[i] -= w * x[j];
            y[j] -= w * x[i];
        }
    }
}
fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

// Left and upper neighbors in this bipartite graph have no shared predecessor.
fn precondition(a: &[Node], r: &[f64], z: &mut [f64]) {
    z.copy_from_slice(r);
    for (i, row) in a.iter().enumerate() {
        let v = z[i] * row.inv;
        for (j, w) in [row.right, row.down] {
            z[j] += w * v;
        }
    }
    for (i, row) in a.iter().enumerate().rev() {
        let (j, c) = row.right;
        let (k, d) = row.down;
        z[i] = (z[i] + c * z[j] + d * z[k]) * row.inv;
    }
}
fn conductance(w: usize, h: usize, d: &[f64]) -> (f64, usize) {
    assert!(h > 1 && w > 1 && d.len() == w * h);
    let mut id = vec![usize::MAX; d.len()];
    let mut q = vec![];
    for i in 0..w {
        if d[i] > 0. {
            id[i] = 0;
            q.push(i);
        }
    }
    let mut pos = 0;
    while pos < q.len() {
        let i = q[pos];
        for j in [i.wrapping_sub(w), i + w, i.wrapping_sub(1), i + 1] {
            if j < d.len()
                && (i.abs_diff(j) == w || i / w == j / w)
                && d[j] > 0.
                && id[j] == usize::MAX
            {
                id[j] = 0;
                q.push(j)
            }
        }
        pos += 1;
    }
    if !q.iter().any(|i| *i >= w * (h - 1)) {
        return (0., 0);
    }
    q.sort_unstable();
    for (i, &v) in q.iter().enumerate() {
        id[v] = i;
    }
    let n = q.len();
    let mut a = vec![Node::default(); n];
    for (i, &v) in q.iter().enumerate() {
        if v < w {
            a[i].top = 2. * d[v];
        }
        if v >= w * (h - 1) {
            a[i].bottom = 2. * d[v];
        }
        a[i].diagonal += a[i].top + a[i].bottom;
        for u in [v + 1, v + w] {
            if u == v + 1 && v / w != u / w || u >= d.len() || d[u] == 0. {
                continue;
            }
            let c = 2. / (1. / d[u] + 1. / d[v]);
            let j = id[u];
            a[i].diagonal += c;
            a[j].diagonal += c;
            if u == v + 1 {
                a[i].right = (j, c);
            } else {
                a[i].down = (j, c);
            }
        }
    }
    for i in 0..n {
        let row = a[i];
        let inv = 1. / (row.diagonal - row.inv);
        assert!(inv.is_finite() && inv > 0.);
        a[i].inv = inv;
        for (j, c) in [row.right, row.down] {
            a[j].inv += c * c * inv;
        }
    }
    let mut x: Vec<_> = q
        .iter()
        .map(|i| 1. - (*i / w) as f64 / (h - 1) as f64)
        .collect();
    let mut r = vec![0.; n];
    let mut p = r.clone();
    let mut z = r.clone();
    let mut ap = r.clone();
    apply(&a, &x, &mut r);
    for (i, row) in a.iter().enumerate() {
        r[i] = row.top - r[i];
    }
    let mut old = 0.;
    for step in 0..8000 {
        if step % 10 == 0 && dot(&r, &r) < 1e-21 {
            apply(&a, &x, &mut ap);
            for (i, row) in a.iter().enumerate() {
                ap[i] -= row.top;
            }
            let f: f64 = a.iter().zip(&x).map(|(u, v)| u.bottom * v).sum();
            let g: f64 = a.iter().zip(&x).map(|(u, v)| u.top * (1. - v)).sum();
            assert!(dot(&ap, &ap) < 1e-19 && (f - g).abs() < 5e-9 && f > 0.);
            return ((f + g) / 2., step);
        }
        precondition(&a, &r, &mut z);
        let next = dot(&z, &r);
        let beta = if step == 0 { 0. } else { next / old };
        old = next;
        for i in 0..n {
            p[i] = z[i] + beta * p[i];
        }
        apply(&a, &p, &mut ap);
        let alpha = old / dot(&p, &ap);
        for i in 0..n {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
    }
    panic!("nonconvergence")
}
fn measure(name: &str, cut: u8, k: f64) -> String {
    let mut dec = png::Decoder::new(BufReader::new(
        File::open(format!("out/{name}.png")).unwrap(),
    ))
    .read_info()
    .unwrap();
    let mut v = vec![0; dec.output_buffer_size()];
    let info = dec.next_frame(&mut v).unwrap();
    assert_eq!(
        (info.width, info.height, info.color_type),
        (485, 774, png::ColorType::Rgba)
    );
    let mut open = 0;
    let mut black = 0;
    let d: Vec<_> = v
        .chunks_exact(4)
        .map(|c| {
            assert!(c[3] == 255 && c[0] == c[2]);
            if c[1] >= cut {
                0.
            } else if c[0] >= 128 {
                open += 1;
                1.
            } else {
                black += 1;
                k
            }
        })
        .collect();
    let (w, h) = (info.width as usize, info.height as usize);
    let (g, iter) = conductance(w, h, &d);
    format!(
        "{name}\t{cut}\t{k}\t{open}\t{black}\t{iter}\t{g:.9}\t{:.9}",
        g * 100. / 66.
    )
}
fn main() {
    let mut jobs = vec![];
    for (e, end) in [(1, 7), (2, 9)] {
        for j in 1..=end {
            let name = if e == 1 {
                format!("Exp1-0{j}")
            } else {
                format!("Exp2-{j}")
            };
            jobs.push((name.clone(), 128, 0.));
            if j >= end - 1 {
                for cut in [32, 224] {
                    jobs.push((name.clone(), cut, 0.));
                }
                for k in [0.0001, 0.01] {
                    jobs.push((name.clone(), 128, k));
                }
            }
        }
    }
    println!("mask\tcut\tmineral_d\twater_px\tmineral_px\titerations\tG\tDe_over_D0");
    for row in jobs
        .par_iter()
        .map(|(s, c, k)| measure(s, *c, *k))
        .collect::<Vec<_>>()
    {
        println!("{row}");
    }
}
#[test]
fn slabs_and_no_bypass() {
    for w in [2, 5, 12] {
        let h = 11;
        let mut d = vec![1.; w * h];
        assert!((conductance(w, h, &d).0 - w as f64 / h as f64).abs() < 1e-11);
        d[5 * w..6 * w].fill(0.01);
        assert!((conductance(w, h, &d).0 - w as f64 / 110.).abs() < 1e-10);
        d[5 * w..6 * w].fill(0.);
        assert_eq!(conductance(w, h, &d), (0., 0));
        d[5 * w] = 1.;
        assert!(conductance(w, h, &d).0 > 0.);
    }
}
