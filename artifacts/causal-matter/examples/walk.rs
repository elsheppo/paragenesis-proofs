//! Reproducible Robin-walk controls. All lengths in the public API are mm.
use causal_matter::{
    reference::refined,
    walk::{CacheMiss, Dimension, HarmonicCache, Slit},
};
use std::time::Instant;

const W: f64 = 0.015;
const SEED: u64 = 777;

fn modes(n: usize) {
    println!(
        "mode\tdim\tDa\tn_z\tx/w\ty/w\tz/H\th_max/w\texact\tprobe\tSE\tz_score\tsteps\tbias_bound"
    );
    let mut count = 0;
    let mut probe = |dim, da, nz, x, y, z, h, eps| {
        let depth = 1.2 * W;
        let slit = Slit::new(6. * W, W, W / da, dim)
            .with_depth_mm(depth)
            .with_tolerances(h, eps);
        let p = [x * W, y * W, z * depth];
        let exact = slit.exact_mode(p, nz);
        let e = slit.probe_mode(p, nz, n, SEED + count);
        count += 1;
        let bias = slit.mode_bias_bound(nz);
        println!("mode\t{dim:?}\t{da}\t{nz}\t{x}\t{y}\t{z}\t{h:.0e}\t{exact:.8}\t{:.8}\t{:.8}\t{:.3}\t{:.2}\t{bias:.3e}",
            e.mean,e.stderr,(e.mean-exact)/e.stderr,e.mean_steps);
    };
    for dim in [Dimension::D2, Dimension::D3] {
        for da in [0.01, 0.1, 1., 10., 100.] {
            for x in [0.75, 2.5] {
                probe(dim, da, 0, x, 0., 0., 1e-3, 1e-7);
            }
        }
        for h in [1e-2, 1e-3, 1e-4] {
            probe(dim, 1., 0, 0.75, 0.5, 0., h, h * h / 10.);
        }
    }
    for z in [0., 0.23, 0.85, 1.] {
        probe(Dimension::D3, 1., 1, 0.3, 0.3, z, 1e-3, 1e-7);
    }
}

fn advancing_walls(n: usize) {
    // Dimensionless time step q = Ω D dt C_ref / (ell * w_0).
    // Project the deposition onto two symmetrically moving planes.
    let q = 0.1;
    let length = 2. * W;
    println!("motion\tdim\tstep\twidth_um\tFV_width_um\twall\tFV_wall_here\tSE\tz_score\tcenter\tFV_center_here\tSE\tz_score");
    for (i, dim) in [Dimension::D2, Dimension::D3].into_iter().enumerate() {
        let slit = Slit::new(length, W, W, dim);
        let mut width = W;
        let mut fv_width = W;
        for j in 0..=12 {
            let seed = SEED + 100 + 100 * i as u64 + 2 * j;
            let current = slit.with_width_mm(width);
            let wall = current.mean_wall(1., 0., n, seed);
            let center = current.probe([length / 2., 0., 0.], 1., 0., n, seed + 1);
            let fv = refined(length, width, W, 1024);
            println!("motion\t{dim:?}\t{j}\t{:.7}\t{:.7}\t{:.8}\t{:.8}\t{:.8}\t{:.3}\t{:.8}\t{:.8}\t{:.8}\t{:.3}",
                width*1000.,fv_width*1000.,wall.mean,fv.mean_wall,wall.stderr,(wall.mean-fv.mean_wall)/wall.stderr,
                center.mean,fv.center,center.stderr,(center.mean-fv.center)/center.stderr);
            width -= 2. * q * W * wall.mean;
            fv_width -= 2. * q * W * refined(length, fv_width, W, 1024).mean_wall;
        }
    }
}

fn cache(n: usize) {
    // 16 points in one patch. Separate direct seeds, one shared cache.
    println!("cache\tdim\tcase\tleft\tright\tcached\tSE\tdirect\tSE\tz_score\ttail");
    for (i, dim) in [Dimension::D2, Dimension::D3].into_iter().enumerate() {
        let slit = Slit::new(4. * W, W, W, dim);
        let seed = SEED + 300 + 100 * i as u64;
        let c = [W, 0., 0.];
        let start = Instant::now();
        let patch = HarmonicCache::build(slit, c, n, seed);
        let build = start.elapsed();
        let mut hot = std::time::Duration::ZERO;
        let mut cold = hot;
        for j in 0..16 {
            let angle = f64::from(j) * std::f64::consts::TAU / 16.;
            let p = [
                W * (1. + 0.1 * angle.cos()),
                W * 0.1 * angle.sin(),
                0.05 * W,
            ];
            let (left, right) = match j % 3 {
                0 => (1., 0.),
                1 => (0., 1.),
                _ => (0.2, 0.6),
            };
            let start = Instant::now();
            let a = patch.evaluate(&slit, p, left, right).unwrap();
            hot += start.elapsed();
            let start = Instant::now();
            let b = slit.probe(p, left, right, n, seed + 1 + j as u64);
            cold += start.elapsed();
            println!(
                "cache\t{dim:?}\t{j}\t{left}\t{right}\t{:.8}\t{:.8}\t{:.8}\t{:.8}\t{:.3}\t{:.3e}",
                a.mean,
                a.stderr,
                b.mean,
                b.stderr,
                (a.mean - b.mean) / a.stderr.hypot(b.stderr),
                a.truncation_bound
            );
        }
        assert!(matches!(
            patch.evaluate(&slit.with_width_mm(W * 0.95), c, 1., 0.),
            Err(CacheMiss::GeometryChanged)
        ));
        eprintln!(
            "{dim:?} 16 queries. Build {build:?}, cached evaluation {hot:?}, direct {cold:?}"
        );
    }
}

fn rare_tail(n: usize) {
    println!("tail	dim	Da	x/w	exact	probe	SE	z_score	relative_error	upper_bias");
    for (i, dim) in [Dimension::D2, Dimension::D3].into_iter().enumerate() {
        let s = Slit::new(6. * W, W, W / 100., dim).with_tolerances(1e-4, 1e-9);
        let p = [2.5 * W, 0., 0.];
        let exact = s.exact_mode(p, 0);
        let e = s.probe_mode(p, 0, n, SEED + 500 + i as u64);
        println!(
            "tail	{dim:?}	100	2.5	{exact:.10}	{:.10}	{:.10}	{:.3}	{:.6}	{:.3e}",
            e.mean,
            e.stderr,
            (e.mean - exact) / e.stderr,
            (e.mean - exact) / exact,
            s.mode_bias_bound(0)
        );
    }
}

fn main() {
    let n: usize = std::env::args()
        .nth(1)
        .map(|s| s.parse().unwrap())
        .unwrap_or(262144);
    assert!(n >= 32 && n.is_multiple_of(32));
    eprintln!(
        "Walks per probe {n}, base seed {SEED}, {} threads",
        rayon::current_num_threads()
    );
    match std::env::args().nth(2).as_deref() {
        None => {
            modes(n);
            advancing_walls(n);
            cache(n);
        }
        Some("tail") => rare_tail(n),
        Some(_) => panic!("usage: walk [walks_per_probe] [tail]"),
    }
}
