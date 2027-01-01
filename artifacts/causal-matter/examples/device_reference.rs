//! Ingest an independently enumerated CUDA response table, then freely
//! evolve its 3D fronts without giving that table to the certificate builder.
use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    carpet::Carpet,
    certificate::Request,
    reactor::{Case, World},
};
use sha2::{Digest, Sha256};
use std::{fs, time::Instant};
fn main() {
    let args: Vec<_> = std::env::args().collect();
    if args.len() == 2 && args[1] == "--archive" {
        let mut runs = 0;
        for line in include_str!("../evidence/SHA256SUMS").lines() {
            let (expected, path) = line.split_once("  ").unwrap();
            assert_eq!(
                format!("{:x}", Sha256::digest(fs::read(path).unwrap())),
                expected,
                "changed archive entry {path}"
            );
            if let Some(level) = path.strip_prefix("evidence/l") {
                replay(
                    level.strip_suffix(".tsv").unwrap().parse().unwrap(),
                    3,
                    path,
                );
                runs += 1;
            }
            if let Some(seed) = path.strip_prefix("evidence/deep-") {
                replay(
                    26,
                    seed.strip_suffix(".tsv").unwrap().parse().unwrap(),
                    path,
                );
                runs += 1;
            }
        }
        assert_eq!(runs, 13);
        return;
    }
    assert_eq!(
        args.len(),
        4,
        "usage: device_reference LEVELS SEED rates.tsv or device_reference --archive"
    );
    replay(args[1].parse().unwrap(), args[2].parse().unwrap(), &args[3]);
}
fn replay(l: u32, seed: u64, path: &str) {
    assert!((1..=32).contains(&l));
    let w = World::new(Case::new(seed));
    let t = Instant::now();
    let p = w
        .certify(Request {
            method: SurfaceBound::Variance,
            sharp: true,
            width: 0.01,
            ..Request::new(l)
        })
        .unwrap();
    let took = t.elapsed();
    let file = fs::read_to_string(path).unwrap();
    let mut table = vec![None; w.cells.len()];
    let mut worst = 0f64;
    let mut tight = 0f64;
    for line in file.lines() {
        let (index, value) = line.split_once('\t').expect("invalid line");
        let i: usize = index.parse().unwrap();
        let r: f64 = value.parse().unwrap();
        assert!(r.is_finite() && r > 0. && r < 1.);
        assert!(table[i].replace(r).is_none(), "duplicate {i}");
        let tree = Carpet::new(seed, i, l);
        let (a, b) = tree.variance_bounds(10.min(l - 1));
        assert!((a..=b).contains(&r), "site {i} GPU {r} outside {a}..{b}");
        tight = tight.max(b - a);
        if l <= 16 {
            worst = worst.max((r - tree.exact()).abs());
        }
    }
    assert!(worst < 2e-14 && table.iter().all(Option::is_some));
    let h = w.evolve(|i| table[i].unwrap());
    assert!(p.events == h.events && p.seal == h.seal && p.last_route == h.cut());
    for (r, &x) in p.right_mass.iter().zip(&h.right_mass) {
        assert!(r.contains(x));
    }
    for (r, &x) in p.absorbed.iter().zip(&h.absorbed) {
        assert!(r.contains(x));
    }
    assert!(h.balance < 1e-6);
    let exposed = h.response.iter().filter(|&&x| x > 0.).count();
    println!("seed={seed} levels={l} sha256={:x} full_leaves={} exposed_leaves={} exposed_sites={exposed} max_scalar_error={} tight_max_width={tight:.4e} certification_ms={:.2} passes={} patches={} events={} seal={:?} B={:.10} width={:.6e} residual={:.3e}",Sha256::digest(file.as_bytes()),(w.cells.len() as u64)<<l,(exposed as u64)<<l,if l<=16{format!("{worst:.3e}")}else{"n/a".to_string()},took.as_secs_f64()*1e3,p.passes,p.patches,h.events.len(),h.seal,h.right_mass[w.case.steps],p.max_width(),h.balance);
}
