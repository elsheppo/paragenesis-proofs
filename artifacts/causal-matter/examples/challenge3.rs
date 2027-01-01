//! Paired, common-input comparison of free growth and the stopped solver.
//! Every seed contributes even when a route survives the observation window.
use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    certificate::Request,
    reactor::{Case, World},
};
use rayon::prelude::*;
use std::time::Instant;

fn sample(i: usize) -> String {
    let seed = (i as u64)
        .wrapping_mul(0x9e3779b97f4a7c15)
        .wrapping_add(0x6d76_b821_3ab4_1c7d);
    let mut c = Case::new(seed);
    c.dims = [[13, 12, 6], [17, 13, 8], [16, 14, 7], [15, 11, 8]][i % 4];
    c.anisotropy = [0., 0.66, 0.94, 0.992][i / 4 % 4];
    c.density = [2.45, 3.6, 5.1, 10.][i / 16 % 4];
    c.diffusion = [1.8, 5., 11.][i / 64 % 3];
    c.release = [0.003, 0.029, 0.09][i / 192 % 3];
    c.switch = (27, [0.3, 1., 1.6][i / 576 % 3]);
    let w = World::new(c);
    let request = Request {
        method: SurfaceBound::Variance,
        sharp: true,
        start: 4,
        width: 0.015,
        ..Request::new(10)
    };
    let proof = w
        .certify(request)
        .unwrap_or_else(|e| panic!("unresolved case {i}: {e:?}"));
    let h = w.full(request.levels);
    assert!(
        h.events == proof.events && h.seal == proof.seal && h.cut() == proof.last_route,
        "case {i} event, grain or route mismatch"
    );
    assert!(h.balance < 1e-6 && proof.max_width() <= request.width);
    for (t, (&x, m)) in h.right_mass.iter().zip(&proof.right_mass).enumerate() {
        assert!(m.contains(x), "B case {i} time {t} {m:?} {x}");
    }
    for (j, (&x, m)) in h.absorbed.iter().zip(&proof.absorbed).enumerate() {
        assert!(m.contains(x), "uptake case {i} cell {j} {m:?} {x}");
    }
    for (j, &x) in h.response.iter().enumerate() {
        if x > 0. {
            assert!(proof.rates[j].contains(x));
        }
    }
    let last = h.cut().unwrap_or(c.steps);
    let b = h.right_mass[c.steps];
    let count = h.response.iter().filter(|&&x| x > 0.).count();
    let first = h.contact.unwrap_or_default();
    format!("{i}\t{seed}\t{}\t{}\t{}\t{}\t{}\t{}\t{first}\t{}\t{}\t{}\t{}\t{b:.9}\t{:.9}\t{:.6e}\t{:.6e}\t{}\t{}\t{}\t{}\t{}",w.cells.len(),c.anisotropy,c.density,c.diffusion,c.release,c.switch.1,h.seal[0].unwrap_or_default(),h.seal[1].unwrap_or_default(),h.cut().unwrap_or_default(),h.events.len(),b-h.right_mass[last],proof.max_width(),h.balance,proof.passes,proof.cleared,proof.corners,proof.patches,count<<request.levels)
}
fn main() {
    let cases = std::env::args()
        .nth(1)
        .map(|s| s.parse::<usize>().unwrap())
        .unwrap_or(64);
    let t = Instant::now();
    let rows: Vec<_> = (0..cases).into_par_iter().map(sample).collect();
    println!("i\tseed\tn\tanisotropy\tdensity\tD\trelease\tbath\ttouch\tseal0\tseal1\tcut\tevents\tB\tpost\twidth\tbalance\tpasses\tcleared\tcorners\tpatches\tfull");
    for r in rows {
        println!("{r}");
    }
    eprintln!("{cases} matched free histories in {:?}", t.elapsed());
}
