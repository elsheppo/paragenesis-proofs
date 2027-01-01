//! Independently vary guest size, number of branches and chemistry.
//! The host certificate is constructed once, before any guest exists.
use causal_matter::certificate::SurfaceBound;
use causal_matter::{
    certificate::Request,
    pocket::{attach, inlet, mouth},
    reactor::{Case, World, FLUID},
};
use std::time::Instant;
fn main() {
    let w = World::new(Case::new(1));
    let n = w.cells.len();
    let site = mouth(&w);
    let r = Request {
        start: 6,
        method: SurfaceBound::Variance,
        sharp: true,
        width: 0.05,
        ..Request::new(8)
    };
    let g = 0.1;
    let t = Instant::now();
    let proof = w.screen(r, site, g).unwrap();
    let elapsed = t.elapsed().as_secs_f64() * 1000.;
    let nominal = w.full(r.levels);
    let cut = proof.events.iter().find(|e| e.site == site).unwrap().tick;
    let horizon = w.case.steps;
    println!("guest_sites\tguest_events\tbefore_port_loss\tport_tick\thost_events\tB_delta\tB_width\tmax_balance\tscreen_ms\texplicit_ms");
    for (k, dims) in [[13, 12, 6], [24, 16, 12], [32, 24, 16], [48, 28, 20]]
        .into_iter()
        .enumerate()
    {
        let mut w = World::new(w.case);
        let mut c = Case::new(701 + k as u64);
        c.dims = dims;
        c.density = 0.65;
        let mut guest = World::new(c);
        let j = inlet(&guest);
        for (i, grain) in guest.initial.iter_mut().enumerate() {
            if *grain == FLUID && i != j && (i * 197 + 3) % 61 == 0 {
                *grain = (i % 8 + 1) as u8;
            }
        }
        let sites = guest.cells.len();
        attach(&mut w, guest, site, j, g);
        let t = Instant::now();
        let h = w.full(r.levels);
        let ms = t.elapsed().as_secs_f64() * 1000.;
        let core: Vec<_> = h.events.iter().copied().filter(|e| e.site < n).collect();
        assert!(core == proof.events && h.cut() == proof.last_route && h.seal == proof.seal);
        assert!(h.balance < 1e-6);
        let joined = h
            .events
            .iter()
            .find(|e| e.site == site || e.site == n + j)
            .unwrap()
            .tick;
        assert_eq!(joined, cut);
        let early = h
            .events
            .iter()
            .filter(|e| e.site >= n && e.tick <= joined)
            .count();
        let delta = h.right_mass[horizon] - nominal.right_mass[horizon];
        for (&x, m) in h.right_mass.iter().zip(&proof.right_mass) {
            assert!(m.contains(x));
        }
        for (&x, m) in h.absorbed.iter().zip(&proof.absorbed) {
            assert!(m.contains(x));
        }
        println!(
            "{sites}\t{}\t{early}\t{joined}\t{}\t{delta:.9e}\t{:.9}\t{:.6e}\t{elapsed:.3}\t{ms:.3}",
            h.events.len() - core.len(),
            core.len(),
            proof.max_width(),
            h.balance
        );
    }
}
