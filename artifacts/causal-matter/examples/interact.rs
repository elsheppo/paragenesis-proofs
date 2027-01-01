use causal_matter::reactor::{Case, World};
use std::time::Instant;
fn main() {
    for seed in [1, 2, 3, 4] {
        let case = Case::new(seed);
        let w = World::new(case);
        let t = Instant::now();
        let h = w.full(8);
        let mut grains = [0; 9];
        for e in &h.events {
            grains[e.grain as usize] += 1;
        }
        println!("seed {seed} time {:?} seal {:?} first touch {:?} exposed {} events {} tips,forks {:?} grains {:?} B {:.4} post {:.4} supply {:.3} balance {:.2e}",t.elapsed(),h.seal,h.contact,h.response.iter().filter(|&&r| r>0.).count(),h.events.len(),h.forks(),grains,h.right_mass.last().unwrap(),h.right_mass.last().unwrap()-h.right_mass[h.cut().unwrap_or(case.steps)],h.supply,h.balance);
    }
}
