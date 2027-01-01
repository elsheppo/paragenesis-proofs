//! Independent geometric and harmonic checks of a moving 3D witness.
//! Run with `cargo test --release --test drain -- --nocapture`.
use causal_matter::freewalk::Scene;
use causal_matter::reactor::{Case, World, FLUID, WALL};
use causal_matter::routes::{path, polyline};

fn skin(w: &World, state: &[u8], stop_at_chambers: bool) -> Scene {
    // Reconstruct all exposed polygons from replayed grain IDs. No
    // finite-volume rate, concentration or adjacency enters the walker.
    // In the throat-only experiment, the first fluid face entering A
    // or B is an absorbing target. A mineral face always wins instead.
    let mut triangles = vec![];
    for (i, c) in w.cells.iter().enumerate() {
        if state[i] != FLUID || stop_at_chambers && (w.left[i] || w.right[i]) {
            continue;
        }
        for f in &c.faces {
            let label = match f.other {
                Some(j) if state[j] == WALL => 2,
                Some(j) if state[j] != FLUID => 2 + state[j] as usize,
                Some(j) if stop_at_chambers && w.left[j] => 0,
                Some(j) if stop_at_chambers && w.right[j] => 1,
                Some(_) => continue,
                None => 2,
            };
            let v = &f.vertices;
            for pair in v[1..].windows(2) {
                triangles.push(([v[0], pair[0], pair[1]], label));
            }
        }
    }
    Scene::new(triangles)
}

#[test]
fn a_full_width_witness_survives_contact() {
    let w = World::new(Case::new(1));
    let h = w.full(8);
    let contact = h.contact.unwrap();
    let first = h.seal.into_iter().flatten().min().unwrap();
    let cut = h.cut().unwrap();
    assert!(contact < first && first < cut && cut < w.case.steps);
    let mut previous = f64::INFINITY;
    for t in 0..=w.case.steps {
        let state = h.state_at(&w, t);
        let active: Vec<_> = state.iter().map(|&g| g == FLUID).collect();
        let route = path(&w.cells, &active, &w.left, &w.right);
        assert_eq!(route.is_some(), w.connected(&state, None));
        assert_eq!(route.is_some(), t < cut);
        let Some((r, ids)) = route else { continue };
        assert!(r > 0. && r <= previous);
        previous = r;
        assert!(w.left[ids[0]] && w.right[*ids.last().unwrap()]);
        assert!(ids.iter().all(|&i| active[i]));
        if [0, contact, first, cut - 1].contains(&t) {
            let scene = skin(&w, &state, false);
            let points = polyline(&w.cells, &ids);
            let mut observed = f64::INFINITY;
            for pair in points.windows(2) {
                for j in 0..=32 {
                    let u = j as f64 / 32.;
                    let p = std::array::from_fn(|k| pair[0][k] * (1. - u) + pair[1][k] * u);
                    observed = observed.min(scene.closest(p).0);
                }
            }
            assert!(observed >= r);
            eprintln!("tick={t} radius={r:.8} sampled_min={observed:.8} route={ids:?}");
        }
        if t == cut - 1 {
            let plugs: Vec<_> = h
                .events
                .iter()
                .filter(|e| e.tick == cut && ids.contains(&e.site))
                .map(|e| (e.site, e.grain))
                .collect();
            eprintln!("tick={cut} plugs (site, grain)={plugs:?}");
            assert!(!plugs.is_empty());
        }
    }
}

#[test]
fn absorb_on_actual_grains_across_pinch_off() {
    let w = World::new(Case::new(1));
    let h = w.full(8);
    let cut = h.cut().unwrap();
    let at = h.state_at(&w, cut);
    let before = h.state_at(&w, cut - 1);
    let active: Vec<_> = before.iter().map(|&g| g == FLUID).collect();
    let (_, ids) = path(&w.cells, &active, &w.left, &w.right).unwrap();
    // Keep both probe positions fixed. Pick survivors nearest the two
    // ends of the last route by geometry, before looking at any walks.
    let survivors: Vec<_> = ids
        .into_iter()
        .filter(|&i| at[i] == FLUID && !w.left[i] && !w.right[i])
        .collect();
    assert!(survivors.len() >= 2);
    let a = survivors[0];
    let b = *survivors.last().unwrap();
    let probe = |i: usize, t| {
        let state = h.state_at(&w, t);
        assert_eq!(state[i], FLUID);
        let e = skin(&w, &state, true).adaptive(w.cells[i].p, 11, 65536, 1e-3, 461, 1e-6);
        assert!(e.shell_bound <= 1e-6);
        assert_eq!(e.probabilities.iter().sum::<f64>(), 1.);
        let hits: Vec<_> = e
            .probabilities
            .iter()
            .map(|v| (v * e.walks as f64) as usize)
            .collect();
        eprintln!(
            "tick={t} site={i} hits [A,B,wall,grains 1..8]={hits:?} shell={:.2e}",
            e.shell_bound
        );
        e
    };
    let start = probe(a, 0);
    let touch = probe(a, h.contact.unwrap());
    let last = probe(a, cut - 1);
    let stop = probe(a, cut);
    let other = probe(b, cut);
    // Screened long before closure. Zero observed hits alone cannot prove
    // separation. The full witness test checks topology for every tick.
    assert!(start.intervals95()[0][0] > touch.intervals95()[0][1]);
    assert!(touch.intervals95()[0][0] > last.intervals95()[0][1]);
    assert!(last.intervals95()[0][0] > stop.intervals95()[0][1]);
    assert_eq!(stop.probabilities[0], 0.);
    assert!(other.intervals95()[1][0] > 0.);
    let grain = 6 + 2;
    assert!(stop.intervals95()[grain][0] > last.intervals95()[grain][1]);
    // Contact and pinch-off are distinct. At first contact, the same
    // point still has nonzero harmonic measure for both chambers.
    assert!(touch.intervals95()[1][0] > 0.);
}
