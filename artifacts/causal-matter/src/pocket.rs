//! Explicit single-membrane comparison for an unresolved guest domain.
//! See POCKET.md. The membrane carries solute and precursor, never grains.
use crate::flux::Edge;
use crate::reactor::{World, FLUID};

/// Fastest initial normalized uptake next to grain 8 on the host A rim.
pub fn mouth(w: &World) -> usize {
    let front = w.front(&w.initial);
    let speed = |i: usize| front.q[i] / w.capacity[i];
    (0..w.cells.len())
        .filter(|&i| w.left[i] && front.q[i] > 0. && w.initial[front.parent[i]] == 8)
        .max_by(|&i, &j| speed(i).total_cmp(&speed(j)))
        .expect("no fluid A-side neighbor growing from grain 8")
}

/// An initially fluid exterior site near the center of the guest's x=0
/// face. Returns the guest-local index to pass to `attach`.
pub fn inlet(w: &World) -> usize {
    let [_, ny, nz] = w.case.dims;
    let distance = |i: usize| {
        let [x, y, z] = w.cells[i].p;
        x * x + (y - 0.5 * ny as f64).powi(2) + (z - 0.5 * nz as f64).powi(2)
    };
    (0..w.cells.len())
        .filter(|&i| w.left[i] && w.feed[i] > 0. && w.initial[i] == FLUID)
        .min_by(|&i, &j| distance(i).total_cmp(&distance(j)))
        .expect("guest has no fluid inlet")
}

/// Join one fresh guest to an original host site by a transport-only edge.
/// Host indices and masks stay intact. Guest cells follow them, separated
/// spatially by a unit gap. `inlet` is guest-local, `site` is host-local.
/// The combined case uses the host clock, grain axes and kinetic parameters.
pub fn attach(host: &mut World, mut guest: World, site: usize, inlet: usize, g: f64) {
    let n = host.cells.len();
    let m = guest.cells.len();
    assert!(
        site < host.case.dims.into_iter().product::<usize>(),
        "port must belong to host"
    );
    assert_eq!(
        m,
        guest.case.dims.into_iter().product::<usize>(),
        "guest already attached"
    );
    assert_eq!(host.initial[site], FLUID);
    assert_eq!(guest.initial[inlet], FLUID);
    assert!(g > 0. && g.is_finite());

    // Appending another guest must preserve every earlier global index.
    let dx = 1.
        + host
            .cells
            .iter()
            .flat_map(|c| &c.faces)
            .flat_map(|f| &f.vertices)
            .map(|v| v[0])
            .fold(0., f64::max);
    for c in &mut guest.cells {
        c.p[0] += dx;
        for face in &mut c.faces {
            for v in &mut face.vertices {
                v[0] += dx;
            }
            if let Some(j) = &mut face.other {
                *j += n;
            }
        }
    }
    for link in guest.adj.iter_mut().flatten() {
        link.j += n;
    }
    for edge in &mut guest.edge {
        edge.i += n;
        edge.j += n;
    }
    host.cells.append(&mut guest.cells);
    host.adj.append(&mut guest.adj);
    host.edge.append(&mut guest.edge);
    host.edge.push(Edge::new(site, n + inlet, g));
    host.initial.append(&mut guest.initial);
    host.capacity.append(&mut guest.capacity);
    host.affinity.append(&mut guest.affinity);
    host.lane.append(&mut guest.lane);
    host.feed.resize(n + m, 0.);
    host.left.resize(n + m, false);
    host.right.resize(n + m, false);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reactor::{Case, History};

    fn mobile(w: &World, h: &History, i: usize) -> f64 {
        let final_frame = h.frames.last().unwrap();
        if h.state[i] == FLUID {
            w.cells[i].volume * (final_frame.p[i] + final_frame.c[i])
        } else {
            0.
        }
    }

    #[test]
    fn only_the_membrane_couples_the_two_bodies() {
        let mut host = World::new(Case::new(1));
        let guest = World::new(Case::new(37));
        let n = host.cells.len();
        let m = guest.cells.len();
        let site = mouth(&host);
        let j = inlet(&guest);
        let before = host.full(8);
        let cells = host.cells.clone();
        let expected = guest.initial.clone();
        let g = 1.;
        attach(&mut host, guest, site, j, g);
        assert_eq!(host.cells[..n], cells);
        assert_eq!(host.initial[n..], expected);
        assert_eq!(
            host.edge.iter().filter(|e| (e.i < n) != (e.j < n)).count(),
            1
        );
        for i in 0..n + m {
            let cell = &host.cells[i];
            assert!(host.adj[i].iter().all(|a| (i < n) == (a.j < n)));
            assert!(cell
                .faces
                .iter()
                .filter_map(|f| f.other)
                .all(|k| (i < n) == (k < n)));
            if i >= n {
                assert!(!host.left[i] && !host.right[i] && host.feed[i] == 0.);
                assert!(cell
                    .faces
                    .iter()
                    .flat_map(|f| &f.vertices)
                    .all(|v| v[0] >= host.case.dims[0] as f64 + 1.));
            }
        }
        let h = host.full(8);
        assert!(h.events.iter().all(|e| (e.site < n) == (e.parent < n)));
        let grew = h.events.iter().filter(|e| e.site >= n).count();
        let shut = h.events.iter().find(|e| e.site == site).unwrap().tick;
        let plug = n + j;
        let mut incoming = 0.;
        for (t, frame) in h.frames.iter().enumerate() {
            if frame.front.active[site] && frame.front.active[plug] {
                let dc = frame.c[site] - frame.c[plug];
                let dp = frame.p[site] - frame.p[plug];
                incoming += g * (dc + 0.42 * dp);
            } else {
                assert!(t >= shut);
            }
        }
        // Independent guest-only inventory. No external bath enters it.
        let mut change = 0.;
        for i in n..n + m {
            if host.initial[i] == FLUID {
                let initial = host.cells[i].volume * (host.initial_c(i) + host.initial_p(i));
                change += mobile(&host, &h, i) + h.absorbed[i] + h.trapped[i] - initial;
            }
        }
        let delta = h.right_mass.last().unwrap() - before.right_mass.last().unwrap();
        eprintln!("host={site} inlet={j} shut={shut} growth={grew} B_delta={delta:.12} guest_gain={incoming:.10} budget_err={:.2e}",(change-incoming).abs());
        assert!((change - incoming).abs() < 1e-7 && incoming.abs() > 1e-5);
        assert!(h.balance < 1e-8 && grew > 10 && delta.abs() > 1e-7);
        assert_eq!(h.cut(), before.cut());
        let host_events: Vec<_> = h.events.iter().filter(|e| e.site < n).copied().collect();
        assert_eq!(host_events, before.events);
    }

    #[test]
    fn a_disconnected_guest_can_leave_a_late_sealing_difference() {
        let mut w = World::new(Case::new(5));
        let guest = World::new(Case::new(37));
        let n = w.cells.len();
        let site = mouth(&w);
        let j = mouth(&guest);
        attach(&mut w, guest, site, j, 0.5);
        let low = w.full(8);
        w.edge.last_mut().unwrap().g = 1.;
        let high = w.full(8);
        let at = |h: &History, i| h.events.iter().find(|e| e.site == i).unwrap().tick;
        assert_eq!((at(&low, site), at(&high, site)), (8, 8));
        assert!(at(&low, n + j) > 8 && at(&high, n + j) > 8);
        let prefix = |h: &History| {
            h.events
                .iter()
                .filter(|e| e.site < n && e.tick < 36)
                .copied()
                .collect::<Vec<_>>()
        };
        assert_eq!(prefix(&low), prefix(&high));
        assert_eq!((low.cut(), high.cut()), (Some(36), Some(37)));
        let route = |h: &History| {
            let fluid: Vec<_> = h.state_at(&w, 36).into_iter().map(|g| g == FLUID).collect();
            crate::routes::path(&w.cells, &fluid, &w.left, &w.right)
        };
        assert!(route(&low).is_none());
        let (radius, ids) = route(&high).unwrap();
        assert!(radius > 0. && ids.contains(&1164));
        assert_eq!((at(&low, 1164), at(&high, 1164)), (36, 37));
        let delta = high.right_mass.last().unwrap() - low.right_mass.last().unwrap();
        eprintln!("delayed seal after {site} shut at 8, t=36 route={ids:?} r={radius:.8} B_delta={delta:.12}");
        assert!(delta < -0.05 && low.balance < 1e-8 && high.balance < 1e-8);
    }

    #[test]
    fn one_guest_response_changes_the_host_seal_after_disconnection() {
        use crate::carpet::Carpet;
        use crate::certificate::Request;
        let mut w = World::new(Case::new(5));
        let guest = World::new(Case::new(37));
        let i = mouth(&w);
        let inlet = mouth(&guest);
        let j = w.cells.len() + inlet;
        // Deliberately bracketed near a host transition. This is a
        // counterexample to a closure-time-only summary, not a frequency.
        let mut req = Request::new(8);
        req.start = 8;
        req.sharp = true;
        req.width = 100.;
        assert!(w.screen(req, i, 0.943).is_err());
        attach(&mut w, guest, i, inlet, 0.943);
        let early = w.full(8);
        let late = w.evolve(|k| Carpet::new(if k == j { 1 } else { 5 }, k, 8).exact());
        let prefix = |h: &History| {
            h.events
                .iter()
                .take_while(|e| e.tick < 36)
                .copied()
                .collect::<Vec<_>>()
        };
        let common = prefix(&early);
        assert_eq!(common, prefix(&late));
        assert!(common.iter().any(|e| e.site == i && e.tick == 8));
        assert!(common.iter().any(|e| e.site == j && e.tick == 20));
        assert_eq!((early.cut(), late.cut()), (Some(36), Some(37)));
        // The time-36 operator only uses decisions through tick 35.
        // Hold that prefix fixed and bound the decisive comparison from
        // opposite sides with the residual-certified endpoint solver.
        let template = w.template(&common);
        let mut target = vec![false; w.cells.len()];
        target[1164] = true;
        let lo = template.one_sided(&early.response, &target, 36, false)[36] - w.capacity[1164];
        let hi = template.one_sided(&late.response, &target, 36, true)[36] - w.capacity[1164];
        let delta = late.right_mass.last().unwrap() - early.right_mass.last().unwrap();
        eprintln!("one tree at {j}, responses {:.12}/{:.12}, common events={}, t=36 margins at 1164 >= {lo:.8e} and <= {hi:.8e}, B_delta={delta:.12}",
            early.response[j],late.response[j],common.len());
        assert!(lo > 0. && hi < 0. && delta < -0.03);
    }
}
