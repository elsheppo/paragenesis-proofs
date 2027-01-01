// Decide where a thin membrane could reroute a fixed dose before growing any new volume.
static PATCH: AtomicU32 = AtomicU32::new(0);
// One process per seed. Held fixed across all growth trajectories in the process.
static QUADRANT: AtomicU32 = AtomicU32::new(0);
static MASK: std::sync::Mutex<Vec<bool>> = std::sync::Mutex::new(Vec::new());
const LOSS: f64 = 0.9;
const SCALE: usize = if cfg!(finer) { 2 } else { 1 };
const W: usize = 6 * SCALE;
const H: f32 = 0.30 / SCALE as f32;
const LK: f64 = 1.15;
const DOSE: f64 = 90.0;
fn xyz(i: usize, [nx, ny, _]: [usize; 3]) -> [usize; 3] {
    [i % nx, i / nx % ny, i / (nx * ny)]
}
fn roi(i: usize, dims: [usize; 3]) -> bool {
    let [x, y, _] = xyz(i, dims);
    let quadrant = QUADRANT.load(Ordering::Relaxed);
    (2 * x >= dims[0]) == (quadrant & 1 == 0) && (2 * y >= dims[1]) == (quadrant & 2 == 0)
}
// x-normal membrane, midpoint belongs to a single yz tile. Zero is reserved for the open state.
fn patch_id(i: usize, j: usize, d: [usize; 3]) -> usize {
    let [x, y, z] = xyz(i, d);
    let [a, b, c] = xyz(j, d);
    if x == a
        || y.min(b) == 0
        || y.max(b) + 1 == d[1]
        || z.min(c) == 0
        || z.max(c) + 1 == d[2]
        || x.min(a) == 0
        || x.max(a) + 1 == d[0]
    {
        return 0;
    }
    x.max(a) + d[0] * ((y + b + 1) / (2 * W) + (d[1] / W) * ((z + c + 1) / (2 * W)))
}
#[derive(Clone, Copy)]
struct Link {
    a: usize,
    b: usize,
    g: f64,
    k: usize,
}
struct Graph {
    links: Vec<Link>,
    w: Vec<f64>,
    q: Vec<f64>,
    s: Vec<f64>,
    d: [usize; 3],
}
impl Graph {
    fn build(f: &MorphogenesisField) -> Self {
        let d = f.dims;
        let [nx, ny, nz] = d;
        assert!(ny % W == 0 && nz % W == 0);
        let mut ix = vec![usize::MAX; f.phi.len()];
        let mut n = 1;
        // Outer box is insulating in the proxy. Engine ghost cells use a copied interior value.
        for (i, id) in ix.iter_mut().enumerate() {
            let [x, y, z] = xyz(i, d);
            if x == 0
                || x + 1 == nx
                || y == 0
                || y + 1 == ny
                || z == 0
                || z + 1 == nz
                || f.phi[i] >= 0.
            {
                continue;
            }
            if f.feeds[i] {
                *id = 0
            } else {
                *id = n;
                n += 1
            }
        }
        let mut w = vec![0.; n];
        let mut q = w.clone();
        let mut s = w.clone();
        s[0] = 1.;
        let mut links = vec![];
        for (i, &u) in ix.iter().enumerate() {
            if u == usize::MAX {
                continue;
            }
            for &(dx, dy, dz, weight) in &NEIGHBORS_18_ISO {
                let j = (i as isize + dx + dy * nx as isize + dz * (nx * ny) as isize) as usize;
                let v = ix[j];
                let g = weight as f64;
                if f.phi[j] >= 0. {
                    if u == 0 {
                        continue;
                    }
                    let ell = ((dx * dx + dy * dy + dz * dz) as f64).sqrt();
                    let theta = ((-f.phi[i] as f64) / ((f.phi[j] - f.phi[i]) as f64).max(1e-6)
                        * ell)
                        .clamp(0.02, 1.42);
                    let sink = g / (theta + LK / H as f64);
                    w[u] += sink;
                    if roi(i, d) {
                        q[u] += sink
                    }
                } else if i < j && v != usize::MAX && u != v {
                    links.push(Link {
                        a: u,
                        b: v,
                        g,
                        k: patch_id(i, j, d),
                    });
                }
            }
        }
        Self { links, w, q, s, d }
    }
    fn solve(&self, rhs: &[f64], loss: &[f64]) -> Vec<f64> {
        let n = self.w.len();
        let mut diag = self.w.clone();
        let mut terms = Vec::with_capacity(self.links.len());
        for &Link { a, b, g, k } in &self.links {
            let h = g * (1. - loss[k]);
            diag[a] += h;
            diag[b] += h;
            terms.push((a, b, h));
        }
        assert!(diag.iter().all(|x| *x > 0.));
        let apply = |x: &[f64], y: &mut [f64]| {
            for i in 0..n {
                y[i] = diag[i] * x[i]
            }
            for &(a, b, h) in &terms {
                y[a] -= h * x[b];
                y[b] -= h * x[a];
            }
        };
        let mut x = vec![0.; n];
        let mut r = rhs.to_vec();
        let mut y = x.clone();
        let mut z: Vec<_> = (0..n).map(|i| r[i] / diag[i]).collect();
        let mut p = z.clone();
        let mut rz = dot(&r, &z);
        let tol = 1e-20 * dot(rhs, rhs);
        for _ in 0..2000 {
            apply(&p, &mut y);
            let alpha = rz / dot(&p, &y);
            for i in 0..n {
                x[i] += alpha * p[i];
                r[i] -= alpha * y[i];
            }
            if dot(&r, &r) < tol {
                apply(&x, &mut y);
                let res: f64 = (0..n).map(|i| (rhs[i] - y[i]).powi(2)).sum();
                assert!(res < 4. * tol, "res {res} tolerance {tol}");
                return x;
            }
            for i in 0..n {
                z[i] = r[i] / diag[i]
            }
            let next = dot(&r, &z);
            let beta = next / rz;
            for i in 0..n {
                p[i] = z[i] + beta * p[i]
            }
            rz = next
        }
        panic!("no convergence")
    }
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn grow(seed: u32, k: usize, run: bool) -> MorphogenesisField {
    PATCH.store(k as u32, Ordering::Relaxed);
    let c = MorphEpisode {
        reaction_length_mm: LK,
        capillary_length_mm: 0.22,
        deposited_volume_mm3: DOSE,
        steps: 8,
        regime_tag: 0,
    };
    let schedule = [c];
    MorphogenesisField::evolve(
        Vec3::new(9., 10.8, 3.6),
        H,
        seed,
        if run { &schedule } else { &[] },
    )
}
fn region(g: &MorphogenesisField) -> f64 {
    let phi: Vec<f32> = g
        .phi
        .iter()
        .enumerate()
        .filter(|(i, _)| roi(*i, g.dims))
        .map(|(_, p)| *p)
        .collect();
    count_solid_volume(&phi, H)
}
fn main() {
    let seed: u32 = std::env::args().nth(1).unwrap().parse().unwrap();
    let mode = std::env::args().nth(2).unwrap();
    let quadrant = std::env::var("PORE_QUADRANT")
        .unwrap_or_else(|_| "0".into())
        .parse::<u32>()
        .unwrap();
    assert!(quadrant < 4);
    QUADRANT.store(quadrant, Ordering::Relaxed);
    let base = grow(seed, 0, false);
    let d = base.dims;
    let n = d[0] * (d[1] / W) * (d[2] / W);
    if mode == "transfer" {
        assert_eq!(d, [60 * SCALE, 72 * SCALE, 24 * SCALE]);
        let initial = region(&base);
        let ref_grow = grow(seed, 0, true);
        let ref_total = ref_grow.metrics.added_solid_mm3;
        let ref_net = region(&ref_grow) - initial;
        let ref_share = ref_net / ref_total;
        for arg in std::env::args().skip(3) {
            let (name, list) = arg.split_once('=').unwrap();
            let keys: Vec<usize> = list.split(',').map(|s| s.parse().unwrap()).collect();
            let mut mask = vec![false; n];
            for &k in &keys {
                // original id = face index in x + nx * tile index in yz.
                // Both face index and nx double. The physical yz tiles stay fixed.
                assert!(k > 0 && k % 60 != 0 && !mask[k * SCALE]);
                mask[k * SCALE] = true;
            }
            *MASK.lock().unwrap() = mask;
            let g = grow(seed, usize::MAX, true);
            assert_eq!(base.initial_solid, g.initial_solid);
            let total = g.metrics.added_solid_mm3;
            let net = region(&g) - initial;
            println!("{seed},{quadrant},{name},{},{H},{ref_share:.11},{:.11},{:.8},{ref_total:.7},{total:.7}",keys.len(),net/total-ref_share,net-ref_net);
        }
        return;
    }
    assert_eq!(SCALE, 1);
    let t = std::time::Instant::now();
    let net = Graph::build(&base);
    let mut loss = vec![0.; n];
    let u = net.solve(&net.s, &loss);
    let z = net.solve(&net.q, &loss);
    let f = dot(&u, &net.q);
    assert!((dot(&u, &net.w) - 1.).abs() < 1e-7 && (z[0] - f).abs() < 1e-7);
    let mut score = vec![0.; n];
    let mut flow = score.clone();
    let mut count = vec![0; n];
    for &Link { a, b, g, k } in &net.links {
        if k == 0 {
            continue;
        }
        let flux = g * (u[a] - u[b]);
        flow[k] += flux.abs();
        score[k] += LOSS * flux * (z[a] - z[b]);
        count[k] += 1;
    }
    eprintln!(
        "seed {seed} dims {d:?} nodes {} links {} target {f:.6} predicted in {}ms",
        net.s.len(),
        net.links.len(),
        t.elapsed().as_millis()
    );
    let ids: Vec<_> = (1..n)
        .filter(|k| count[*k] >= 30 && flow[*k] > 1e-12)
        .collect();
    if mode == "plan" {
        for k in ids {
            println!("{seed},{k},{},{:.13e},{:.13e}", count[k], flow[k], score[k])
        }
        return;
    }
    if mode == "batch" {
        let original = region(&base);
        let measure = |patches: &[usize]| {
            let mut mask = vec![false; n];
            for &k in patches {
                assert!(ids.contains(&k) && !mask[k]);
                mask[k] = true
            }
            *MASK.lock().unwrap() = mask;
            let g = grow(seed, usize::MAX, true);
            assert_eq!(base.initial_solid, g.initial_solid);
            let whole = g.metrics.added_solid_mm3;
            let gain = region(&g) - original;
            (gain / whole, whole, gain, g.phi)
        };
        let (reference, total0, vol0, control) = measure(&[]);
        let check = paragenesis::morphogenesis::MorphogenesisField::evolve(
            Vec3::new(9., 10.8, 3.6),
            H,
            seed,
            &[MorphEpisode {
                reaction_length_mm: LK,
                capillary_length_mm: 0.22,
                deposited_volume_mm3: DOSE,
                steps: 8,
                regime_tag: 0,
            }],
        );
        assert_eq!(check.phi, control);
        for arg in std::env::args().skip(3) {
            let (name, list) = arg.split_once('=').unwrap();
            let keys: Vec<usize> = list.split(',').map(|s| s.parse().unwrap()).collect();
            let pred: f64 = keys.iter().map(|&k| score[k]).sum();
            loss.fill(0.);
            for &k in &keys {
                loss[k] = LOSS
            }
            let uu = net.solve(&net.s, &loss);
            let zz = net.solve(&net.q, &loss);
            let m = dot(&net.q, &uu) - f;
            let rad = ((uu[0] - u[0]) * (dot(&net.q, &zz) - dot(&net.q, &z))).sqrt();
            assert!((m - (zz[0] - z[0])).abs() < 1e-7 && m.abs() <= rad + 1e-9);
            let (share, total, vol, _) = measure(&keys);
            println!("{seed},{quadrant},{name},{},{pred:.11},{m:.11},{:.11},{:.11},{reference:.11},{:.11},{:.8},{total0:.7},{total:.7}",keys.len(),(m-rad)/2.,(m+rad)/2.,share-reference,vol-vol0);
        }
        return;
    }
    let selected: Vec<usize> = std::env::args()
        .skip(3)
        .map(|k| k.parse().unwrap())
        .collect();
    assert!(selected.iter().all(|k| ids.contains(k)));
    if mode == "group" {
        for &k in &selected {
            loss[k] = LOSS;
        }
        let uu = net.solve(&net.s, &loss);
        let zz = net.solve(&net.q, &loss);
        let x = uu[0] - u[0];
        let y = dot(&net.q, &zz) - dot(&net.q, &z);
        let m = zz[0] - z[0];
        let rad = (x * y).sqrt();
        assert!(m.abs() <= rad + 1e-9);
        println!(
            "{seed},{},{:.12},{:.12},{:.12},{:.12},{:.12},{:.12}",
            selected.len(),
            f,
            x,
            y,
            m,
            (m - rad) / 2.,
            (m + rad) / 2.
        );
        return;
    }
    assert_eq!(mode, "run");
    let original = region(&base);
    let measure = |k| {
        let g = grow(seed, k, true);
        assert_eq!(base.initial_solid, g.initial_solid);
        let whole = g.metrics.added_solid_mm3;
        ((region(&g) - original) / whole, whole)
    };
    let (ref_share, ref_total) = measure(0);
    let check = paragenesis::morphogenesis::MorphogenesisField::evolve(
        Vec3::new(9., 10.8, 3.6),
        H,
        seed,
        &[MorphEpisode {
            reaction_length_mm: LK,
            capillary_length_mm: 0.22,
            deposited_volume_mm3: DOSE,
            steps: 8,
            regime_tag: 0,
        }],
    );
    assert_eq!(check.phi, grow(seed, 0, true).phi, "unmodified replay");
    eprintln!("unmodified replay matched. reference {ref_share} net {ref_total}");
    for k in selected {
        loss[k] = LOSS;
        let fixed = dot(&net.q, &net.solve(&net.s, &loss)) - f;
        loss[k] = 0.;
        let (share, total) = measure(k);
        println!("{seed},{k},{:.12e},{:.12e},{fixed:.12e},{:.12e},{total:.7},{ref_share:.9},{ref_total:.7}",flow[k],score[k],share-ref_share);
    }
}
