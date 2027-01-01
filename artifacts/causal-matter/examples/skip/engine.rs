#[path = "dose.rs"]
mod dose;
#[path = "heat.rs"]
mod heat;
use causal_matter::mineral::{Cell, Model, Pulse, Water, PATCHES};
#[path = "space.rs"]
mod space;
pub type Row = [f64; 76];
pub struct Outcome {
    pub method: &'static str,
    pub rows: Vec<Row>,
    pub updates: u64,
    pub geometry: u64,
    pub tests: u64,
    pub bath_faces: u64,
    pub bound: f64,
}
impl Outcome {
    fn new(method: &'static str) -> Self {
        Self {
            method,
            rows: vec![],
            updates: 0,
            geometry: 0,
            tests: 0,
            bath_faces: 0,
            bound: 0.,
        }
    }
    pub fn charged(&self) -> u64 {
        self.updates + self.tests + self.geometry
    }
}
pub fn steps(n: usize, p: &Pulse) -> usize {
    (p.duration * (10 * n * n + 256) as f64).ceil() as usize
}
fn row(p: &Pulse, w: &[Option<Water>; PATCHES], z: Cell) -> Row {
    let mut a = [0.; 76];
    for (j, t) in p.baths.iter().zip(w).enumerate() {
        if let (Some(b), Some(r)) = t {
            a[3 * j..3 * j + 3].copy_from_slice(&[b.a - r.a, b.b - r.b, b.t - r.t]);
        }
    }
    a[72..].copy_from_slice(&[z.a, z.b, z.t, 4. * z.m]);
    a
}
fn faces(n: usize, p: &Pulse) -> u64 {
    (p.baths.iter().flatten().count() * n * n / 4 * steps(n, p)) as u64
}

/// Bound all net mineral changes in a closed suffix from an exact checkpoint.
fn envelope(x: &[Cell], dt: f64, k: usize) -> (f64, f64) {
    let (mut up, mut down, mut m, mut a, mut b) = (0., 0., 0., 0., 0.);
    for c in x {
        let s = 0.5 * (c.a + c.b);
        let d = 0.5 * (c.a - c.b);
        up += (s - 0.15).max(0.);
        down += ((0.0225 + d * d).sqrt() - s).max(0.);
        m += c.m;
        a += c.a;
        b += c.b;
    }
    let n = x.len() as f64;
    (
        up.min(a).min(b).min(n * 0.25 - m).max(0.) / n,
        down.min(m * (1. - (1. - 2.88 * dt).powf(k as f64))) / n,
    )
}
fn finish(model: &Model, x: &mut [Cell], n: usize, p: &Pulse, answer: &mut Outcome) {
    let mut left = steps(n, p);
    let dt = p.duration / left as f64;
    loop {
        let (up, down) = envelope(x, dt, left);
        answer.tests += x.len() as u64;
        if up + down <= 0.00499 {
            answer.tests += x.len() as u64;
            let mut z = model.inventory(x);
            let q = 0.5 * (up - down);
            z.a -= q;
            z.b -= q;
            z.m += q;
            answer.rows.push(row(p, &p.baths, z));
            answer.bound = 2. * (up + down);
            answer.method = "closed";
            break;
        }
        // Advancing a prefix with all faces reflecting needs no bath state.
        let chunk = (steps(n, p) / 20).max(4).min(left);
        // Avoid accidentally inserting an extra Euler step when the
        // product dt * chunk * rate rounds above an integer. The split
        // is exact in real arithmetic. Binary64 corrections are at most
        // four ulps of duration, never a deliberate change in step count.
        let mut sub = Pulse {
            duration: dt * chunk as f64,
            ..Pulse::default()
        };
        for _ in 0..4 {
            if steps(n, &sub) == chunk {
                break;
            }
            sub.duration = if steps(n, &sub) > chunk {
                sub.duration.next_down()
            } else {
                sub.duration.next_up()
            };
        }
        assert_eq!(steps(n, &sub), chunk);
        let r = model.advance(x, &sub);
        answer.updates += (x.len() * chunk) as u64;
        answer.tests += 4 * x.len() as u64;
        left -= chunk;
        if left == 0 {
            answer.rows.push(row(p, &p.baths, r.inventory));
            break;
        }
    }
}
fn dense(n: usize, seed: u64, ps: &[Pulse], allow: bool) -> Outcome {
    let mut o = Outcome::new("dense");
    let model = Model::new(n, seed);
    let mut cells = model.initial();
    o.geometry = cells.len() as u64;
    o.tests += cells.len() as u64; // clean state
    for (j, p) in ps.iter().enumerate() {
        if allow && j + 1 == ps.len() && p.baths.iter().all(Option::is_none) {
            finish(&model, &mut cells, n, p, &mut o);
            break;
        }
        o.tests += 4 * cells.len() as u64; // validation, two scratch arrays, inventory
        let r = model.advance(&mut cells, p);
        o.bath_faces += faces(n, p);
        o.updates += (cells.len() * r.substeps) as u64;
        o.rows.push(row(p, &r.spent, r.inventory));
    }
    o
}
fn valid(n: usize, ps: &[Pulse]) {
    assert!(
        (4..=1000000).contains(&n) && n.is_multiple_of(2) && !ps.is_empty() && ps.len() <= 1024
    );
    for p in ps {
        assert!(p.duration > 0. && p.duration <= 1.);
        for w in p.baths.iter().flatten() {
            assert!([w.a, w.b, w.t].into_iter().all(|v| (0.0..=1.).contains(&v)));
        }
    }
}
pub fn predict(n: usize, seed: u64, ps: &[Pulse], strategy: &str) -> Outcome {
    let mut o = dispatch(n, seed, ps, strategy);
    o.tests += ps.len() as u64 * 160;
    if matches!(o.method, "front" | "retry") {
        o.tests += ps.iter().map(|p| steps(n, p) as u64).sum::<u64>();
    }
    if strategy == "exact" && o.method == "front" {
        o.method = "support";
    }
    o
}
fn dispatch(n: usize, seed: u64, ps: &[Pulse], strategy: &str) -> Outcome {
    valid(n, ps);
    if strategy == "exact" || strategy == "front" {
        assert!(n <= 256, "explicit experiments are bounded at side 256");
        return space::run(n, seed, ps, strategy == "exact");
    }
    assert_eq!(strategy, "auto");
    if ps
        .iter()
        .flat_map(|p| p.baths.iter().flatten())
        .all(|w| w.a == 0. && w.b == 0. && w.t == 0.)
    {
        let mut o = Outcome::new("empty");
        o.rows = vec![[0.; 76]; ps.len()];
        o.tests = ps.len() as u64 * 24;
        return o;
    }
    if let Some(o) = dose::offer(n, ps) {
        return o;
    }
    assert!(
        n <= 256,
        "no whole-schedule certificate, requires an explicit run"
    );
    let time = ps.iter().map(|p| p.duration).sum::<f64>();
    if time <= 0.012 && ps.iter().all(|p| p.baths.iter().flatten().count() <= 8) {
        return space::run(n, seed, ps, false);
    }
    let cells = n.pow(3) as u64;
    if let Some((rows, updates, bound, meter)) = heat::attempt(n, seed, ps) {
        return Outcome {
            method: if meter.retry { "heat_retry" } else { "heat" },
            rows,
            updates,
            geometry: cells,
            tests: meter.checks,
            bath_faces: meter.faces,
            bound,
        };
    }
    dense(n, seed, ps, true)
}
