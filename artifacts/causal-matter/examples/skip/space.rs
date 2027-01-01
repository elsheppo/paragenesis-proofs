//! Conservative active-domain evolution. Unopened cells are zero. At a gate
//! we bound every ignored link, including the recipient's missing credit.
use super::{row, steps, Outcome};
use causal_matter::mineral::{substrate, Cell, Pulse, Water, PATCHES};

#[derive(Default, Clone, Copy)]
struct Site {
    idx: usize,
    g: f64,
    d: f64,
    x: Cell,
    pending: Water,
    // Larger and smaller neighbours in the active graph.
    positive: [u32; 3],
    missing: bool,
}
const NONE: u32 = u32::MAX;
// Allocate only 4 x 4 x 4 address pages containing a visited cell. No
// assignment or coefficient probe for a distant voxel is required.
struct Index {
    n: usize,
    pages: std::collections::BTreeMap<usize, Box<[u32; 64]>>,
    probes: u64,
}
impl Index {
    fn key(&self, i: usize) -> (usize, usize) {
        let n = self.n;
        let (x, y, z) = (i % n, i / n % n, i / n / n);
        (
            x / 4 + n * (y / 4 + n * (z / 4)),
            x % 4 + 4 * (y % 4 + 4 * (z % 4)),
        )
    }
    fn get(&mut self, i: usize) -> u32 {
        self.probes += 1;
        let (k, j) = self.key(i);
        self.pages.get(&k).map_or(NONE, |p| p[j])
    }
    fn set(&mut self, i: usize, id: u32) {
        self.probes += 1;
        let (k, j) = self.key(i);
        self.pages.entry(k).or_insert_with(|| Box::new([NONE; 64]))[j] = id;
    }
    fn cost(&self) -> u64 {
        self.probes + 64 * self.pages.len() as u64
    }
}
struct Grid {
    n: usize,
    seed: u64,
    id: Index,
    sites: Vec<Site>,
    rim: Vec<u32>,
}
impl Grid {
    fn new(n: usize, seed: u64) -> Self {
        assert!(n.pow(3) < NONE as usize);
        Self {
            n,
            seed,
            id: Index {
                n,
                pages: Default::default(),
                probes: 0,
            },
            sites: vec![],
            rim: vec![],
        }
    }
    fn add(&mut self, i: usize) -> u32 {
        let old = self.id.get(i);
        if old != NONE {
            return old;
        }
        let n = self.n;
        let id = self.sites.len() as u32;
        self.id.set(i, id);
        let center = [i % n, i / n % n, i / n / n].map(|u| (u as f64 + 0.5) / n as f64);
        let mut c = Site {
            idx: i,
            g: substrate(self.seed, center),
            positive: [NONE; 3],
            ..Site::default()
        };
        for (axis, s) in [1, n, n * n].into_iter().enumerate() {
            let pos = i / s % n;
            if pos > 0 {
                let j = self.id.get(i - s);
                if j != NONE {
                    self.sites[j as usize].positive[axis] = id;
                } else {
                    c.missing = true;
                }
            }
            if pos < n - 1 {
                c.positive[axis] = self.id.get(i + s);
                c.missing |= c.positive[axis] == NONE;
            }
        }
        if c.missing {
            self.rim.push(id);
        }
        self.sites.push(c);
        id
    }
    fn ports(&mut self, pulse: &Pulse) -> [Vec<u32>; PATCHES] {
        let n = self.n;
        std::array::from_fn(|p| {
            if pulse.baths[p].is_none() {
                return vec![];
            }
            let [u, v] = [[1, 2], [0, 2], [0, 1]][p / 8];
            let mut q = [0; 3];
            q[p / 8] = if p & 4 == 0 { 0 } else { n - 1 };
            let mut ids = Vec::with_capacity(n * n / 4);
            for j in 0..n / 2 {
                for i in 0..n / 2 {
                    q[u] = i + (p & 1) * (n / 2);
                    q[v] = j + ((p >> 1) & 1) * (n / 2);
                    ids.push(self.add(q[0] + n * (q[1] + n * q[2])));
                }
            }
            ids
        })
    }
    fn expand(&mut self, threshold: f64) -> (f64, u64) {
        let n = self.n;
        let mut worst = 0f64;
        let mut keep = 0;
        let count = self.rim.len();
        for k in 0..count {
            let j = self.rim[k];
            let site = &self.sites[j as usize];
            let i = site.idx;
            let peak = site.x.a.abs().max(site.x.b.abs()).max(site.x.t.abs());
            if peak > threshold {
                for s in [1, n, n * n] {
                    let pos = i / s % n;
                    if pos > 0 {
                        self.add(i - s);
                    }
                    if pos < n - 1 {
                        self.add(i + s);
                    }
                }
            } else {
                worst = worst.max(peak);
                self.rim[keep] = j;
                keep += 1;
            }
        }
        self.rim.drain(keep..count);
        (worst, count as u64)
    }
    fn evolve(
        &mut self,
        ids: &[Vec<u32>; PATCHES],
        baths: &mut [Option<Water>; PATCHES],
        dt: f64,
    ) -> f64 {
        let mut flux = 0f64;
        let h = 1. / self.n as f64;
        let vol = 1. / self.n.pow(3) as f64;
        for c in &mut self.sites {
            let f = 1. - 4. * c.x.m;
            c.d = c.g * (0.01 + 0.99 * f * f * f);
            c.pending = Water::default();
        }
        for i in 0..self.sites.len() {
            let mut a = self.sites[i].pending;
            let di = self.sites[i].d;
            let u = self.sites[i].x;
            for j in self.sites[i].positive {
                if j == NONE {
                    continue;
                }
                let b = &mut self.sites[j as usize];
                let f = (dt / (h * h)) * (2. * di * b.d / (di + b.d));
                let da = (b.x.a - u.a) * f;
                let db = (b.x.b - u.b) * f;
                let dq = (b.x.t - u.t) * f;
                flux = flux.max(da.abs()).max(db.abs()).max(dq.abs());
                a.a += da;
                a.b += db;
                a.t += dq;
                b.pending.a -= da;
                b.pending.b -= db;
                b.pending.t -= dq;
            }
            self.sites[i].pending = a;
        }
        for (contact, which) in baths.iter_mut().zip(ids) {
            let Some(w) = contact else { continue };
            let mut sum = Water::default();
            for &k in which {
                let c = &mut self.sites[k as usize];
                let f = dt / h * (1. / (0.125 + 0.5 * h / c.d));
                let da = (w.a - c.x.a) * f;
                let db = (w.b - c.x.b) * f;
                let dq = (w.t - c.x.t) * f;
                flux = flux.max(da.abs()).max(db.abs()).max(dq.abs());
                c.pending.a += da;
                c.pending.b += db;
                c.pending.t += dq;
                sum.a += da;
                sum.b += db;
                sum.t += dq;
            }
            w.a -= sum.a * (vol / 0.05);
            w.b -= sum.b * (vol / 0.05);
            w.t -= sum.t * (vol / 0.05);
        }
        for c in &mut self.sites {
            let z = &mut c.x;
            z.a += c.pending.a;
            z.b += c.pending.b;
            z.t += c.pending.t;
            let r = z.a * z.b - 0.0225;
            let m = 4. * z.m;
            let inc = dt * 32. * r * if r > 0. { 1. - m } else { m };
            z.a -= inc;
            z.b -= inc;
            z.m += inc;
        }
        flux
    }
    fn inventory(&self) -> Cell {
        let mut m = Cell::default();
        for x in self.sites.iter().map(|c| c.x) {
            m.a += x.a;
            m.b += x.b;
            m.t += x.t;
            m.m += x.m;
        }
        let k = self.n.pow(3) as f64;
        Cell {
            a: m.a / k,
            b: m.b / k,
            t: m.t / k,
            m: m.m / k,
        }
    }
}

// Reverse upper bound for every future measurement, including flux from a
// finite bath. The returned price is per unit of omitted pre-reaction error.
#[derive(Clone, Copy)]
struct Step {
    jump: f64,
    face: f64,
    dt: f64,
}
impl Step {
    fn new(n: usize, p: &Pulse) -> Self {
        let dt = p.duration / steps(n, p) as f64;
        let nn = (n * n) as f64;
        Self {
            dt,
            face: dt * nn * 6.,
            jump: 128. / n as f64, // Planning heuristic only. Replaced by actual transfer envelope before accepting an update.
        }
    }
    fn weights(self, liquid: f64, solid: f64) -> (f64, f64) {
        let x = (1. + 32. * self.dt) * liquid + 66. * self.dt * solid;
        (x, self.jump * x + 132. * self.dt * liquid + solid)
    }
    fn advance(self, liquid: f64, solid: f64, missing: f64) -> (f64, f64) {
        let pre = liquid + self.jump * solid + self.face * missing;
        (
            pre * (1. + 32. * self.dt) + 132. * self.dt * solid,
            solid + 66. * self.dt * pre,
        )
    }
}
fn prices(n: usize, ps: &[Pulse], k: usize) -> Vec<f64> {
    let (mut l, mut s) = (1., 4.);
    let mut v = Vec::with_capacity(k);
    for p in ps.iter().rev() {
        let op = Step::new(n, p);
        for _ in 0..steps(n, p) {
            (l, s) = op.weights(l, s);
            let scale = op.face * l;
            v.push(if scale > 1e200 {
                0.
            } else {
                0.008 / (k as f64 * scale)
            });
        }
    }
    v
}
pub(super) fn run(n: usize, seed: u64, ps: &[Pulse], exact: bool) -> Outcome {
    let count = ps.iter().map(|p| steps(n, p)).sum::<usize>();
    let mut plan = if exact {
        vec![0.; count]
    } else {
        prices(n, ps, count)
    };
    let mut bank = Grid::new(n, seed);
    let mut o = Outcome::new("front");
    let (mut e, mut m) = (0., 0.);
    for p in ps {
        let rate = Step::new(n, p);
        let ids = bank.ports(p);
        let mut w = p.baths;
        let b = ids.iter().map(Vec::len).sum::<usize>() as u64;
        for _ in 0..steps(n, p) {
            let (missing, cost) = bank.expand(plan.pop().unwrap());

            o.tests += cost + 1;
            o.updates += bank.sites.len() as u64;
            o.bath_faces += b;
            let peak = bank.evolve(&ids, &mut w, rate.dt);
            let measured = Step {
                jump: 192. * peak,
                ..rate
            };
            (e, m) = measured.advance(e, m, missing);
            if !(0.0..=0.00999).contains(&(e + 4. * m)) {
                let mut safe = super::dense(n, seed, ps, false);
                safe.method = "retry";
                safe.geometry += bank.sites.len() as u64;
                safe.updates += o.updates;
                safe.bath_faces += o.bath_faces;
                safe.tests += o.tests + bank.id.cost();
                return safe;
            }
        }
        let inv = bank.inventory();
        o.tests += bank.sites.len() as u64;
        o.rows.push(row(p, &w, inv));
    }
    o.geometry = bank.sites.len() as u64;
    o.tests += bank.id.cost();
    o.bound = e + 4. * m;
    o
}
