//! A moving cut through a finite-volume body. Time is in unit chemistry ticks.
//! Topology changes at the end of a tick. See INTERACTION.md.
use crate::cells::{self, Cell};
use crate::flux::{Edge, Solver};

pub const WALL: u8 = 255;
pub const FLUID: u8 = 0;

#[derive(Clone, Copy, Debug)]
pub struct Case {
    pub seed: u64,
    pub steps: usize,
    pub dims: [usize; 3],
    pub diffusion: f64,
    pub density: f64,
    pub anisotropy: f64,
    pub release: f64,
    pub off: u8,
    /// Apply a change to the left bath after this many ticks.
    pub switch: (usize, f64),
}
impl Case {
    pub fn new(seed: u64) -> Self {
        Self {
            seed,
            steps: 70,
            dims: [17, 13, 8],
            diffusion: 5.,
            density: 3.6,
            anisotropy: 0.94,
            release: 0.029,
            off: 0,
            switch: (usize::MAX, 1.),
        }
    }
    pub fn bath(&self, t: usize) -> f64 {
        let pulse = if (t / 10).is_multiple_of(2) {
            1.25
        } else {
            0.78
        };
        pulse
            * if t >= self.switch.0 {
                self.switch.1
            } else {
                1.
            }
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Neighbor {
    pub j: usize,
    pub area: f64,
    pub axis: [f64; 3],
}
pub struct World {
    pub case: Case,
    pub cells: Vec<Cell>,
    pub adj: Vec<Vec<Neighbor>>,
    pub initial: Vec<u8>,
    pub feed: Vec<f64>,
    pub capacity: Vec<f64>,
    pub edge: Vec<Edge>,
    pub left: Vec<bool>,
    pub right: Vec<bool>,
    pub lane: Vec<usize>,
    pub(crate) affinity: Vec<f64>,
    pub(crate) axes: Vec<[[f64; 3]; 3]>,
}
fn hash(mut x: u64) -> f64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    ((x ^ (x >> 31)) >> 11) as f64 / (1u64 << 53) as f64
}
fn dot(u: [f64; 3], v: [f64; 3]) -> f64 {
    u[0] * v[0] + u[1] * v[1] + u[2] * v[2]
}
fn frame(seed: u64, id: usize) -> [[f64; 3]; 3] {
    let a = hash(seed ^ ((id * 23147) as u64)) * std::f64::consts::PI;
    let b = hash(seed ^ ((id * 12341) as u64)) * 1.4 - 0.7;
    let (s, c) = a.sin_cos();
    let (u, v) = b.sin_cos();
    [[c * v, s * v, u], [-s, c, 0.], [-c * u, -s * u, v]]
}
impl World {
    pub fn new(case: Case) -> Self {
        let [nx, ny, nz] = case.dims;
        assert!(nx >= 13 && ny >= 11 && nz >= 6 && (0. ..=1.).contains(&case.anisotropy));
        let cells = cells::build(case.dims, 1., 0.295, case.seed);
        let n = cells.len();
        let mut w = Self {
            case,
            cells,
            adj: vec![vec![]; n],
            initial: vec![FLUID; n],
            feed: vec![0.; n],
            capacity: vec![0.; n],
            edge: vec![],
            left: vec![false; n],
            right: vec![false; n],
            lane: vec![0; n],
            affinity: vec![0.; n],
            axes: (0..=8).map(|k| frame(case.seed, k)).collect(),
        };
        let mid = nx / 2;
        let dy = ny / 4;
        let z0 = nz / 2;
        for (i, cell) in w.cells.iter().enumerate() {
            let (x, y, z) = (i % nx, i / nx % ny, i / (nx * ny));
            let k = usize::from(y >= ny / 2);
            let yc = [dy, ny - 1 - dy][k];
            w.lane[i] = k;
            w.left[i] = x < mid - 2;
            w.right[i] = x > mid + 2;
            let aperture = (y.abs_diff(yc) as f64 / 2.45).powi(2)
                + ((z as f64 - z0 as f64 + 0.5) / [2.45, 2.15][k]).powi(2);
            if !w.left[i] && !w.right[i] && aperture > 1. {
                w.initial[i] = WALL;
            }
            let r = hash(case.seed.wrapping_add(i as u64 * 3793));
            w.capacity[i] = case.density * cell.volume * (0.7 + 0.6 * r);
            // Chemical habitat: the septum and its two rims are more reactive.
            w.affinity[i] = if x.abs_diff(mid) <= 3 { 1. } else { 0.095 };
            for f in &cell.faces {
                if let Some(j) = f.other {
                    let d = std::array::from_fn(|a| w.cells[j].p[a] - cell.p[a]);
                    let norm = dot(d, d).sqrt();
                    w.adj[i].push(Neighbor {
                        j,
                        area: f.area,
                        axis: d.map(|v| v / norm),
                    });
                    if i < j {
                        w.edge.push(Edge::new(i, j, case.diffusion * f.area / norm));
                    }
                } else if f.vertices.iter().all(|v| v[0] == 0.) {
                    w.feed[i] += case.diffusion * f.area / cell.p[0];
                }
            }
        }
        // Anchors lie inside the two openings. A separate seed grows in B.
        for (g, [x, y, z]) in [
            [mid, dy, z0 - 2],
            [mid + 1, dy, z0 + 1],
            [mid - 1, dy + 2, z0],
            [mid, ny - 1 - dy, z0 + 1],
            [mid - 1, ny - 1 - dy, z0 - 2],
            [mid + 1, ny - 1 - dy - 2, z0 - 1],
            [nx - 3, ny / 2, z0],
            [mid - 3, dy, z0 + 2],
        ]
        .into_iter()
        .enumerate()
        {
            let i = x + nx * (y + ny * z);
            let id = (g + 1) as u8;
            assert_eq!(w.initial[i], FLUID);
            if case.off != id {
                w.initial[i] = id;
            }
        }
        w
    }
    pub fn solver(&self, ratio: f64) -> Solver {
        Solver::new(
            self.cells.len(),
            self.edge
                .iter()
                .map(|e| Edge::new(e.i, e.j, ratio * e.g))
                .collect(),
        )
    }
    pub(crate) fn activity(&self, i: usize, face: Neighbor, g: u8) -> f64 {
        let aligned = self.axes[g as usize]
            .iter()
            .map(|&e| dot(e, face.axis).abs())
            .fold(0., f64::max);
        let s = self.case.anisotropy;
        let speed = if g == 7 { 2.4 } else { 1.6 + 0.26 * g as f64 };
        face.area * speed * (1. - s + s * aligned.powi(18)) * self.affinity[i]
    }
    pub fn front(&self, state: &[u8]) -> Front {
        let n = state.len();
        let mut f = Front {
            active: state.iter().map(|&v| v == FLUID).collect(),
            q: vec![0.; n],
            parent: vec![usize::MAX; n],
        };
        for (i, neighbors) in self.adj.iter().enumerate() {
            if !f.active[i] {
                continue;
            }
            let mut best = 0.;
            for &face in neighbors {
                let j = face.j;
                let g = state[j];
                if g == FLUID || g == WALL {
                    continue;
                }
                let rate = self.activity(i, face, g);
                f.q[i] += rate;
                if rate > best {
                    best = rate;
                    f.parent[i] = j;
                }
            }
        }
        f
    }
    pub fn connected(&self, state: &[u8], lane: Option<usize>) -> bool {
        let mut seen = vec![false; state.len()];
        let mut stack = Vec::new();
        for (i, &l) in self.left.iter().enumerate() {
            if l && state[i] == FLUID {
                stack.push(i);
                seen[i] = true;
            }
        }
        while let Some(i) = stack.pop() {
            if self.right[i] {
                return true;
            }
            for &Neighbor { j, .. } in &self.adj[i] {
                if !seen[j]
                    && state[j] == FLUID
                    && (self.left[j] || self.right[j] || lane.is_none_or(|k| k == self.lane[j]))
                {
                    stack.push(j);
                    seen[j] = true;
                }
            }
        }
        false
    }
}
#[derive(Clone)]
pub struct Front {
    pub active: Vec<bool>,
    pub q: Vec<f64>,
    pub parent: Vec<usize>,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Event {
    pub tick: usize,
    pub site: usize,
    pub parent: usize,
    pub grain: u8,
}
pub struct Frame {
    pub front: Front,
    pub c: Vec<f64>,
    pub p: Vec<f64>,
}
pub struct History {
    pub events: Vec<Event>,
    pub state: Vec<u8>,
    pub absorbed: Vec<f64>,
    pub trapped: Vec<f64>,
    pub response: Vec<f64>,
    pub frames: Vec<Frame>,
    pub last_route: Option<usize>,
    pub seal: [Option<usize>; 2],
    pub contact: Option<usize>,
    pub balance: f64,
    pub right_mass: Vec<f64>,
    pub supply: f64,
}
impl History {
    pub fn cut(&self) -> Option<usize> {
        self.last_route
    }
    pub fn state_at(&self, w: &World, tick: usize) -> Vec<u8> {
        let mut state = w.initial.clone();
        for e in self.events.iter().take_while(|e| e.tick <= tick) {
            state[e.site] = e.grain;
        }
        state
    }
    pub fn forks(&self) -> (usize, usize) {
        let mut counts = vec![0; self.state.len()];
        for e in &self.events {
            counts[e.parent] += 1;
        }
        (
            self.events.iter().filter(|e| counts[e.site] == 0).count(),
            counts.iter().filter(|&&k| k > 1).count(),
        )
    }
}
impl World {
    pub fn initial_c(&self, i: usize) -> f64 {
        if self.right[i] {
            0.52
        } else {
            0.82
        }
    }
    pub fn initial_p(&self, i: usize) -> f64 {
        if self.right[i] {
            0.91
        } else {
            0.43
        }
    }
    /// Full reference. Every exposed site's microscopic law is evaluated once.
    pub fn full(&self, levels: u32) -> History {
        self.evolve(|i| crate::carpet::Carpet::new(self.case.seed, i, levels).exact())
    }
    pub fn evolve(&self, rate: impl Fn(usize) -> f64) -> History {
        let n = self.cells.len();
        let mut h = History {
            events: vec![],
            state: self.initial.clone(),
            absorbed: vec![0.; n],
            trapped: vec![0.; n],
            response: vec![0.; n],
            frames: vec![],
            seal: [None; 2],
            last_route: None,
            contact: None,
            balance: 0.,
            right_mass: vec![0.],
            supply: 0.,
        };
        let mut c: Vec<_> = (0..n).map(|i| self.initial_c(i)).collect();
        let mut p: Vec<_> = (0..n).map(|i| self.initial_p(i)).collect();
        let initial: f64 = (0..n)
            .filter(|&i| h.state[i] == FLUID)
            .map(|i| self.cells[i].volume * (c[i] + p[i]))
            .sum();
        let mut ps = self.solver(0.42);
        let mut cs = self.solver(1.);
        let mut rhs = vec![0.; n];
        let mut d = vec![0.; n];
        for t in 0..self.case.steps {
            let front = self.front(&h.state);
            for i in 0..n {
                let v = self.cells[i].volume;
                d[i] = v + v * self.case.release;
                rhs[i] = v * p[i];
            }
            ps.solve(&front.active, &d, &rhs, &mut p, 1e-12);
            for i in 0..n {
                let v = self.cells[i].volume;
                if front.q[i] > 0. && h.response[i] == 0. {
                    h.response[i] = rate(i);
                    assert!(h.response[i] > 0.);
                }
                d[i] = v + self.feed[i] + front.q[i] * h.response[i];
                rhs[i] = v * c[i] + self.feed[i] * self.case.bath(t) + v * self.case.release * p[i];
            }
            cs.solve(&front.active, &d, &rhs, &mut c, 1e-12);
            let mut stored = 0.;
            let mut in_b = 0.;
            for i in 0..n {
                if front.active[i] {
                    assert!(p[i] >= 0. && c[i] >= 0.);
                    h.supply += self.feed[i] * (self.case.bath(t) - c[i]);
                    let mobile = self.cells[i].volume * (p[i] + c[i]);
                    h.absorbed[i] += front.q[i] * h.response[i] * c[i];
                    if h.absorbed[i] >= self.capacity[i] {
                        let j = front.parent[i];
                        h.state[i] = h.state[j];
                        h.events.push(Event {
                            tick: t + 1,
                            site: i,
                            parent: j,
                            grain: h.state[j],
                        });
                        h.trapped[i] = mobile;
                    } else {
                        stored += mobile;
                    }
                }
                stored += h.absorbed[i] + h.trapped[i];
                if self.right[i] {
                    in_b += h.absorbed[i];
                }
            }
            h.right_mass.push(in_b);
            h.balance = h.balance.max((stored - initial - h.supply).abs() / initial);
            if h.contact.is_none()
                && self.adj.iter().enumerate().any(|(i, nn)| {
                    (1..WALL).contains(&h.state[i])
                        && nn.iter().any(|a| {
                            (1..WALL).contains(&h.state[a.j]) && h.state[a.j] != h.state[i]
                        })
                })
            {
                h.contact = Some(t + 1);
            }
            for k in 0..2 {
                if h.seal[k].is_none() && !self.connected(&h.state, Some(k)) {
                    h.seal[k] = Some(t + 1);
                }
            }
            if h.last_route.is_none()
                && h.seal.iter().all(Option::is_some)
                && !self.connected(&h.state, None)
            {
                h.last_route = Some(t + 1);
            }
            h.frames.push(Frame {
                front,
                c: c.clone(),
                p: p.clone(),
            });
        }
        assert_eq!(h.cut().is_none(), self.connected(&h.state, None));
        h
    }
}
