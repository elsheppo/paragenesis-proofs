//! Compare adaptive geological reads against a separate labeled simulator.
//! The reference does not call the count sampler, layer kinetics, tree
//! inverse, reservoir code, or rank descent of the tested implementation.
use causal_matter::create::{tape::Tape, Block, Geometry, Spec, World};
use rayon::prelude::*;

struct Rng(u64, u64);
impl Rng {
    fn new(seed: u64) -> Self {
        let mut z = Self(seed ^ 0x1248_eda4_ac7e_9a2d, 0x83d9_17a9_cc71_593e);
        for _ in 0..16 {
            z.word();
        }
        z
    }
    fn word(&mut self) -> u64 {
        let (x, y) = (self.0, self.1);
        let out = x.wrapping_add(y).rotate_left(17).wrapping_add(x);
        let v = x ^ y;
        self.0 = x.rotate_left(49) ^ v ^ (v << 21);
        self.1 = v.rotate_left(28);
        out
    }
    fn index(&mut self, n: u64) -> u64 {
        assert!(n > 0);
        loop {
            let p = self.word() as u128 * n as u128;
            if p as u64 >= n.wrapping_neg() % n {
                return (p >> 64) as u64;
            }
        }
    }
    fn success(&mut self, n: u64, a: u64, q: u64) -> u64 {
        (0..n).filter(|_| self.index(q) < a).count() as u64
    }
}
#[derive(Clone, Copy, Default)]
struct History {
    a: u64,
    b: u64,
    down: u64,
    up: u64,
    plugs: u64,
    trapped: u64,
    mobile: u64,
    live: u64,
    left: i64,
    right: i64,
    paired: u64,
}
#[derive(Clone, Copy, Default)]
struct Label {
    left: u64,
    right: u64,
    feed: u64,
    close: bool,
    out: u64,
}
struct Full {
    start: Vec<u64>,
    levels: Vec<Vec<Label>>,
    hist: Vec<History>,
    pulses: usize,
}
impl Full {
    fn generate(s: Spec, seed: u64, mirror: bool) -> Self {
        let mut r = Rng::new(seed);
        let m = s.sites;
        let start: Vec<_> = (0..m).map(|_| 1 + (r.word() >> 63)).collect();
        Self::evolve(s, r, start, mirror)
    }
    fn evolve(s: Spec, mut r: Rng, start: Vec<u64>, mirror: bool) -> Self {
        let m = s.sites;
        let mobile = start.iter().sum::<u64>();
        let mut cur = start.clone();
        let mut levels = vec![];
        let mut h = History {
            mobile,
            a: 3 * m - mobile,
            live: m,
            ..Default::default()
        };
        let mut hist = vec![h];
        for i in 0..s.steps() + s.after {
            if i < s.steps() {
                let step = if i < s.pulses { 1 } else { 2 };
                let mut row: Vec<_> = cur
                    .chunks_exact(step)
                    .map(|v| Label {
                        left: v[0],
                        right: *v.get(1).unwrap_or(&0),
                        ..Default::default()
                    })
                    .collect();
                let mut active: Vec<_> = row
                    .iter()
                    .enumerate()
                    .filter_map(|(j, v)| (v.left + v.right > 0).then_some(j))
                    .collect();
                let d = active.len() as u64;
                let grant = if d > 0 {
                    r.success(h.a, d, d + 2 * h.a).min(d)
                } else {
                    0
                };
                let rich = h.b * 4 >= d;
                for _ in 0..grant {
                    let at = r.index(active.len() as u64) as usize;
                    row[active.swap_remove(at)].feed = 1;
                }
                h.a -= grant;
                h.live = 0;
                h.mobile = 0;
                cur.clear();
                for e in &mut row {
                    let load = e.left + e.right;
                    if load != 0 {
                        let solo = if mirror { e.right == 0 } else { e.left == 0 };
                        let factor = if step == 2 && (solo || e.left * e.right != 0) {
                            1
                        } else {
                            0
                        };
                        let rate = load + 5 + 2 * e.feed + u64::from(rich) + factor;
                        e.close = r.word() >> 60 < rate;
                        if e.close {
                            h.plugs += 1;
                            h.trapped += load - 1 + e.feed;
                        } else {
                            h.live += 1;
                            h.b += load - 1;
                            e.out = e.feed + 1;
                            h.mobile += e.out;
                        }
                        if step == 2 {
                            if e.left == 0 {
                                h.right += i64::from(e.close);
                            } else if e.right == 0 {
                                h.left += i64::from(e.close);
                            } else {
                                h.paired += 1;
                            }
                        }
                    }
                    cur.push(e.out);
                }
                levels.push(row);
            } else {
                let precip = r.success(h.a, 1, 4);
                h.a -= precip;
                h.up += precip;
            }
            let precip = r.success(h.b, 1, 2);
            h.b -= precip;
            h.down += precip;
            assert_eq!(
                h.a + h.b + h.down + h.up + h.mobile + h.plugs + h.trapped,
                3 * m
            );
            hist.push(h);
        }
        Self {
            start,
            levels,
            hist,
            pulses: s.pulses,
        }
    }
}
#[derive(Clone)]
struct Sample {
    id: usize,
    wet: u64,
    path: Vec<Label>,
}
#[derive(Default)]
struct Patch {
    wet: u64,
    trapped: u64,
    closed: u64,
    rich: u64,
    feed: u64,
}
trait Scan {
    fn global(&self) -> Vec<History>;
    fn leaf(&self, j: usize) -> Sample;
    fn select(&self, t: usize, k: u64) -> Sample;
    fn cut(&self, high: bool) -> Patch;
}
impl Scan for Full {
    fn global(&self) -> Vec<History> {
        self.hist.clone()
    }
    fn leaf(&self, j: usize) -> Sample {
        Sample {
            id: j,
            wet: self.start[j] - 1,
            path: self
                .levels
                .iter()
                .enumerate()
                .map(|(i, row)| row[j >> (i + 1).saturating_sub(self.pulses)])
                .collect(),
        }
    }
    fn select(&self, t: usize, k: u64) -> Sample {
        if t == 0 {
            return self.leaf(k as usize);
        }
        let row = &self.levels[t - 1];
        let id = row
            .iter()
            .enumerate()
            .filter(|(_, v)| v.out != 0)
            .nth(k as usize)
            .unwrap()
            .0;
        let mut j = id;
        for l in (self.pulses..t).rev() {
            j = j * 2 + usize::from(self.levels[l][j].left == 0);
        }
        self.leaf(j)
    }
    fn cut(&self, high: bool) -> Patch {
        let mut p = Patch::default();
        let a = self.start.len() / 2;
        for (j, &v) in self.start.iter().enumerate() {
            if (j >= a) == high {
                p.wet += v - 1;
            }
        }
        for row in &self.levels {
            for (j, v) in row.iter().enumerate() {
                // Root junction belongs to the lower center of its box.
                if (row.len() > 1 && j >= row.len() / 2) != high {
                    continue;
                }
                p.feed += v.feed;
                if v.close {
                    p.trapped += v.left + v.right + v.feed - 1;
                    p.closed += 1;
                }
                p.rich += u64::from(v.out == 2);
            }
        }
        p
    }
}
fn axes(s: Spec) -> usize {
    match s.geometry {
        Geometry::Parallel => 1,
        Geometry::Spatial { axes } => axes,
    }
}
fn xyz(s: Spec, j: usize) -> [u64; 3] {
    if axes(s) == 1 {
        return [j as u64, 0, 0];
    }
    let mut p = [0; 3];
    for i in 0..s.levels() {
        let q = &mut p[i % axes(s)];
        *q = (*q << 1) + ((j >> (s.levels() - 1 - i)) & 1) as u64;
    }
    p
}
fn id(s: Spec, x: [u64; 3]) -> usize {
    if axes(s) == 1 {
        return x[0] as usize;
    }
    let mut n = 0;
    for j in 0..s.levels() {
        let k = s.levels() - 1 - j;
        n = 2 * n + ((x[j % axes(s)] >> (k / axes(s))) & 1) as usize;
    }
    n
}
fn read_sample(s: Spec, p: causal_matter::create::Location) -> Sample {
    assert!(!p.cost.capped);
    Sample {
        id: id(s, p.xyz),
        wet: p.initial as u64 - 1,
        path: p
            .path
            .iter()
            .map(|(_, e)| Label {
                left: e.left as u64,
                right: e.right as u64,
                feed: e.grant as u64,
                close: e.plug,
                out: e.output() as u64,
            })
            .collect(),
    }
}
impl Scan for World {
    fn global(&self) -> Vec<History> {
        let mut left = 0;
        let mut right = 0;
        let mut paired = 0;
        self.history()
            .iter()
            .enumerate()
            .map(|(t, h)| {
                if t > self.spec().pulses && t <= self.spec().steps() {
                    for (e, n) in self.global().layers[t - 1].events() {
                        if e.left * e.right != 0 {
                            paired += n;
                        } else if e.plug {
                            if e.left == 0 {
                                right += n as i64;
                            } else {
                                left += n as i64;
                            }
                        }
                    }
                }
                History {
                    a: h.a,
                    b: h.b,
                    down: h.b_solid,
                    up: h.a_solid,
                    plugs: h.plugs,
                    trapped: h.trapped,
                    mobile: h.mobile,
                    live: h.open,
                    paired,
                    left,
                    right,
                }
            })
            .collect()
    }
    fn leaf(&self, j: usize) -> Sample {
        read_sample(self.spec(), self.point(xyz(self.spec(), j)))
    }
    fn select(&self, t: usize, k: u64) -> Sample {
        read_sample(self.spec(), self.select(t, k).unwrap())
    }
    fn cut(&self, high: bool) -> Patch {
        let b: Block = self.dimensions().halves(0)[high as usize];
        let c = self.cut(b);
        assert!(c.cost.paths == 1 && !c.cost.capped);
        let v = c.balance(self.spec().steps());
        Patch {
            wet: c.initial[2],
            feed: v.granted,
            trapped: v.trapped,
            closed: v.solid,
            rich: c.owned.iter().map(|layer| layer.receipt().outlets[2]).sum(),
        }
    }
}

const FEATURES: [&str; 32] = [
    "wet_majority",
    "feedback_flip",
    "last_live_late",
    "orient",
    "twin",
    "byproduct",
    "terminal_A",
    "plug_parity",
    "post_B",
    "late_trap",
    "chosen_right",
    "chosen_wet",
    "chosen_fed",
    "chosen_long",
    "first_alive",
    "neighbor_wet",
    "neighbor_closed",
    "negative_assoc",
    "paired_feed",
    "sibling_wet_agree",
    "latest_left",
    "patch_wet",
    "patch_traps",
    "patch_fed",
    "patch_history",
    "follow_wet",
    "follow_closed",
    "follow_fed",
    "follow_agree",
    "burden_parity",
    "split_majority",
    "distal",
];
const LEARN: [&str; 8] = [
    "global",
    "series",
    "survivor",
    "neighbor",
    "spatial",
    "early_late",
    "salted",
    "all",
];
#[derive(Clone, Copy)]
struct Attack {
    bits: [bool; 32],
    groups: [usize; 8],
}
fn read(s: Spec, v: &impl Scan) -> Attack {
    let h = v.global();
    let m = s.sites;
    let t = (0..=s.steps()).rev().find(|&t| h[t].live != 0).unwrap();
    let hot = h[t];
    let end = h[s.steps()];
    let post = h.last().copied().unwrap();
    let x = v.select(t, (post.down + hot.trapped) % hot.live);
    assert!(x.path.iter().take(t).all(|e| e.out != 0));
    let near = (x.id ^ 1) % m as usize;
    let y = v.leaf(near);
    let u = x.path[0];
    let z = y.path[0];
    let high = (x.id >= m as usize / 2) ^ z.close;
    let a = v.cut(high);
    let half = if high { m.div_ceil(2) } else { m / 2 };
    let i = (a.trapped * 7 + a.wet * 3 + post.up + u.feed) % half + if high { m / 2 } else { 0 };
    let b = v.leaf(i as usize);
    let g = b.path[((a.feed + b.wet) as usize) % s.pulses];
    let j = x.path[t.saturating_sub(1)];
    let early = h[1];
    let bits = [
        h[0].mobile * 2 >= 3 * m,
        4 * early.b >= early.live,
        t >= s.pulses + s.joins() / 2,
        end.right > end.left,
        end.paired * 8 >= m,
        post.down * 3 > m,
        post.a & 1 == 1,
        end.plugs & 1 == 1,
        post.down > end.down,
        end.trapped > early.trapped,
        x.id & 1 == 1,
        x.wet == 1,
        u.feed == 1,
        !x.path[s.pulses - 1].close,
        !u.close,
        y.wet == 1,
        z.close,
        u.close != z.close,
        u.feed != z.feed,
        x.wet == y.wet,
        j.left != 0,
        a.wet * 2 >= half,
        a.trapped * 2 >= end.trapped,
        a.feed * 2 >= h[0].a - end.a,
        a.rich * 2 >= half,
        b.wet == 1,
        g.close,
        g.feed == 1,
        b.wet == x.wet,
        (a.closed + a.trapped + post.down) & 1 == 1,
        high == (a.wet * 2 >= half),
        i.abs_diff(x.id as u64) > m / 2,
    ];
    let pack = |start: usize| {
        bits[start..start + 8]
            .iter()
            .fold(0usize, |k, &c| 2 * k + usize::from(c))
    };
    let groups = [
        pack(0),
        pack(4),
        pack(9),
        pack(14),
        pack(20),
        pack(24),
        ((hot.a * 17 + post.down + x.id as u64 * 5 + a.wet + b.wet) % 256) as usize,
        pack(0) ^ pack(8) ^ pack(16) ^ pack(24),
    ];
    Attack { bits, groups }
}
fn triple(s: Spec, k: usize, os: bool) -> [Attack; 3] {
    let salt = (s.sites << 32) + k as u64;
    let mut r = Rng::new(salt);
    let reference = read(s, &Full::generate(s, r.word(), false));
    let mirror = read(s, &Full::generate(s, r.word(), true));
    let p = s.packed_plan(4);
    let tape = if os {
        Tape::read(p, std::fs::File::open("/dev/urandom").unwrap()).unwrap()
    } else {
        Tape::stress(p, r.word())
    };
    let world = World::create(s, tape.with_packing());
    assert!(!world.capped);
    let lazy = read(s, &world);
    [reference, lazy, mirror]
}
fn main() {
    let opt = std::env::args().nth(1).unwrap_or_default();
    if opt == "--composed" {
        composed();
        return;
    }
    if opt == "--planes" {
        planes();
        return;
    }
    let os = opt == "--os";
    let (dev, n) = match opt.as_str() {
        "--quick" => (128, 512),
        "--os" => (256, 1024),
        "" => (8192, 32768),
        _ => panic!(),
    };
    let mut false_hits = 0;
    let mut power = 0;
    let gap = (204800f64.ln() / n as f64).sqrt();
    println!("m\taxes\tpulses\ttrain\ttest\tarm\tstat\tfull_count\tarm_count\tabs_diff\treject");
    for (sites, d, pulses) in [
        (15, 1, 5),
        (64, 2, 1),
        (256, 3, 1),
        (1024, 1, 11),
        (4096, 3, 1),
    ] {
        if os && sites != 64 {
            continue;
        }
        let s = Spec {
            sites,
            geometry: if d == 1 {
                Geometry::Parallel
            } else {
                Geometry::Spatial { axes: d }
            },
            pulses,
            after: 3,
        };
        let data: Vec<_> = (0..dev + n)
            .into_par_iter()
            .map(|i| triple(s, i, os))
            .collect();
        for (arm, name) in [(1, "packed"), (2, "mirror")] {
            let mut hist = [[0i32; 256]; 8];
            for item in &data[..dev] {
                for (j, row) in hist.iter_mut().enumerate() {
                    row[item[0].groups[j]] -= 1;
                    row[item[arm].groups[j]] += 1;
                }
            }
            let mut mx = 0;
            for (j, stat) in FEATURES.iter().chain(LEARN.iter()).enumerate() {
                let count = |a: usize| {
                    data[dev..]
                        .iter()
                        .filter(|item| {
                            if j < 32 {
                                item[a].bits[j]
                            } else {
                                hist[j - 32][item[a].groups[j - 32]] > 0
                            }
                        })
                        .count()
                };
                let (x, y) = (count(0), count(arm));
                let diff = x.abs_diff(y);
                mx = mx.max(diff);
                let fail = diff as f64 > n as f64 * gap;
                if fail {
                    if arm == 1 {
                        false_hits += 1;
                    } else {
                        power += 1;
                    }
                }
                println!(
                    "{sites}\t{d}\t{pulses}\t{dev}\t{n}\t{name}\t{stat}\t{x}\t{y}\t{diff}\t{fail}"
                );
            }
            eprintln!(
                "m={sites} law={name} max gap={mx}/{n} limit={:.2}",
                n as f64 * gap
            );
        }
    }
    assert_eq!(false_hits, 0);
    if opt.is_empty() {
        assert!(power > 0);
    }
}

// A separate attack on whole-plane budgets and the local rank coder.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Pixel {
    id: usize,
    wet: bool,
    feed: bool,
    alive: bool,
    trapped: u64,
    first_join: bool,
    last: bool,
}
fn pixel(p: Sample) -> Pixel {
    let u = p.path[0];
    Pixel {
        id: p.id,
        wet: p.wet != 0,
        feed: u.feed != 0,
        alive: u.out != 0,
        trapped: if u.close { u.left - 1 + u.feed } else { 0 },
        first_join: p.path[1].out != 0,
        last: p.path.last().unwrap().out != 0,
    }
}
fn intersect(
    s: Spec,
    h: History,
    mut line: impl FnMut([i64; 3], i128) -> Vec<Pixel>,
) -> Vec<Pixel> {
    let d = axes(s);
    let slope = 1 - 2 * (h.down % 2) as i64;
    let mut c = [(h.plugs % 9) as i128 + 10, 15, 16];
    if d == 2 {
        c = [(h.plugs % 17) as i128 + 24, 31, 0];
    }
    let n = [1, slope, i64::from(d == 3)];
    let v = (0..3).map(|i| c[i] * n[i] as i128).sum();
    let mut r = line(n, v);
    assert!(r.len() >= 16);
    if d == 2 {
        let q = r[r.iter().filter(|x| x.alive).count() % r.len()];
        let [x, y, _] = xyz(s, q.id);
        let other = [1, -slope, 0];
        let rr = line(other, x as i128 - y as i128 * slope as i128);
        assert_eq!(rr.iter().find(|v| v.id == q.id), Some(&q));
        r.extend(rr);
    }
    r
}
const PLANE_TESTS: [&str; 13] = [
    "wet",
    "feed",
    "majority_alive",
    "lag_wet",
    "lag_feed",
    "lag_alive",
    "last",
    "trapped",
    "joint",
    "center",
    "cluster",
    "patch",
    "parity",
];
fn score(r: &[Pixel]) -> [u64; 13] {
    let n = r.len();
    let count = |f: fn(&Pixel) -> bool| r.iter().filter(|&p| f(p)).count();
    let equal = |f: fn(&Pixel) -> bool| r.windows(2).filter(|x| f(&x[0]) == f(&x[1])).count();
    [
        2 * count(|x| x.wet) > n,
        3 * count(|x| x.feed) > n,
        2 * count(|x| x.alive) > n,
        2 * equal(|x| x.wet) > n,
        2 * equal(|x| x.feed) > n,
        2 * equal(|x| x.alive) > n,
        r[0].last,
        2 * r.iter().map(|x| x.trapped).sum::<u64>() > n as u64,
        4 * count(|x| x.feed && x.alive) > n,
        r[n / 2].wet != r[0].alive,
        2 * count(|x| x.first_join) > n,
        r.iter().take(8).filter(|x| x.alive).count() > 4,
        count(|x| x.alive) % 2 == 1,
    ]
    .map(u64::from)
}
fn planes() {
    use causal_matter::create::Sections;
    const N: usize = 4096;
    let bound = (N as f64 * 204800f64.ln()).sqrt();
    println!("m\taxes\trequests\ttest\tmode\tstat\tfull_count\tarm_count\tdiff\treject");
    let mut errors = [0, 0];
    for (d, m, b) in [(2, 4096, 2), (3, 32768, 1)] {
        let s = Spec {
            sites: m,
            geometry: Geometry::Spatial { axes: d },
            pulses: 1,
            after: 3,
        };
        let plan = Sections::new(s, b);
        assert!(plan.coded_levels() > 0);
        let points: Vec<_> = (0..m).map(|j| xyz(s, j as usize)).collect();
        let data: Vec<_> = (90000..90000 + N)
            .into_par_iter()
            .map(|trial| {
                let mut g = Rng::new((m << 32) + trial as u64);
                let f = Full::generate(s, g.word(), false);
                let mut direct = intersect(s, f.hist[1], |normal, at| {
                    points
                        .iter()
                        .enumerate()
                        .filter(|(_, p)| {
                            (0..3)
                                .map(|j| normal[j] as i128 * p[j] as i128)
                                .sum::<i128>()
                                == at
                        })
                        .map(|(i, _)| pixel(f.leaf(i)))
                        .collect()
                });
                let w = World::create(s, plan.stress(g.word()));
                let lazy = intersect(s, Scan::global(&w)[1], |normal, at| {
                    let mut read = vec![];
                    let cost = w.plane(normal, at, |pos, z, path| {
                        read.push(pixel(Sample {
                            id: id(s, pos),
                            wet: z as u64 - 1,
                            path: path
                                .iter()
                                .map(|(_, e)| Label {
                                    left: e.left as u64,
                                    right: e.right as u64,
                                    feed: e.grant as u64,
                                    close: e.plug,
                                    out: e.output() as u64,
                                })
                                .collect(),
                        }));
                    });
                    assert!(!cost.capped && !w.capped);
                    assert!(read.windows(2).all(|p| p[0].id < p[1].id));
                    read
                });
                let reference = score(&direct);
                for pair in direct.chunks_exact_mut(2) {
                    pair[1] = pair[0];
                }
                [reference, score(&lazy), score(&direct)]
            })
            .collect();
        for (arm, name) in [(1, "sections"), (2, "stale")] {
            let mut max = 0;
            for (i, x) in PLANE_TESTS.iter().enumerate() {
                let count = |j: usize| data.iter().map(|v| v[j][i]).sum::<u64>();
                let (a, v) = (count(0), count(arm));
                let diff = a.abs_diff(v);
                max = max.max(diff);
                let reject = diff as f64 > bound;
                errors[arm - 1] += usize::from(reject);
                println!("{m}\t{d}\t{b}\t{N}\t{name}\t{x}\t{a}\t{v}\t{diff}\t{reject}");
            }
            eprintln!("m={m} mode={name} max={max}/{N} limit={bound:.2}");
        }
    }
    assert!(errors[0] == 0 && errors[1] > 0);
}

const JOINT: [&str; 24] = [
    "wet_extreme",
    "late_time",
    "tag_late",
    "tag_sibling",
    "tag_early",
    "tag_steered",
    "matched",
    "early_match",
    "wet_mark",
    "late_grant",
    "sibling_close",
    "left_alive",
    "port_left",
    "late_wet_side",
    "wet_section",
    "late_stratum",
    "upstream_tail",
    "discharge",
    "trap",
    "wet_past",
    "neighborhood",
    "tags_post",
    "macromicro",
    "joint_parity",
];
fn investigate(v: &impl Scan, mark: impl Fn(usize) -> bool) -> [u64; 24] {
    let h = v.global();
    let final_ = *h.last().unwrap();
    let late = h.iter().rposition(|r| r.live != 0).unwrap().min(15);
    let p = v.select(late, (final_.up + 3 * final_.down) % h[late].live);
    let a = mark(p.id);
    let neighbor = v.leaf(p.id ^ 1);
    let b = mark(neighbor.id);
    let k = late.saturating_sub(1 + 2 * usize::from(a) + usize::from(b));
    let y = v.select(k, (p.id as u64 + h[late].mobile) % h[k].live);
    let c = mark(y.id);
    let side = (y.id >= 8192) ^ a ^ neighbor.path[0].close;
    let half = v.cut(side);
    let d = mark(((half.trapped + half.wet + final_.down) % 16384) as usize);
    let p0 = p.path[0];
    let wet = h[0].mobile - 16384;
    [
        wet.abs_diff(8192) > 384,
        late >= 11,
        a,
        b,
        c,
        d,
        a == b,
        c == d,
        (wet > 8192) == a,
        p0.feed != 0,
        neighbor.path[0].close,
        p.path[late.saturating_sub(1)].left != 0,
        y.id < 8192,
        p.wet != 0,
        half.wet * 2 >= wet,
        final_.down > h[late].down,
        final_.up.abs_diff(9300) > 500,
        final_.down >= 6800,
        final_.trapped >= 14900,
        (wet > 8192) == (half.wet > 4096),
        (neighbor.wet == y.wet) ^ a,
        (a ^ b ^ c ^ d) == (final_.up & 1 != 0),
        (final_.down > 6800) == (p.id & 1 != 0),
        (half.closed + final_.up + y.wet + p0.feed + u64::from(d)) & 1 != 0,
    ]
    .map(u64::from)
}
fn coupled_case(i: usize, d: u32, t: u32, num: u64) -> [[u64; 24]; 4] {
    use causal_matter::create::{catalyst::Preparation, Sections};
    let s = Spec {
        sites: 16384,
        pulses: 1,
        geometry: Geometry::Spatial { axes: 3 },
        after: 4,
    };
    let a = Preparation {
        spec: s,
        dilution: d,
        turns: t,
    };
    let mut g = Rng::new((i as u64) ^ ((t as u64) << 33) ^ ((d as u64) << 43) ^ (num << 52));
    let mut full = |mean| {
        let mut r = Rng::new(g.word());
        let x: Vec<_> = (0..s.sites).map(|_| r.index(8) < num).collect();
        let mut p = if mean {
            num as f64 / 8.
        } else {
            x.iter().filter(|&&x| x).count() as f64 / s.sites as f64
        };
        for _ in 0..t {
            p = p * p * (3. - 2. * p);
        }
        let q = 0.5 + (p - 0.5) / (1u64 << d) as f64;
        let start = (0..s.sites)
            .map(|_| 1 + u64::from((r.word() as f64) < q * 18446744073709551616.))
            .collect();
        let v = Full::evolve(s, r, start, false);
        investigate(&v, |i| x[i])
    };
    let reference = full(false);
    let control = full(true);
    let mut generated = |known| {
        let ma = Tape::stress(a.mark_plan(4), g.word()).with_packing();
        let se = Sections::new(s, 4);
        assert!(a.sections_tv(&se, 4) < 1e-6);
        let tr = se.stress(g.word());
        let w = if known {
            a.rate(num, 8, ma, tr)
        } else {
            a.form(4, || g.index(8) < num, ma, tr)
        };
        assert!(!w.world.capped);
        investigate(&w.world, |i| {
            let (x, cap) = w.mark_checked(i as u64);
            assert!(!cap);
            x
        })
    };
    [reference, generated(false), generated(true), control]
}
fn composed() {
    const N: usize = 4096;
    let limit = (204800f64.ln() * N as f64).sqrt();
    println!(
        "m\tdilution\tturns\tp_eighths\ttest\tmode\tstat\tfull_count\tarm_count\tdiff\treject"
    );
    let mut errors = [0; 3];
    for (d, t, num) in [(7, 0, 4), (7, 2, 4), (3, 12, 4), (7, 2, 3)] {
        let data: Vec<_> = (180000..180000 + N)
            .into_par_iter()
            .map(|i| coupled_case(i, d, t, num))
            .collect();
        for (arm, name) in [(1, "contacts"), (2, "known"), (3, "mean")] {
            let mut max = 0;
            for (j, stat) in JOINT.iter().enumerate() {
                let total = |a: usize| data.iter().map(|r| r[a][j]).sum::<u64>();
                let (x, y) = (total(0), total(arm));
                let diff = x.abs_diff(y);
                let fail = diff as f64 > limit;
                max = max.max(diff);
                errors[arm - 1] += usize::from(fail);
                println!("16384\t{d}\t{t}\t{num}\t{N}\t{name}\t{stat}\t{x}\t{y}\t{diff}\t{fail}");
            }
            eprintln!("d={d} t={t} p={num}/8 mode={name} max={max} limit={limit:.2}");
        }
    }
    assert!(errors[0] == 0 && errors[1] == 0 && errors[2] > 0);
}
