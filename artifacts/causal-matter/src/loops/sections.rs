//! Private codes for entire plane cuts, including all dependencies of each
//! touched site, sparse pumps, and pressure exploration. No physical tiling.
use super::{Cell, Clock, Coins, Field, Plan, Point, Site, Spec, Tape, World};
use crate::create::tape::{TestCoins, PRIME};
use std::io::{self, Read};

#[derive(Clone, Copy, Eq, PartialEq)]
pub(super) enum Layout {
    Point,
    Lines,
}

impl Spec {
    fn sectional(self, h: usize) -> (Plan, Layout) {
        self.validate();
        assert!((self.pulses..=self.hops).contains(&h));
        // Any dependency tube can be charged to its steepest normal.
        let k = self.reads * (self.dim * (2 * h + 1) + 1) + 2 * (2 * h + 1) + 2 * self.shell + 1;
        if k * self.dim >= self.n {
            // One unshared independent block per site.
            // Do not pad n to the next multiple of the halo width.
            let dense = Plan {
                paths: 1,
                birth: 0,
                descent: self.volume() * self.columns(h),
            };
            (dense, Layout::Lines)
        } else {
            (
                Plan {
                    paths: k,
                    birth: 0,
                    descent: self.dim * (self.volume() / self.n) * self.columns(h),
                },
                Layout::Lines,
            )
        }
    }
    pub fn plane_plan(self, h: usize) -> Plan {
        self.sectional(h).0
    }
}
impl Field {
    pub fn read_planes(s: Spec, mut source: impl Read) -> io::Result<Self> {
        let mut head = [0; 16];
        source.read_exact(&mut head)?;
        let clock = Clock::decode(s, u128::from_le_bytes(head));
        let (plan, layout) = s.sectional(clock.total);
        Ok(Self {
            spec: s,
            clock,
            tape: Tape::read(plan, source)?,
            layout,
        })
    }
    pub fn stress_planes(s: Spec, key: u64) -> Self {
        let mut g = TestCoins(key);
        let clock = Clock::decode(s, g.word() as u128 | (g.word() as u128) << 64);
        let (plan, layout) = s.sectional(clock.total);
        Self {
            spec: s,
            clock,
            tape: Tape::stress(plan, g.word()),
            layout,
        }
    }
    pub(super) fn section_site(&self, x: Point) -> Site {
        let s = self.spec;
        let h = self.clock.total;
        let c = s.columns(h);
        if self.tape.plan().paths == 1 {
            let i = x[0] + s.n * (x[1] + s.n * x[2]);
            let mut rng = self.tape.at(1, c * i);
            return Site::draw(s, h, |k| rng.bits(k).unwrap());
        }
        let mut pool = [0u64; 15];
        for j in 0..s.dim {
            let line = (0..s.dim)
                .rev()
                .filter(|&a| a != j)
                .fold(j, |i, a| i * s.n + x[a]);
            let mut stream = self.tape.at(x[j] as u64 + 1, c * line);
            for row in pool[..3 * c].chunks_exact_mut(3) {
                for (sum, v) in row.iter_mut().zip(stream.trial().unwrap()) {
                    *sum += v;
                    if *sum >= PRIME {
                        *sum -= PRIME;
                    }
                }
            }
        }
        let (mut buffer, mut left, mut pos) = (0u128, 0u32, 0);
        Site::draw(s, h, |k| {
            if left < k {
                buffer = (buffer << 60) | ((pool[pos] & ((1 << 60) - 1)) as u128);
                pos += 1;
                left += 60;
            }
            left -= k;
            (buffer >> left) as u64 & ((1u64 << k) - 1)
        })
    }
}

/// All closed cells touched by 2 normal . x = offset, using integer cell
/// centers. Include both cells when a plane lies exactly along their face.
#[derive(Clone, Copy, Debug)]
pub struct Plane {
    pub normal: [i32; 3],
    pub offset: i64,
}
impl Plane {
    pub fn points(self, s: Spec) -> Vec<Point> {
        s.validate();
        assert!(s.dim == 3 || self.normal[2] == 0);
        let mut a = self.normal.map(i128::from);
        let axis = (0..s.dim).max_by_key(|&j| a[j].abs()).unwrap();
        let r = a.iter().map(|x| x.abs()).sum::<i128>();
        assert!(r > 0);
        let mut beta = i128::from(self.offset);
        if a[axis] < 0 {
            a = a.map(|x| -x);
            beta = -beta;
        }
        let mut out = vec![];
        for line in 0..s.volume() / s.n {
            let mut y = line;
            let mut x = [0; 3];
            let mut b = beta;
            for j in 0..s.dim {
                if j != axis {
                    x[j] = y % s.n;
                    y /= s.n;
                    b -= 2 * a[j] * x[j] as i128;
                }
            }
            let lower = (-(r - b).div_euclid(2 * a[axis])).max(0);
            let upper = (b + r).div_euclid(2 * a[axis]).min(s.n as i128 - 1);
            for u in lower..=upper {
                x[axis] = u as usize;
                out.push(x);
            }
        }
        out
    }
}
impl World {
    pub fn plane(&self, p: Plane, t: usize) -> Vec<(Point, Cell)> {
        p.points(self.field().spec())
            .into_iter()
            .map(|x| (x, self.point(x, t)))
            .collect()
    }
}
