//! Certified angular integral in SHAPE.md. Nonnegative intervals throughout.
//! Basic IEEE operations with correctly rounded sqrt. No system transcendentals.
use rayon::prelude::*;

#[derive(Clone, Copy, Debug)]
struct I {
    lo: f64,
    hi: f64,
}
fn p(a: f64) -> I {
    assert!(a.is_finite() && a >= 0.);
    I { lo: a, hi: a }
}
fn enclose(a: f64, b: f64) -> I {
    I {
        lo: a.next_down().max(0.),
        hi: b.next_up(),
    }
}
impl I {
    fn add(self, y: Self) -> Self {
        enclose(self.lo + y.lo, self.hi + y.hi)
    }
    fn mul(self, y: Self) -> Self {
        enclose(self.lo * y.lo, self.hi * y.hi)
    }
    fn div(self, y: Self) -> Self {
        assert!(y.lo > 0.);
        enclose(self.lo / y.hi, self.hi / y.lo)
    }
    fn sqrt(self) -> Self {
        enclose(self.lo.sqrt(), self.hi.sqrt())
    }
    fn square(self) -> Self {
        self.mul(self)
    }
    fn cube(self) -> Self {
        self.square().mul(self)
    }
    fn cosh_asinh(self) -> Self {
        p(1.).add(self.square()).sqrt()
    }
    fn atanh(self) -> Self {
        let x = self.square();
        assert!(x.hi <= 0.25);
        let mut z = self;
        let mut sum = p(0.);
        for k in 0..30 {
            sum = sum.add(z.div(p((2 * k + 1) as f64)));
            z = z.mul(x);
        }
        // Remainder <= z^61 / (1-z^2) <= 2 z^61.
        sum.add(I {
            lo: 0.,
            hi: 2. * z.hi,
        })
    }
    fn asinh(mut self) -> Self {
        // Twice halve the argument in hyperbolic angle space.
        for _ in 0..2 {
            self = self.div(p(2.).mul(p(1.).add(self.cosh_asinh())).sqrt());
        }
        p(8.).mul(self.div(p(1.).add(self.cosh_asinh())).atanh())
    }
}

fn support(rhs: I, u: f64, v: f64) -> [I; 3] {
    let sum = |a: f64| {
        p(a).cosh_asinh()
            .add(p(u).mul(p(a)).cosh_asinh())
            .add(p(v).mul(p(a)).cosh_asinh())
    };
    let (mut lo, mut hi) = (0., if rhs.hi > 10. { 16. } else { 12. });
    assert!(sum(lo).hi < rhs.lo && sum(hi).lo > rhs.hi);
    for _ in 0..46 {
        let mid = (lo + hi) / 2.;
        let fm = sum(mid);
        if fm.lo > rhs.hi {
            hi = mid;
        } else if fm.hi < rhs.lo {
            lo = mid;
        } else {
            // Inconclusive comparison. Retain both proven endpoints.
            break;
        }
    }
    let a = I { lo, hi };
    [a.asinh(), a.mul(p(u)).asinh(), a.mul(p(v)).asinh()]
}

fn dot(q: [I; 3], u: f64, v: f64) -> I {
    q[0].add(q[1].mul(p(u))).add(q[2].mul(p(v)))
}

fn integral(num: f64, den: f64, n: usize) -> I {
    assert!(n.is_power_of_two() && n <= 4096);
    let rhs = p(4.).mul(p(num).div(p(den))).add(p(3.));
    let h = 1. / n as f64;
    let grid = |i: usize| i as f64 * h;
    let phi: Vec<I> = (0..(n + 1).pow(2))
        .into_par_iter()
        .map(|i| {
            let (u, v) = (grid(i / (n + 1)), grid(i % (n + 1)));
            dot(support(rhs, u, v), u, v)
        })
        .collect();
    // Average phi <= mean of its vertex values by convexity. Jensen
    // for f(t)=1/t^3 then gives a LOWER bound on the average f(phi).
    // For the upper bound use a single supporting plane at the center.
    // f(plane) is convex and dominates f(phi) everywhere on that square.
    let rows: Vec<I> = (0..n)
        .into_par_iter()
        .map(|i| {
            let mut total = p(0.);
            for j in 0..n {
                let q = support(rhs, grid(i) + h / 2., grid(j) + h / 2.);
                let mut mean = p(0.);
                let mut upper = p(0.);
                for x in i..=i + 1 {
                    for y in j..=j + 1 {
                        mean = mean.add(phi[x * (n + 1) + y]);
                        upper = upper.add(p(1.).div(dot(q, grid(x), grid(y)).cube()));
                    }
                }
                let lower = p(1.).div(mean.mul(p(0.25)).cube());
                let cell = I {
                    lo: lower.lo,
                    hi: upper.mul(p(0.25)).hi,
                };
                assert!(cell.lo > 0. && cell.lo <= cell.hi);
                total = total.add(cell);
            }
            total
        })
        .collect();
    let ln2 = p(2.).mul(p(1.).div(p(3.)).atanh());
    rows.into_iter()
        .fold(p(0.), I::add)
        .mul(p(h * h / 2.))
        .mul(ln2.cube())
}

fn main() {
    let options = if std::env::args().nth(1).as_deref() == Some("--exchange") {
        println!("height\tmesh\tlower\tupper\twidth");
        vec![("1", 8., 3.), ("1/2", 24., 7.)]
    } else {
        println!("r\tmesh\tlower\tupper\twidth");
        vec![("1", 13., 8.), ("3/5", 55., 34.)]
    };
    for (r, a, b) in options {
        for n in [16, 64, 256, 512] {
            let y = integral(a, b, n);
            println!(
                "{r}\t{n}\t{:.17e}\t{:.17e}\t{:.6e}",
                y.lo,
                y.hi,
                y.hi - y.lo
            );
        }
    }
}

#[test]
fn enclosures_and_refinement() {
    for i in 0..=1200 {
        let x = i as f64 / 100.;
        let y = p(x).asinh();
        assert!(y.lo <= x.asinh() && x.asinh() <= y.hi);
    }
    for (a, b) in [(13., 8.), (55., 34.), (8., 3.), (24., 7.)] {
        let coarse = integral(a, b, 8);
        let fine = integral(a, b, 64);
        assert!(coarse.lo < fine.lo && fine.hi < coarse.hi);
        assert!(fine.hi - fine.lo < 1e-5);
    }
}
