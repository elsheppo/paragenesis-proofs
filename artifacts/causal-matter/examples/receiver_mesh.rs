//! Full profiles and two separate reservoirs. No lag weights in the solve.
use causal_matter::network::exchange::residence::codec::receiver::{
    encode_complete, forecast, UNIT,
};

fn solve(mut d: Vec<f64>, g: &[f64], mut b: Vec<f64>) -> Vec<f64> {
    for (i, &k) in g.iter().enumerate() {
        d[i] += k;
        d[i + 1] += k;
        b[i + 1] += k * b[i] / d[i];
        d[i + 1] -= k * k / d[i]
    }
    b[g.len()] /= d[g.len()];
    for (i, &k) in g.iter().enumerate().rev() {
        b[i] = (b[i] + k * b[i + 1]) / d[i];
    }
    b
}
#[derive(Default)]
struct Error {
    missed: usize,
    tests: usize,
    q: f64,
    h: f64,
    balance: f64,
    work: usize,
}
impl Error {
    fn case(&mut self, n: usize, x: &[f64]) {
        let code = forecast(encode_complete(x)).unwrap();
        self.tests += 1;
        let dx = 1. / n as f64;
        let mut cells = vec![0.; n];
        for &drive in x.iter().rev() {
            let mut d = vec![dx; n];
            let mut b: Vec<_> = cells.iter().map(|u| u * dx).collect();
            for i in [0, n - 1] {
                d[i] += 2. / dx;
                b[i] += 2. * drive / dx;
            }
            cells = solve(d, &vec![1. / dx; n - 1], b);
            self.work += n;
        }
        let mut total = cells.iter().sum::<f64>() * dx;
        let mut immobile = 0.;
        let mut solid = 0.;
        let mut ends = [0., 0.];
        let mut height = 1.;
        let mut seal = None;
        for (t, pulse) in [0., 0., 0., 64.375, 1., 0., 0.].into_iter().enumerate() {
            total += 2. * pulse;
            if height > 0. {
                let mut g = vec![height / dx; n + 1];
                g[0] *= 2.;
                g[n] *= 2.;
                let mut d = vec![height * dx; n + 2];
                let mut b = vec![0.; n + 2];
                for (i, &v) in cells.iter().enumerate() {
                    b[i + 1] = v * d[i + 1]
                }
                for (j, i) in [0, n + 1].into_iter().enumerate() {
                    d[i] = 129.;
                    b[i] = ends[j] + pulse
                }
                let z = solve(d, &g, b);
                self.work += n + 2;
                cells.copy_from_slice(&z[1..=n]);
                ends = [z[0], z[n + 1]];
            } else {
                ends = ends.map(|u| (u + pulse) / 129.);
                self.work += 2;
            }
            let dep = 128. * (ends[0] + ends[1]);
            solid += dep;
            let swept = height.min(dep / 128.);
            let supply = cells.iter().sum::<f64>() * dx;
            immobile += swept * supply;
            height -= swept;
            if height == 0. && seal.is_none() {
                seal = Some(t + 1)
            }
            let inventory = solid + immobile + supply * height + ends[0] + ends[1];
            self.balance = self.balance.max((inventory - total).abs());
            for amount in ends {
                self.q = self
                    .q
                    .max((amount * 128. - code.increment(t + 1) as f64 / UNIT as f64).abs());
            }
            if t < 5 {
                self.h = self
                    .h
                    .max((height - code.remaining[t] as f64 / UNIT as f64).abs())
            }
        }
        assert!(immobile > 0. && height == 0.);
        self.missed += usize::from(seal.unwrap() != code.clock.tick());
    }
}
fn experiment() {
    println!("segments\ttrials\tmissed_seals\tmax_increment\tmax_height\tmax_balance\trows");
    let mut prior = 1.;
    for n in [8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096] {
        let mut e = Error::default();
        let mut state = 582420863u64;
        for _ in 0..32 {
            let x: [f64; 30] = std::array::from_fn(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                (state >> 11) as f64 / (1u64 << 53) as f64
            });
            e.case(n, &x)
        }
        for k in [8, 12, 16, 20, 24, 28, 32, 36, 40, 44] {
            for sign in [-1., 1.] {
                e.case(n, &[0.759451702631877 + sign * 2f64.powi(-k)]);
            }
        }
        println!(
            "{n}\t{}\t{}\t{:.7e}\t{:.7e}\t{:.3e}\t{}",
            e.tests, e.missed, e.q, e.h, e.balance, e.work
        );
        assert!(e.q < prior * 0.3 && e.balance < 1e-8);
        prior = e.q;
    }
}
fn main() {
    experiment()
}
#[cfg(test)]
mod tests {
    #[test]
    fn refine() {
        super::experiment()
    }
}
