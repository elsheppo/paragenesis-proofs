//! Independent dense union-find, paired Bernoulli challenges and censored search.
use causal_matter::create::tape::TestCoins;
use causal_matter::loops::{wash::Wash, Point, Spec};
use rayon::prelude::*;

fn root(d: &mut [usize], mut i: usize) -> usize {
    while i != d[i] {
        d[i] = d[d[i]];
        i = d[i];
    }
    i
}
fn sample(s: Spec, seed: u64) -> [u64; 6] {
    let mut rng = TestCoins(seed);
    let m = s.volume();
    let mut d: Vec<_> = (0..=m).collect();
    let mut e = vec![0u8; m];
    let id = |[x, y, z]: Point| x + s.n * (y + s.n * z);
    let pos = |i| [i % s.n, i / s.n % s.n, i / s.n / s.n];
    for (i, mask) in e.iter_mut().enumerate() {
        let p = pos(i);
        let w = rng.word();
        let mut merge = |j| {
            let a = root(&mut d, i);
            let b = root(&mut d, j);
            d[a] = b;
        };
        if p[..s.dim].iter().any(|&v| v == 0 || v + 1 == s.n) {
            merge(m);
        }
        for (k, &x) in p[..s.dim].iter().enumerate() {
            if x + 1 < s.n && ((w >> (8 * k)) & 255) < u64::from(s.wide) {
                merge(i + s.n.pow(k as u32));
                *mask |= 1 << k;
            }
        }
    }
    let a = root(&mut d, id(s.center()));
    let mut size = 0;
    let mut shell = false;
    let mut low = 0;
    let mut high = 0;
    let delta = (((1u64 << 32) as f64) / (m as f64).sqrt()).floor() as u64;
    for i in 0..m {
        if root(&mut d, i) == a {
            size += 1;
            shell |= pos(i)[..s.dim]
                .iter()
                .any(|&x| x.abs_diff(s.n / 2) >= s.shell);
            let u = rng.word() & 0xffff_ffff;
            low += u64::from(u < (1 << 31) - delta);
            high += u64::from(u < (1 << 31) + delta);
        }
    }
    let check = Wash::grow(s, |p, j| e[id(p)] & (1 << j) != 0, || true);
    assert_eq!(check.overflow, shell);
    if !shell {
        assert_eq!(check.count, size as usize);
    }
    let majority = |k| u64::from(2 * k > size);
    [
        size,
        u64::from(shell),
        u64::from(size * 4 >= m as u64),
        majority(low),
        majority(high),
        majority(high) - majority(low),
    ]
}
fn main() {
    println!("dim\tn\tp256\tworlds\tcentral_volume_sum\treach_quarter_radius\tat_least_quarter_volume\tlow_votes\thigh_votes\tchanged");
    for (dim, ns, ps) in [
        (2, [32, 64, 128], [48, 112, 128, 144, 192]),
        (3, [8, 16, 32], [16, 48, 64, 80, 128]),
    ] {
        for n in ns {
            for wide in ps {
                let s = Spec {
                    recurring: false,
                    dim,
                    n,
                    wide,
                    pulses: 2,
                    hops: 8,
                    shell: n / 4,
                    reads: 1,
                };
                let trials = 1024;
                let r = (0..trials)
                    .into_par_iter()
                    .map(|i| sample(s, TestCoins(i + 0x90abb432).word()))
                    .reduce(|| [0; 6], |a, b| std::array::from_fn(|i| a[i] + b[i]));
                println!(
                    "{dim}\t{n}\t{wide}\t{trials}\t{}\t{}\t{}\t{}\t{}\t{}",
                    r[0], r[1], r[2], r[3], r[4], r[5]
                );
                if wide == ps[0] {
                    assert!(r[0] < trials * 5 && r[5] * 10 < trials * 3 || n <= 16);
                }
                if wide == ps[4] {
                    assert!(r[0] > trials * s.volume() as u64 / 2 && r[5] * 2 > trials);
                }
            }
        }
    }
}
