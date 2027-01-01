# Keeping the pump while removing lateral paths

How much of the long-range effect could come from the controller alone?
On each 3D specimen use identical fast-channel bits, reagent marks,
external wiring, center and pump rule. Change only which bonds are
eligible for the initial wash. The control keeps a predetermined grid
spanning tree. The experiment restores all nearest-neighbor candidates.
The slow diffusion stage would use the same full lattice in both cases.
This check stops at the pump setting. The [joint experiment](JOINED.md)
continues through diffusion and measurement of a local crossing.

At fast-channel probability 1/2 the following 256 paired draws per
side gave these results. Each site gets three candidate edge bits and
one 32-bit uniform variate. Compare reaction probabilities
1/2 ± 1/√m rounded inward, using identical variates for both. A flip
means the long-step decision changed between the two rates.

| Side | Mean sites contacted on tree | Mean on grid | Tree exterior hits | Grid exterior hits | Tree flips | Grid flips |
|---|---|---|---|---|---|---|
| 8 | 311.16 | 498.00 | 194 | 251 | 195 | 241 |
| 16 | 241.83 | 3,996.96 | 30 | 253 | 45 | 238 |
| 32 | 58.51 | 31,869.91 | 1 | 253 | 14 | 242 |

The finite-size effect in the first column matters. At small side lengths
the wired exterior connects distant surface sites even on a tree.
For this specific tree, each path before wiring has length equal to
Manhattan distance. Ignoring the exterior, summing the probabilities
of an open root path over the entire infinite lattice bounds the expected
number of sites by ((1+p)/(1−p))³ = 27. Hitting the manifold can add
as many as m more. One such draw in 256 has a visible effect at side 32.
[The comparison theorem](JOINED.md#which-part-of-the-transition-comes-from-lateral-paths)
controls the large-volume limit even for windier predetermined trees.

These are deterministic stress streams. The check uses the same wash
kernel twice so the only change is the mask. [The independent union-find
comparisons](VALIDATION.md#loopy-networks) test the kernel separately.
Every contacted tree site must also be contacted in the grid case.
The corner belongs to the contacted set precisely when the exterior
has been reached.

## Replay the paired control

~~~sh
cargo +1.95.0 build --release --offline --locked --lib
rustdoc +1.95.0 --test --edition 2021 -C opt-level=3 -C overflow-checks=yes \
  -L dependency=target/release/deps \
  --extern causal_matter=target/release/libcausal_matter.rlib BYPASS.md
~~~

~~~rust
use causal_matter::create::tape::TestCoins;
use causal_matter::loops::wash::Wash;
use causal_matter::loops::{Point, Spec};

fn parent(mut x: Point, root: Point) -> Point {
    if let Some(j) = (0..3).find(|&k| x[k] != root[k]) {
        if x[j] < root[j] {
            x[j] += 1;
        } else {
            x[j] -= 1;
        }
    }
    x
}

fn main() {
    const RUNS: usize = 256;
    for n in [8usize, 16, 32] {
        let s = Spec {
            dim: 3,
            n,
            recurring: true,
            pulses: 2,
            hops: 2,
            reads: 1,
            shell: n,
            wide: 128,
        };
        let mut mass = [0u64; 2];
        let mut flips = [0u64; 2];
        let mut wired = [0u64; 2];
        let index = |[x, y, z]: Point| x + n * (y + n * z);
        for i in 0..RUNS {
            let mut g = TestCoins(0x599a + i as u64);
            let labels: Vec<_> = (0..s.volume()).map(|_| g.word()).collect();
            let open = |x: Point, k: usize| labels[index(x)] & (1 << k) != 0;
            let tree = Wash::grow(
                s,
                |x, k| {
                    let mut y = x;
                    y[k] += 1;
                    open(x, k) && (parent(x, s.center()) == y || parent(y, s.center()) == x)
                },
                || false,
            );
            let grid = Wash::grow(s, open, || false);
            assert!(!tree.overflow && !grid.overflow);
            assert!(tree.marked.keys().all(|x| grid.marked.contains_key(x)));
            let r = ((1u64 << 32) as f64 / (s.volume() as f64).sqrt()) as u64;
            for (j, a) in [tree, grid].iter().enumerate() {
                let count = a.marked.len();
                mass[j] += count as u64;
                wired[j] += a.marked.contains_key(&[0; 3]) as u64;
                let long = |p: u64| {
                    let k = a
                        .marked
                        .keys()
                        .filter(|&&x| ((labels[index(x)] >> 8) & 0xffff_ffff) < p)
                        .count();
                    2 * k > count
                };
                flips[j] += u64::from(long((1 << 31) + r) != long((1 << 31) - r));
            }
        }
        println!("{n} {mass:?} {wired:?} {flips:?}");
        let expected = match n {
            8 => ([79656,127488],[194,251],[195,241]),
            16 => ([61909,1023222],[30,253],[45,238]),
            32 => ([14979,8158696],[1,253],[14,242]),
            _ => unreachable!(),
        };
        assert_eq!((mass,wired,flips),expected);
        if n == 32 {
            assert!(mass[0] * 10 < mass[1] && flips[0] * 3 < flips[1]);
        }
    }
}
~~~
