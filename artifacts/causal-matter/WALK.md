# Reactive slits by Walk on Stars

The solver estimates steady scalar concentration in a slit with two prescribed end concentrations and two consuming walls. It uses analytic ray intersections. It stores no fluid samples on a grid. The 3D version draws directions on the sphere and mirror-unfolds the reflecting depth faces. A depth-varying validation profile exercises this third coordinate.

## Reproduction

Run from the crate directory. The example writes tab-separated sections to stdout and timing diagnostics to stderr. Walk counts must be positive multiples of 32 for the cache.

```sh
cargo +1.95.0 test --offline --release --lib walk::
cargo +1.95.0 run --offline --release --example walk -- 262144
cargo +1.95.0 run --offline --release --example walk -- 8388608 tail
```

Each trajectory uses SplitMix64 initialized from the seed and trajectory index. The example uses base seed 777 with different offsets for each probe. Direct estimates merge fixed blocks of 512 in index order. The cache merges 32 equal batches in index order. The tests compare one and three workers on the same binary. No cross-architecture floating-point guarantee is assumed.

```rust
use causal_matter::walk::{Dimension, HarmonicCache, Slit};

let slit = Slit::new(0.030, 0.015, 0.015, Dimension::D3);
let p = [0.015, 0.0, 0.0];
let center = slit.probe(p, 1.0, 0.0, 262144, 877);
let wall = slit.mean_wall(1.0, 0.0, 262144, 878);
let patch = HarmonicCache::build(slit, p, 262144, 879);
let nearby = patch.evaluate(&slit, [0.016, 0.0, 0.0], 0.2, 0.6).unwrap();
```

Lengths are in millimetres. The arguments of `Slit::new` are length, width, reaction length $D/k$, and dimension. Depth defaults to the initial width. Width changes preserve depth. A sealed slit must be handled as a disconnected edge.

## Numerical checks

The baseline uses a 15 µm aperture and 90 µm length. For each dimension the example probes $x/w=0.75,2.5$ at $Da=wk/D$ of 0.01, 0.1, 1, 10 and 100. It also launches from a Robin wall at three tolerances and checks a signed depth mode at four locations in 3D. The 32,768-path pilot used common seeds across dimensions. The main run separates seeds and uses 262,144 paths per estimate.

| Control | Cases | Largest absolute deviation in sampling SE |
|---|---:|---:|
| Separated modes, both dimensions | 30 | 2.143 |
| Moving slit, centre and wall vs finite volumes | 52 | 2.157 |
| Local harmonic cache vs separate direct walks | 32 | 1.532 |

These are descriptive checks of this seed set. Shared cache estimates are correlated. Each mode score uses the absolute difference divided by sample SE, without subtracting numerical bias. The cache score uses the root sum of squared SEs. A few mode samples from the main run follow.

| Dimension | Da | Depth mode | Position $(x/w,y/w,z/H)$ | Exact | Estimate | Sampling SE |
|---|---:|---:|---|---:|---:|---:|
| 2D | 0.01 | 0 | (0.75, 0, 0) | 0.851727 | 0.851138 | 0.000644 |
| 3D | 1 | 0 | (2.5, 0, 0) | 0.038141 | 0.038164 | 0.000287 |
| 3D | 1 | 1 | (0.3, 0.3, 0.85) | −0.342308 | −0.343901 | 0.000864 |
| 2D | 100 | 0 | (2.5, 0, 0) | 0.00045281 | 0.00054339 | 0.00004227 |

The last row has a **20% relative error**. For that case the `tail` follow-up increases path count 32-fold and reduces the two boundary tolerances to $10^{-4}$ and $10^{-9}$. Independent estimates were $0.0004504500$ in 2D and $0.0004591608$ in 3D, with SEs $6.67 \times 10^{-6}$ and $6.71 \times 10^{-6}$. Relative deviations were −0.52% and +1.40%. The mode bias bound was $1.34 \times 10^{-7}$. This cost increase matters in strongly screened fissures.

### Moving walls

The example advances a 30 µm slit with initial width and reaction length both 15 µm. With unit left concentration and zero right concentration, each walk starts uniformly on one wall. Reflection symmetry gives the same average on the other. Per unit diffusivity and depth, the total uptake is $2L\bar u_{wall}/(D/k)$. Both walls advance by the same spatially averaged deposition. The explicit update is $w_{j+1}=w_j-2q w_0\bar u_{wall,j}$ with $q=0.1$.

The [finite-volume reference](REFERENCE.md) advances a separate trajectory by the same update using `refined(..., 1024)`. It also evaluates each sampled geometry for local comparison. After 12 steps the reference width was 5.726684 µm. Independent walk-driven trajectories reached 5.738940 µm in 2D and 5.726937 µm in 3D. This checks the discrete update and the average absorption law. It does not measure temporal convergence, local interface instability or seal time.

## Boundary estimator and error

Use the current width as the length unit. Write $s=L/w$, $\ell=D/(kw)$ and $y\in[-1/2,1/2]$. The field satisfies $\Delta u=0$ with $\partial_n u=-u/\ell$ on the absorbing planes, where $n$ is outward. For a uniform direction, trace to the first wall or the star sphere. On a wall hit at distance $r$ and incidence cosine $c$, multiply by

$$
\rho_2=1-\frac{r\log(R/r)}{\ell c},\qquad
\rho_3=1-\frac{r(1-r/R)}{\ell c}.
$$

This specializes [Miller et al., 2024, equations 9–11 and Appendix B](https://research.nvidia.com/labs/prl/miller2024wost/WoStRobin.pdf). For plane distance $d$, substitute $c=d/r$. Maximizing $r^2\log(R/r)$ or $r^2(1-r/R)$ over $[d,R]$ gives the largest radius allowing nonnegative reflectance.

| Dimension | Near-wall radius | Far-wall radius |
|---|---|---|
| 2D | $\sqrt{2e d\ell}$ for $d\le2\ell$ | $d\exp(\ell/d)$ |
| 3D | $\sqrt{27d\ell/4}$ for $d\le3\ell$ | $d/(1-\ell/d)$ |

Take the nearer wall, contract its admissible radius by 64 machine epsilons and limit by the nearest port distance. Invalid reflectance or a path over ten million steps raises an error. For weights below 0.02, survive with probability weight/0.02 and reset the surviving weight to 0.02. This preserves the expected contribution.

At an exact wall hit the admissible radius collapses. The implementation restarts inward by $h=\min(h_{max},\ell/4,d_{port}/4)$, independently displacing each tangent by $\pm h$, and multiplies by $p=1/(1+h/\ell)$. The first-order term follows the Robin derivative and the second-order term is $h^2\Delta u/2=0$. A point within $\epsilon$ of a port takes the prescribed value at that port. Defaults are $h_{max}=10^{-3}$ and $\epsilon=10^{-7}$ in width units. Both are numerical approximations.

### Mode-specific bias bound

For $a\tan(a/2)=1/\ell$ on $(0,\pi)$, $b=n\pi w/H$ and $K=\sqrt{a^2+b^2}$, use the exact solution

$$
u(x,y,z)=\cos(ay)\cos(bz)\frac{\sinh(K(s-x))}{\sinh(Ks)}.
$$

Here $n=0$ in 2D. The port at $x=0$ supplies the cosine product and the opposite port is zero. At a restart the expected weighted continuation of this exact mode equals $u p G(h)$ where

$$
G(h)=(\cos(ah)+\sin(ah)/(a\ell))\cosh(Kh)\cos(bh).
$$

We have $G(0)=1$, $G'(0)=1/\ell$ and $G''(0)=0$. For $0\le h\le h_*=\min(h_{max},\ell/4)$, the third derivative is bounded by $(1+1/(a\ell))(a+K+b)^3\cosh(Kh_*)$. Taylor's remainder times $p$ is bounded by $(1-p)$ times the first term below. The expected sum of incoming path weights times $(1-p)$ is at most one because the walk only loses weight in expectation. The remaining port-shell error follows from $|\partial_x u|\le K/\tanh(Ks)$. Hence in exact arithmetic the absolute bias is bounded by

$$
B=\frac{(\ell+1/a)(a+K+b)^3\cosh(Kh_*)h_*^2}{6}
 + \frac{\epsilon K}{\tanh(Ks)}.
$$

This is `Slit::mode_bias_bound`. The constant-port problem has mixed-boundary corners and uses independent finite-volume comparisons instead. `Estimate::ci95` is a normal sampling interval. For rare outcomes the sample variance may vanish. `bounded95` uses Hoeffding's inequality assuming independent draws and adds the cache truncation allowance. Neither interval automatically includes wall and shell bias.

## Harmonic cache

Following [Zhou et al., 2025](https://research.nvidia.com/labs/prl/publication/zhou2025harmonic/), project walks launched uniformly on one interior sphere onto degree-eight Fourier or real spherical harmonics. Evaluate the regular solid harmonics at query displacement scaled by the sphere radius. Separate unit-port responses permit arbitrary constant port amplitudes by superposition. The cache stores 32 batches to estimate sampling noise including coefficient covariance. Its immutable key includes length, width, depth, reaction length, dimension and tolerances. Changed parameters return `GeometryChanged`. A displacement ratio $r>1/4$ returns `OutsidePatch`.

For $M$ equal to the larger absolute port concentration, the omitted exact harmonic tail is bounded by $2Mr^9/(1-r)$ in 2D and $Mr^9(19+2r/(1-r))/(1-r)$ in 3D. These follow from bounding each angular cosine or Legendre polynomial by one. The tests independently verify the truncated addition theorem against the Poisson kernel.

On one 14-thread CPU run, building the 3D patch took 24.1 ms and evaluating 16 nearby points took 33 µs total. Sixteen separate direct estimates took 396 ms. Each direct query and the entire cache build received 262,144 walks. Shared samples change the uncertainty and correlate the answers. These timings describe reuse in one small patch of a stationary slit. No performance claim extends to deforming networks.
