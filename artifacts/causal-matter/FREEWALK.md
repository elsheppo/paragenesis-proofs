# Independent 3D harmonic screening on a frozen boundary

At a fixed point in a fissure, how likely is a diffusing particle to reach
chamber A, chamber B, a particular grain, or a wall first? For label
`j`, the probability solves Laplace's equation with boundary values one on
label `j` and zero elsewhere. This experiment takes **all faces as perfectly
absorbing**. It measures how the geometry screens a point from a boundary.
The time-dependent reaction and finite-volume inventories have separate
checks. The walker never reads their coefficients or concentrations.

## Inputs and walks

`Scene::new` accepts triangle vertices and their nonnegative boundary labels.
Supply all surfaces of a bounded fluid region, including ports. Orientation
does not matter. Start inside fluid, use common length units and resolve the
coordinate scale in f64. There is no watertightness or point-in-solid repair.

* `probabilities(p, labels, walks, epsilon, seed)` returns exit fractions for
  labels zero through `labels - 1`, including zero counts.
* `probe` takes the same arguments and returns these fractions plus a
  terminal error estimate, mean steps, standard errors and confidence bounds.
* `adaptive` appends a tolerance on terminal label error. Ambiguous hits
  keep walking until they satisfy it or reach the coordinate precision
  floor. The final statistics include the **actual** allowance even at the
  floor.

The bounding volume hierarchy splits along the widest axis at the median
triangle center. Distance to a triangle uses the plane projection if inside
the edge half-planes and the closest of three segments otherwise. Degenerate
triangles reduce to segments. Search prunes by box distance. It also keeps
a lower bound on every competitor from rejected triangles and pruned boxes.
If the old winner's distance at a new point plus the displacement since
the full search stays below this bound, the distance Lipschitz inequality
guarantees it still wins. This reuse is local to each walk.

A uniform unit vector comes from two uniform coordinates in the unit disk,
with squared radius s, mapped to
`(2u sqrt(1-s), 2v sqrt(1-s), 1-2s)`. The radius at each jump is the nearest
surface distance less a numerical guard. The mean value property applies
to every such interior ball. The guard is 128 times machine epsilon times
the largest absolute coordinate. The stopping distance must exceed twice
that guard. This is a numerical precaution, with no claim of rigorous
interval arithmetic for ill-conditioned input.

The seed and trajectory number determine a private SplitMix64 stream.
Rayon computes blocks of 512 walks and merges in block order. A detected
box escape, an unresolved path at a million jumps, or a count mismatch
fails the run. Every successful run accounts for every trajectory.

## Finite-shell error

For a stopping point x at distance d from its nearest triangle, let c be
the plane projection. If c is strictly interior, take R as the smallest
distance from c to its triangle's edge lines or **any other triangle**,
less the guard. When R exceeds d, the domain near c contains a half-ball
of radius R with base disk entirely on the winning triangle. A path hitting
the disk before the hemisphere certainly has the reported label. Otherwise
it might hit another label. Use allowance 1 when this geometry fails,
including near seams.

The hemisphere escape probability is explicit. Reflect the zero base data
oddly into a sphere with boundary data +1 on top and −1 below. At axial
coordinate s = d/R, integration of the sphere Poisson kernel gives

```text
β(s) = ∫[-1,1] sign(t) (1−s²) / (2 (1+s²−2st)^(3/2)) dt
     = [1 − (1−s²)/sqrt(1+s²)] / s
     = s (1 + 1/(a+1)) / a,  a = sqrt(1+s²).
```

The last form avoids cancellation at small s. This bounds conditional
misclassification probability for an individual stopped path. The returned
`shell_bound` is the **sample average** of those allowances.

For label j let I indicate a reported j. The conditional probability of a
true j lies between `I(1−β)` and `1−(1−I)(1−β)`. For each of the two
bounded scores `I(1−β)` and `(1−I)(1−β)`, invert a lower one-sided
Chernoff bound for the expectation. For sample mean x choose q ≤ x solving

```text
x log(x/q) + (1−x) log((1−x)/(1−q)) = log(40 m) / N.
```

Here m counts labels and N counts walks. Convexity bounds the exponential
moment of any score in [0,1] by that of a Bernoulli variable of equal mean.
A union bound over 2m tails gives the simultaneous `intervals95()` for
**one query**, including zero-hit labels. `stderr(j)` is only the binomial
sampling error estimate for the observed label. The confidence argument
assumes independent ideal draws, exact arithmetic and the supplied geometry.
It omits shape error and growth-model error. Across snapshots, the same
random streams are reused and intervals are per snapshot.

## Controls and moving geometry

```sh
cargo test --release --locked --lib freewalk:: -- --nocapture
cargo test --release --locked --test drain -- --nocapture
```

In the unit cube the +x face probability has a double sine series over
positive odd m,n. Its terms are
`16 sin(mπy) sin(nπz) sinh(kx)/(π²mn sinh(k))` with
`k = π sqrt(m²+n²)`. Permuting coordinates gives all six probabilities.
At the center and at (0.73, 0.29, 0.41), summing through index 127 gave
totals within 1e−12 of unity. Across the six labels the largest deviations
were 1.266 and 1.998 sampling standard errors with 65,536 walks per point,
seeds 1112 and 1113, and stopping distance 1e−7.

A screen at x = 0.5 in the same cube has a 0.1 by 0.1 central hole.
From (0.465, 0.5, 0.5), 32,768 walks with seed 432 reached +x with
fraction 0.009613. The mean allowance fell from 0.2022 at fixed distance
1e−3 to 0.001822 at 1e−7. Adaptive stopping from 1e−3 with target 1e−6
gave 8.367e−7 and the same exit fraction as the fine run. Sealing the
hole gave zero observed +x hits. In a two-layer barrier made of jittered
Voronoi cells the grain hit fraction rose from 0.816284 to 0.876038
when its passage filled. Geometry tests separately check the hierarchy,
reuse, degenerate segments and equality across Rayon thread counts.

The integration test replays seed 1 at depth 8 and extracts the fluid skin
between the chambers. A target is the first shared face entering a **fluid**
chamber cell. A solid cell always supplies its own grain or wall label.
The probes are the first and last surviving interior generators on the
last open route, held fixed through each comparison. Each row uses 65,536
walks, seed 461, distance 1e−3 and target 1e−6.

| Tick | Probe | A hits | B hits | Grain 6 hits | Mean allowance |
|---:|---:|---:|---:|---:|---:|
| 0 | 857 | 6,670 | 351 | 193 | 4.99e−7 |
| 10 | 857 | 5,317 | 257 | 73 | 5.12e−7 |
| 48 | 857 | 166 | 0 | 13,935 | 5.00e−7 |
| 49 | 857 | 0 | 0 | 17,145 | 5.00e−7 |
| 49 | 622 | 0 | 17,765 | 30,667 | 5.01e−7 |

At first grain contact on tick 10, both chambers remain visible to the
same point. At tick 48 no sampled trajectory from site 857 reaches B,
yet [a positive-radius route](ROUTES.md) still connects the chambers.
Sampling alone cannot certify closure. At tick 49 grain 6 captures two
cells of that route. The remaining B-side probe still has substantial
B exposure.
