# Which decisions must precede a zoom?

Local deposition changes a reactive slit fastest near its source. At the end
of the fast-wall experiment, spreading each increment uniformly over the
walls overpredicts instantaneous transmission by **19.5%**. The spatial
profiles can still be shared across exchangeable lanes. With unequal lane
depths, the same count of fast lanes can lead to a **56.5%** downstream
prediction error. One more conditional count resolves that ambiguity in the
two-depth example.

Run the following from this crate. Each example invocation prints a separate
TSV to stdout. Diagnostics and timing go to stderr.

```sh
cargo +1.95.0 run --release --offline --example nonplanar
cargo +1.95.0 run --release --offline --example nonplanar -- --live
cargo +1.95.0 test --release --offline --example nonplanar
```

## Two live reservoirs

Eight lanes connect the same well-mixed reservoirs. Each is initially 30 µm
long and 15 µm wide. Each has constant reaction length ℓ = 3 or 35 µm
from birth. Width varies along each lane. This experiment isolates local
deposition and exchangeability. It omits the separate engine's 11 µm switch
and ends while every lane is open. Diffusivity and the conversion of solute
to solid volume are one. Time and mass use these model units.

At each integration stage, solve two boundary problems on each current
profile, with port values (1,0) and (0,1). Denote depth-weighted sums of
unit-source inlet currents by I_A and I_B and outgoing currents by G_AB and
G_BA. Solve the two balances

```text
(4 + I_A) c_A − G_BA c_B = 4
−G_AB c_A + (2 + I_B) c_B = 0.
```

The wall sees the superposition `c_A u_A(x) + c_B u_B(x)`. The feed rate
is `4(1−c_A)` and deposition in chamber B proceeds at `2 c_B`. Both are
integrated by the explicit midpoint rule. The geometric volume of new wall
material is computed independently from the loss of fluid area times depth.
We retain the raw port currents, so any disagreement remains observable.

For seed 0 and equal depths, six of eight lanes are fast. With 256 wall
panels and 256 steps, c_A rises from 0.64675 to 0.68129, while c_B falls
from 0.017101 to 0.016571. At t = 12, feed is 16.152486, wall deposition
15.747117, and B receives 0.405110. The residual is 0.0002584, about
0.0016% of feed.

| Profile at t = 12 | Inlet width µm | Midpoint width µm | Outlet width µm |
|---|---:|---:|---:|
| Fast | 9.820 | 14.753 | 14.867 |
| Slow | 14.546 | 14.849 | 14.988 |

### What can be sampled later

Given one representative profile per class, each class contributes its
two-port response times its total depth. All members of that class then
see the same reservoir values, wall concentrations and growth at each
location. They therefore have identical profiles at the next stage. This
induction preserves the entire discrete trajectory while evolving only the
representatives. It requires identical initial geometry and laws within
class, no exchange between neighboring lanes and depth entering only as
a multiplicative weight. There is no averaging along a wall.

The experiment computes the representative history before assigning any
individual lane. The explicit comparator then enumerates every assignment
using `bridge::reveal`, gives each lane its own geometry and solves all
eight profiles at each stage. The lazy reader visits five snapshots backward,
requests lanes in a permuted order using `bridge::fast`, and compares every
wall vertex with its explicit counterpart. The two calculations share the
boundary solver. Agreement tests the reduction and query order separately
from discretization accuracy.

At 128 wall panels and 128 steps, the largest absolute differences were
5.0e−16 in B, zero in geometric wall volume and 1.07e−14 µm in width.
The representative run used 514 dense factorizations against 2,056 in the
explicit run. Both use two right-hand sides per factorization. One release
run took 0.615 s and 2.493 s respectively, excluding subsequent queries.

### A counterexample and its repair

Give the first four lanes depth 3/16 each and the last four 1/16 each. Let K
be the total fast count and J the fast count among the first four.
`bridge::prefix` resolves J through the first split without enumerating the
leaves. The required fast depth is `(K + 2J)/16`. A ledger retaining only
the total K loses this distinction if the split remains unresolved during
formation.

| Seed | K | J | Fast depth | B at t = 12, 64 panels |
|---:|---:|---:|---:|---:|
| 0 | 6 | 4 | 0.875 | 0.258922 |
| 5 | 6 | 3 | 0.750 | 0.405203 |

Assigning K/8 to seed 0 overpredicts B by 56.50%. With the extra count,
both weighted reconstructions agree with explicit runs to within 8e−16
in B, 1e−13 in wall volume and 8e−15 µm in width. These two arrangements
were selected to expose failure of the count-only model. They do not estimate
how often it occurs. General unequal depths can require more information.

### How much precision is justified?

For the equal-depth run, maximum absolute changes across five snapshots and
all shared wall vertices were as follows.

| Change | B | Wall volume | Width µm |
|---|---:|---:|---:|
| 64 → 128 panels and steps | 5.85e−5 | 0.0149 | 0.157 |
| 128 → 256 steps at 128 panels | 2.17e−8 | 3.15e−6 | 0.000030 |
| 128 → 256 panels at 256 steps | 3.46e−5 | 0.00855 | 0.0961 |

Spatial resolution dominates the observed error. The reported digits aid
reproduction. The refinement differences are empirical checks, without a
rigorous continuum error bound.

### Frozen shapes for independent transport checks

The following commands reproduce the equal-depth seed 0 terminal profiles
at t = 12. Both use 256 midpoint steps, so changing n isolates boundary
resolution.

```sh
mkdir -p out
cargo +1.95.0 run --release --offline --example nonplanar -- --profile 128 > out/nonplanar-profile-128.tsv
cargo +1.95.0 run --release --offline --example nonplanar -- --profile > out/nonplanar-profile.tsv
```

Each fast or slow class has n + 1 ordered upper `vertex` rows. Reflect in
y = 0 to recover the lower wall. The two vertical ports have concentrations
`ca` and `cb`. The constant-panel solve has no pointwise value at a vertex,
so those rows mark `c` as NaN. The n `wall` rows report the mixed trace at
the upper panel midpoints. Five interior `probe` rows use the full Green
representation `S q − D c` over both walls and ports, with geometry and
reaction length in micrometers.

| Position (x, y) | Fast c, n = 256 | Slow c, n = 256 |
|---|---:|---:|
| (2, 0) | 0.513010 | 0.608828 |
| (7.5, 3) | 0.188210 | 0.423619 |
| (15, 0) | 0.066736 | 0.249732 |
| (22.5, −3) | 0.022227 | 0.118866 |
| (28, 0) | 0.017278 | 0.043331 |

For both classes together the largest absolute interior change from 128 to
256 panels is 0.000726. This includes the change in the grown shape and
reservoir concentrations. A transport comparison on a single frozen polygon
should use the matching file's port values and coordinates. On initial
flat controls at n = 128 the layer potential at the center agrees with
the refined finite-volume reference within 0.000013.

## Fixed-port test of uniform deposition

Here c_A = 1 and c_B = 0. Compare local normal motion against a uniform
width w evolved by `dw/dt = −a(w)/30`, where a is the wall uptake from
`transport::slit`. Both start with the same geometry. Compare at the same
time within each row, when the normalized exposure `t/ℓ` reaches 3.75 µm.
The two rows represent different physical times.

| ℓ in µm | Local inlet width µm | Uniform width µm | Local dose | Uniform dose | Dose bias | Final g bias |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 7.687 | 14.052 | 0.42852 | 0.45200 | +5.48% | +19.5% |
| 35 | 7.523 | 12.229 | 34.40365 | 34.90180 | +1.45% | +5.11% |

At ℓ = 3 the dose bias grows from 0.55% at exposure 0.9375 to 1.55% at
1.875, 3.15% at 2.8125 and 5.48% at 3.75. Even setting the terminal flat
width to the *actual* area divided by length gives g = 0.03640, versus
0.02967 on the nonplanar shape. Reversing this shape preserves g to
2.19e−5 relative while changing wall uptake from 1.966 to 2.573.
A transferable response needs the two directional losses separately.

Across both chemistries, doubling wall resolution from 128 to 256 panels
at fixed 256 steps changed dose by at most 0.289%, final g by 1.07% and
inlet width by 0.140 µm. Doubling steps at 128 panels changed dose by
less than 0.000016%. Switching the local update from upwind to centered
at 128 panels changed dose by at most 0.316%.

## Boundary and growth discretization

The fluid is harmonic. On the polygonal boundary set `q = ∂ₙc` with the
outward fluid normal and impose `q = −c/ℓ` on the walls. Mirror the top
half across the horizontal centerline. On each straight panel use a constant
trace and collocate the Green identity `(I/2 + D)c = S q` at its midpoint.
S integrates `log(4L/r)/(2π)` and D integrates the outward source derivative.
Both integrals, including the singular logarithmic self-term, are analytic.
The fluid interior needs no cells. Dense solution costs cubic work and
quadratic storage in boundary order.

For local normal velocity c/ℓ, a straight wall segment deposits volume
proportional to c times arc length. Give half its projected length to each
end and assign the excess arc length to the node in the direction of rising
half-width. Divide by each node's projected control length. This upwinds
the slope term in `−∂ₜh = c sqrt(1+hₓ²)/ℓ` for half-width h. The centered
control splits the full arc equally. Both exactly conserve integrated
panel deposition under the trapezoidal area formula. Endpoint velocities
use the neighboring panel. No corner flux is sampled at a vertex.

Wall nodes cluster toward the ends, with `x/L = u − 0.75 sin(2πu)/(2π)`.
Each half-port has a quarter as many panels, quadratically graded toward
the mixed corner. The flat initial transmission and loss agree with the
refined finite-volume control within 0.0135% at 256 panels. The independent
separated wall trace gives an absolute error up to 0.00201 at the nearest
corner panels and 0.0000294 at three sampled interior panels. The reflecting
control has the linear solution. At final fixed-port resolution, relative
inlet imbalance stayed below 1.72e−5 and geometric deposition matched
integrated panel uptake to within 2e−15 of initial volume.

This is early evolution of symmetric, single-valued graphs. It does not
establish behavior at contact, overhangs, dendritic branching, transverse
mixing or three-dimensional pinch-off.
