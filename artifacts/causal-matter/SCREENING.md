# When can the growing wall be collapsed to one Robin length?

For a fixed periodic trench wall, calibrating one length at a distance of half
a period predicts mean uptake at two periods within **0.00459%** across 18
cases. Move the supply to 0.05 periods and the worst error rises to **20.3%**.
A small matrix of harmonic responses recovers the near-field behavior. The
number of modes can be chosen before seeing the new flux.

Run from this crate. The first command prints one TSV row per case to stdout.

```sh
cargo +1.95.0 run --release --offline --example screening
cargo +1.95.0 test --release --offline --example screening
```

## What was measured

Use the period as length unit, diffusivity one, steady Laplace diffusion, and
a uniform source of concentration one at height H above the crest. Each
period has a rectangular groove of opening w and depth d. All solid surfaces
satisfy outward-fluid Robin loss `-∂ₙc = k c` with `k = 1/ℓ`. This is a 2D
cross-section, also valid for a translationally invariant extrusion. The flat
reference plane always passes through the crests. It stays fixed during
calibration, so the fit cannot separately identify an offset and a reaction
length.

At H₀ = 0.5 measure the supply flux J per period. Compare with a flat wall
`J_flat = 1/(H + ℓ)` and the area approximation `ℓ_area = ℓ/(1 + 2d)`.
Fit `ℓ_eff = 1/J − H₀` separately for each geometry and chemistry. Predict new
flux as `1/(H + ℓ_eff)` without fitting again. The sweep crosses w in
{0.25, 0.75}, d in {0.125, 1, 4}, and ℓ in {0.01, 1, 100}. Errors in the
TSV are fractions `prediction / direct − 1`. Changes between resolutions
and flux imbalances are absolute relative differences.

| w | d | ℓ | J / J_flat | Area prediction error | ℓ_eff |
|---:|---:|---:|---:|---:|---:|
| 0.25 | 0.125 | 100 | 1.24746 | +0.0794% | 80.06391 |
| 0.25 | 4 | 1 | 1.23344 | +99.00% | 0.71611 |
| 0.25 | 4 | 0.01 | 0.97932 | +3.923% | 0.02077 |
| 0.75 | 4 | 0.01 | 0.83012 | +22.60% | 0.11437 |

The last two walls share area 9 and centered RMS height
`d sqrt(w(1−w))`, yet the narrower trench takes up 18.0% more solute.
Their mean heights differ. Area and centered height variance alone miss the
change in transport. Also, at w = 0.25 and ℓ = 1, deepening the groove from
1 to 4 triples area while uptake increases only 0.085%. A wall can therefore
have extensive unresolved surface and little additional influence on the
mean flux.

## Direct solve without a fluid grid

By symmetry take x from 0 at the groove center to 1/2 at the crest center.
Represent the concentration at y = 0 by cosine coefficients a with
frequencies `p_i = 2πi`. In the groove of half-width `b = w/2`, the
horizontal eigenfunctions are `cos(qx)`, with `q tan(qb) = k` at the side.
For each q the floor Robin condition gives a vertical profile proportional
to `cosh(q(y+d)) + (k/q) sinh(q(y+d))`. Its logarithmic derivative at
the mouth is

```text
Y(q) = (q tanh(qd) + k) / (1 + (k/q) tanh(qd)).
```

Project the trace onto these modes by analytic cosine integrals. Each mode
contributes its positive Y times the outer product of its overlaps divided
by its squared norm. Add the crest Robin integral to obtain the symmetric
wall matrix W on the half-period. The upper slab adds a diagonal matrix U
with `U₀ = 1/(2H)` and `Uᵢ = pᵢ coth(pᵢ H)/4` for i > 0. Solve
`(W + U)a = U₀ e₀`. The measured supply `J = (1 − a₀)/H` is checked against
separate integrals of k c on the crest, sides and floor.

## Choosing how much to keep

Retain m modes including the mean. Eliminate all i ≥ m by Schur complement
using their upper-slab diagonal at H₀. On a new query only update the first
m diagonal terms for H. With m = 1 this gives exactly the fitted length.
With m > 1 the additional coefficients come from the resolved operator,
so a single measurement of J does not suffice to construct them.

| m | Stored symmetric entries | Worst relative flux error at H = 0.05 |
|---:|---:|---:|
| 1 | 1 | 20.30% |
| 2 | 3 | 1.847% |
| 5 | 15 | 0.03824% |
| 9 | 45 | 0.000664% |
| 13 | 91 | 0.0000193% |

A conservative bound follows by minimizing the full-period energy

```text
E_H(a) = (1 − a₀)²/H + 2 aᵀ W a + 2 Σ_{i>0} Uᵢ(H) aᵢ².
```

Substitution of the stationarity equation gives `min E_H = J`. All terms
are nonnegative. For i ≥ m the ratio `Uᵢ(H₀)/Uᵢ(H)` differs from one by at
most `η = 2/(exp(4πm min(H,H₀)) − 1)`, since coth decreases toward one.
Freezing those terms thus perturbs the energy by at most η times itself
for every trace. Taking minima bounds the relative error in J by η as
well. To target tolerance ε, retain at least

```text
m = ceil(log(1 + 2/ε) / (4π min(H,H₀))).
```

At H = 0.05, H₀ = 0.5, ε = 0.001 this selects 13 modes. The tests also
check the bound on three other geometries, five supply heights and three
tolerances. If the bound asks for more modes than available, the finite
reference can be kept in full. As supply approaches the interface, the
required order grows.

## Numerical checks and limits

* The flat case agrees within 1e−11 relative. A separate zero-depth test
  retains mode conversion through an artificial mouth and checks both
  uptake and floor share within 1e−6.
* Maximum relative flux imbalance was 9.75e−13. At calibration the largest
  relative uptake changes across 64 → 128 → 256 upper modes were 2.603e−5
  then 1.021e−5, with twice as many groove modes. The latter change across
  all three heights was at most 1.274e−5. Holding the upper order at 256
  and doubling the groove order from 512 to 1024 at calibration changed
  uptake by at most 2.336e−7.
* The table and energy bound compare compression with the same finite
  256-mode reference. Numerical convergence of that reference is a
  separate uncertainty. Neither controls pointwise tip flux, moving
  growth fronts or pinch-off probabilities. A different exterior geometry,
  nonuniform forcing or time-dependent transport needs its own analysis.
  This experiment calibrates a static wall response independently of the
  stochastic walk solver.
