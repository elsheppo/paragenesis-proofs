# Skipping time steps before precipitation

[The heat solver](examples/skip/heat.rs) predicts the 76 observables in
[SKIP_PROTOCOL.md](SKIP_PROTOCOL.md) from a clean specimen. It uses the
same grid, finite reservoirs, bath replacements and Euler step count as
[the discrete law](MINERAL.md). Its error certificate covers real arithmetic.
Tests compare the floating implementation with the full update separately.

## Excluding chemistry

When the solid is zero, transport followed by a cell product ab ≤ K = 0.0225
leaves the solid zero. Transport of each species is then the same linear
map P on the cells and connected baths. All rows are convex averages.
One of the following sufficient tests must apply.

* Both bath reactants stay at or below 0.15, or there is a common r > 0
  with r a + b/r ≤ q = 0.3 − 10⁻¹² for every feed. The latter test
  intersects the intervals given by a r² − q r + b ≤ 0. Either constraint
  survives convex averaging and bath replacement. In the linear test,
  4ab ≤ (r a + b/r)².
* Let A and B be the two largest concentrations taken separately over
  all feeds. Starting clean, every cell satisfies a ≤ uA and b ≤ uB.
  The bound u starts at zero, is capped at one and grows by at most
  δ s n / (1/8 + 1/(2n)) each step. Here s counts axes with at least
  one active patch in that pulse. A cell has at most one exterior face
  per axis, each with diffusivity at most one. The bath concentrations
  never exceed A and B. Thus u²AB < K − 10⁻¹² at the end suffices for
  the entire schedule.
* For one pulse with AB ≤ 2K, the solver may first take ordinary transport
  steps. This cutoff only limits speculative work. Set c = √((K − 10⁻¹²)/(AB)).
  After each step check a ≤ cA and b ≤ cB on **all** cells touching active
  patches. The remaining cells only average old cell values already
  inside this rectangle. Once the baths enter it too, convexity protects
  the entire remaining pulse. Any cell failure restarts the full reactive
  pulse from clean and charges both computations.

Other schedules decline before allocating the mesh. These tests concern
the exact evolution. The polynomial approximation need not satisfy
cellwise positivity and is never used to certify absence of reaction.
Any passive tracer pattern is allowed.

## Approximating a pulse

Use squared norm Σᵢ vᵢ xᵢ² with vᵢ = n⁻³ for cells and vᵢ = V = 0.05
for active baths. Each face has equal and opposite mass transfers, so
vᵢ Pᵢⱼ = vⱼ Pⱼᵢ. The operator is self-adjoint and stochastic. Its spectrum
lies in [−1, 1]. Thus every Chebyshev polynomial Tⱼ(P) has operator norm
at most one, fixes constants and preserves weighted mass.

Let Sₖ be the displacement after k independent symmetric unit steps.
From E cos(Sₖ θ) = cos(θ)ᵏ and Tⱼ(cos θ) = cos(jθ),

    Pᵏ = E T_|Sₖ|(P).

Here k is the number of steps left, with the original timestep unchanged.
Keep displacements up to d and assign all omitted probability to T₀.
The resulting operator Q still has norm ≤ 1. If the omitted probability
is at most t, then ‖Q − Pᵏ‖ ≤ 2t. For one-sided binomial probabilities
pⱼ = Pr(Sₖ = j), successive ratios pⱼ₊₂/pⱼ = (k−j)/(k+j+2) decrease.
Summing a geometric majorant for both tails gives t = p_d (k−d)/(d+1)
at a degree d with the parity of k. If d = k use ordinary transport.

Compare Q on the approximate input with Pᵏ on the exact input. Q
propagates the previous error without increasing its norm. Resetting
the baths only discards error. The new error per species is at most
t √(1 + hV) for h active baths, since the exact input lies in [0,1]
and subtracting the constant 1/2 halves its norm bound. A specimen mean
has dual norm one. A bath concentration has dual norm 1/√V. Fresh baths
are exact and solid stays zero. For L pulses, choose each degree so that

    t √((1 + hV)/V) ≤ 0.008/L.

The sum of the left sides bounds every requested scalar on every pulse.
Real-arithmetic error is zero on a full restart. The certificate excludes
floating roundoff and does not cover arbitrary downstream field queries.

## Cost and checks

For fixed L and tolerance, d = O(√k). Indeed all d+1 possible displacements
between −d and d have probability at least p_d, giving t ≤ k/(d+1)².
With fixed positive durations and the first two tests, stencil work is
O(n⁴) compared with O(n⁵) for ordinary updates. Storage stays O(n³).
An explicit prefix can still cost O(n⁵) and a restart can exceed baseline.

The returned count includes n³ for one face assembly plus n³ per
prefix step, polynomial degree, ordinary step or restarted full step.
The caller counts one geometry construction and one readout per pulse.
The schedule guard scans 24L bath slots and three axis flags per pulse.
Each prefix check visits ≤ h(n²/4 + 1) cell and bath pairs. Each operator
application sweeps 3(n−1)n² interior faces and h n²/4 boundary faces
after updating its recurrence buffer. Coefficients require ≤ ⌈k/2⌉
central-probability products and ≤ ⌊k/2⌋+1 scalar terms. Polynomial
accumulation takes ≤ 1 + ⌈d/2⌉ additional vector sweeps. These vector
operations and guard checks contribute to elapsed time. Stencil counts
alone do not measure elapsed time.

Standalone checks on [public drive 4](examples/skip_ref/drives.rs) with
seed 73 compare the 76 predictions to the full solver's integrated
fluxes divided by V and the normalized inventories.

| Mesh | Returned work / n³ | Ordinary steps | Bound | Max observed error |
|---|---:|---:|---:|---:|
| 8³ | 37 | 54 | 0.005405 | 0.000820 |
| 16³ | 76 | 169 | 0.007847 | 0.001271 |
| 32³ | 201 | 630 | 0.007900 | 0.001304 |

Table errors and bounds round up. The work column excludes the caller's
geometry and readout passes. The focused tests also exercise a charged
restart with precipitation, signed transfers through switched and
reflecting patches, conservation, short exposures and negative eigenvalues.
