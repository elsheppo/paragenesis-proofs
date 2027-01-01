# A clean cube can retain 23 continuous degrees of freedom at equal inventory

A collection of stationary states can encode more information than is reachable by preparing a sample from clean water. Here is a reachability test for [the frozen law](MINERAL.md). All exposures use the actual finite external baths. No external controller reads or reacts to the interior.

## Statement

Fix one even mesh and the positive rank condition below. Work in the real-arithmetic finite volume law with the sampled substrate values treated as fixed physical data. There is a compact 23-dimensional patch of histories prepared from the clean initial state by finite exposures. The total of each conserved constituent in the specimen is **exactly the same** on every history when we close it. At infinite closed rest the entire dissolved concentrations, total solid and histogram of the dissolved phase agree. The spatial deposit remains distinguishable from outside. On this patch, preserving the vector of 24 spent tracer levels of one public probe to worst-case absolute accuracy ε requires and suffices to retain

~~~text
23 log₂(1/ε) + O(1) bits,   ε → 0.
~~~

The same asymptotics hold after any sufficiently long fixed number of closed steps, with constants uniform in that number. Public data are the model, mesh, patch, wait and measurement protocol. No preparation-specific input may bypass the message. This is a deterministic worst-case result for these observations, including any query order. A repeatable generator may store the quantized coordinates and run physics for a representative. The theorem charges only message length. It gives no upper bound on the price of solving or learning the response, and no positive lower bound at a specified macroscopic ε.

## Linear response of a reachable write

Let S = 0.15, a=b=s, and take a legal one-step duration δ equal to the inverse of the least power of two at or above 10n²+256, as in the [table](evidence/reach.tsv). First start from uniform s=S, no solid or tracer. The finite warm-up is justified below. Supply s=S+zₚ/Fₚ in bath p for one step with all zₚ small and positive. Define

~~~text
h=1/n,    Kᵢ=1/(1/8+h/(2gᵢ)),    Fₚ=Σᵢ∈ₚ Kᵢ,
Vᵢₚ=1{i touches p} Kᵢ/Fₚ,    Wᵢ=(0.99×3/0.25) Kᵢ h/(2gᵢ).
~~~

Use every patch, including all incident contributions at corner cells. The first transport step adds δVz/h to the liquid. Its total addition is δh²Σzₚ. Reaction moves a fraction α=9.6δ of an infinitesimal excess to the solid. After this exposure isolate the cube. Write P=I−δL for the reflecting transport operator on clean material. The linearized closed step transports excess by P and leaves a fraction 1−α in liquid. The derivative of P with respect to the solid has zero action on the uniform base solution. The accumulated derivative of the solid at infinite rest is

~~~text
(δ/h) α Σⱼ≥0 [(1−α)P]ʲ V = (δ/h) B V,
B = [I + (1/9.6 − δ)L]⁻¹ .
~~~

Use one new exposure of length δ with s=S and tracer 1 on every bath. Tracer starts at zero inside the cube. The normalized uptake yₚ is δh²/0.05 times the sum of boundary coefficients on patch p evaluated at the pre-probe mineral. It equals one minus final bath concentration. At m=0, −K′ᵢ/Kᵢ=Wᵢ. Therefore the derivative of the vector yₚ/Fₚ is the negative scalar δ²h/0.05 times

~~~text
H = Vᵀ diag(W) B V.
~~~

**Rank test.** It suffices for the symmetric part of H to be strictly positive definite. This condition is stronger than nonsingularity. At n=4 the test even holds for arbitrary allowed substrate values. Every patch has a distinct non-edge cell, so V has independent columns. The eigenvalues of B lie in [1/21,1] by the row bound for L. For any vector v, vᵀBv ≥ (2√21/22) ‖v‖ ‖Bv‖ by expanding (B−I/21)(I−B) ≥ 0 and using the arithmetic-geometric mean inequality. Since Wᵢ = 11.88/(1+gᵢ) here, ‖diag(W)−8I‖ < 2.34. The positive 8B term dominates the perturbation.

## Why the derivative and finite warm-up are legitimate

For nonnegative liquid excess e=s−S starting close to zero and m near zero, use the precipitation branch of the reaction, including its polynomial continuation at zero. The closed map has the form

~~~text
e′ = A(e,m)e,     m′ = m + D(e,m)e.
~~~

The matrices are smooth in a neighborhood for this fixed mesh. At the origin A=(1−α)P contracts in maximum norm. Choose a smaller neighborhood with both ‖A‖ and the e derivative of e′ bounded by ρ<1. Thus e decays geometrically, and total movement of m stays within a constant times ‖e₀‖. To check the derivative limit, write uⱼ and vⱼ for the norms of arbitrary first variations of e and m. With one local constant K,

~~~text
uⱼ₊₁ ≤ ρuⱼ + K ‖eⱼ‖ vⱼ,
‖Δ(variation of m)ⱼ‖ ≤ K(uⱼ + ‖eⱼ‖ vⱼ).
~~~

Sum the first inequality to bound Σuⱼ by (u₀+KΣ‖eⱼ‖ sup vⱼ)/(1−ρ). Substitute into the second. Shrink ‖e₀‖ until the coefficient of sup vⱼ is below 1/2, working on arbitrary finite prefixes. Then v is uniformly bounded and uⱼ is bounded by a constant times (j+1)ρ^(j−1). The derivatives converge uniformly, so the limiting deposit is C¹ on the continued branch. From the saturated start every actual step stays on that branch. The derivative at the origin is the one-sided derivative computed above.

Choose a small closed box strictly inside the positive z orthant so the Jacobian remains close to its full-rank limit. After finitely many closed steps every cell has strictly positive excess throughout the box, since all graph weights are positive on edges and the diagonal is positive. Before that time, cells already reached at the transport stage have strictly positive excess there. Unreached cells are independent of z and have zero derivative with respect to z.

Replace the initial saturated liquid by repeated finite all-S baths starting from clean. Each one-step pulse has a fresh bath. Deficits remain nonnegative and no mineral forms. The open connected averaging matrix on the liquid loses strictly positive weight at the boundary. A fixed power has every row sum below one, proving convergence to uniform S. During the finite prefix of the write and closed steps, sufficiently warm initial states retain the strict signs on reached cells, uniformly on the box. On unreached cells the evolution still has zero derivative with respect to the write. Thus both the finite-prefix state and its z derivative approach the ideal values uniformly. Thereafter use the contracting neighborhood just proved. This yields a finite warm-up for which the limiting and all sufficiently late response Jacobians remain uniformly close to the full-rank matrix. We may require S < U < S+0.25 by choosing warm-up error sufficiently small.

The write's incremental mass over an all-S write on the same warmed state is still exactly δh²Σzₚ because the pre-write state is common, mineral-free and the transport is simultaneous. Intersect the box with a constant-sum hyperplane through its center. Every history in this 23-dimensional patch has the same totals. By [the isolation theorem](AFTER.md), the limiting total mineral is U−S and the limiting liquids are identical. Uniform closeness to one invertible matrix bounds all chords above and below by constant multiples of their lengths, by integration on line segments. A packing of the patch at sufficiently large constant times ε has order ε^(−23) points separated by more than 2ε in observed maximum norm. They require different messages. A grid at sufficiently small constant times ε gives a matching upper bound by selecting an in-patch representative for each occupied box. This proves the bit law.

## Numerical certificate and limits

[The Rust check](examples/reach.rs) uses outward intervals for every certificate operation, with exact dyadic input values gᵢ and integer ratios for chemical constants. An untrusted floating solver proposes each inverse column. For M=I+(1/9.6−δ)L, the maximum principle gives M⁻¹ ≥ 0 and M⁻¹1=1. Thus a maximum residual bound encloses every component of the column error. Recompute the residual in intervals, widen the solution, contract with the interval measurement weights, then test positive pivots of the symmetrized matrix minus a positive shift using interval Schur complements. A positive shift certifies all 24 directions. Read the shifts as round-tripping binary64 values (multiples of 2⁻³⁰). They are conservative lower bounds. The printed residual column is rounded for display.

This check concerns the analytic derivative, not the nonlinear floating-point trajectory. The one-step physical write and read shrink with mesh size. [The fixed-duration version](DURATION.md) removes that restriction. The result is pointwise in resolution and small tolerance. The [fixed-duration experiment](examples/imprint.rs) is separate. Its large numerical margins are not consequences of this rank proof.
