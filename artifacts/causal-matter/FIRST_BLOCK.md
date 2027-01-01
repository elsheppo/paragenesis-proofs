# A sharp limit on the first time jump

**What fails.** Suppose we are handed the *exact answer* at the end of the first interval. Can we certify that whole interval cheaply using the two endpoints? For the quadratic check developed here the answer is no at fixed positive duration. In fact it can be easier to certify a less accurate endpoint. This is a limitation of the certificate. It gives no general lower bound on simulation, and no new physical instability.

## Statement

Use the [frozen law](MINERAL.md) and the [signed check](SIGNED.md) with its 2 to 2000 range of fixed mineral weights. Consider a clean specimen, a fixed first exposure of duration in (0,1], and a fixed positive concentration of at least one reactive species on one entire quadrant. Other inputs are arbitrary within the law. Let n grow through even integers. Keep the original step δ and test a first block k steps long, of duration H=kδ. A proposal must have all three liquid fields in cells and connected baths inside [−10⁻¹²,1.023] at both ends, mineral in [0,1/4], and the correct initial state. The error test uses E=T=0 initially, any valid nonnegative trial radius R, and requires E′≤R and max(E′,T′)<0.0022. These are real-arithmetic statements, using the implemented analytic bracket or the sufficient corner tests. They exclude an ideal optimizer over attainable Jacobians. They concern possible witnesses, without requiring a particular stage solver or trial-selection policy to find them.

| Allowed endpoint | Largest certifiable first duration up to constant factors |
|---|---|
| Exact endpoint, original test | n⁻⁴ᐟ³ (log n)¹ᐟ³ |
| Exact endpoint, with the physical cap below | n⁻⁴ᐟ³ (log n)¹ᐟ³ |
| Any admissible endpoint, original test | n⁻¹ |
| Any admissible endpoint, with the physical cap | n⁻¹ᐟ² |

The **physical cap** replaces the pointwise liquid discrepancy L in the reaction estimates by min(L,M+√2·1.023), with M the bound on the virtual liquid norm at the cell. This is an immediate triangle inequality using the true liquid range. The first two blinded solvers use the original estimate. The third uses the cap and additional refinements addressed below. Constants can be large. These powers are asymptotic descriptions of the first block alone. Most work in the pilot happens after this initial adjustment.

## A computable obstruction at any n

Use A as the initially supplied component, interchanging A and B if necessary. Use disjoint inward normal edges from cells on that quadrant to the next layer, excluding the other outer faces. There are Θ(n²) such edges. Write |·|ₙ for the norm of edge values with weights 1/n. Write J for the jump, h₀,h₁ for endpoint harmonic means, b for the A bend, y for its proposed end and d for its discrete defect. The initial bulk jump is zero and ‖J f₀‖ₙ ≥ c/√n because the initial film flux yields order 1/n at each surface cell and zero on the next layer. On all these edges h₀≥0.15 and 0<h₁≤h₀.

Evaluate the signed flux remainder divided by θ at u=0 by continuity. Its magnitude is
\[
 |h_0 J b-(h_1-h_0)J y|.
\]
Both the signed interval and the old absolute bound cover it. This remains true for the monitor's continuum enclosure even though the old discrete indices may miss the extremum. With price ≥1/2 and lower face mobility ≤h₀, √S dominates the norm of these values with weights 1/(32 n h₀). For k>1 set v=1−1/k. Since v b = k f₀−(y−x)+k d, define
\[
 W=\frac1v\left(\sum_e\frac{h_0}{32n}(k|Jf_0|-1.024)_+^2\right)^{1/2}.
\]
Indeed the coefficient multiplying J y in v times the displayed remainder is −(h₀/k + v h₁), of magnitude at most h₀. Disjointness gives ‖J d‖ₙ ≤ √2 nD. Therefore
\[
 \sqrt S +\frac{n}{4v}\,kD\ \ge W,\qquad
 E'\ \ge W \min\left\{\sqrt{5 H A_k},4v/n\right\}.
\]
Here Aₖ is the positive temporal mean from [the block bound](ACTIVE_BOUND.md). This lower bound holds **for every proposed endpoint** and is computable from f₀ alone, however y was produced. If nH is sufficiently large then W ≥ c H n³ᐟ² and E′ ≥ c H √n. Thus H=O(n⁻¹ᐟ²).

### Why the uncapped estimate has a smaller window

If nH grows without bound then R≥E′ and L≥n³ᐟ²R diverges. At the clean end the nominal free fraction is one. The secant test becomes ambiguous, its upper ratio is one and its skew bound is at least 0.71·32 L. The analytic gain bracket therefore exceeds c L. The small-sum corner A of the Schur rectangle is ≤−c L since the initial post-transport concentrations are O(1/n). In the notation of the block proof the liquid condition is
\[
 U=s+2A-\delta(2+w)A^2/2-(r_* A+2C)^2/(2G)\ge0.
\]
It too requires s≥c L. Either upper bound used by the test implies s≥c n³ᐟ² E′. Since E′ is bounded, δ times this *lower bound* tends to zero. The final multiplier Q and average geometric sum Hₖ/k are at least c exp(c H n³ᐟ² E′), using the last half of the terms. Retaining this factor in the previous inequality yields
\[
 X e^{-cX}\ge c'(nH)^2,\qquad X=H n^{3/2}E'.
\]
The left side is bounded. Consequently H=O(1/n).

### Matching admissible proposals

Take y=x, an unchanged, conservative proposal. It is used here as a mathematical witness only. There is no bend or flux interpolation error and V=0. D and Dₜ are O(n⁻³ᐟ²) since only O(n²) surface cells change by O(1/n) in f₀ and bath changes are O(δ). Both β bounds are O(1) since there are no interior jumps and film mobility is O(1/n). With the cap and a fixed R=0.0022 the local growth bound s is O(1). Choose H≈c/√n and take c sufficiently small. Both errors are O(c) and the radius closes. Without the cap take H≈c/n and R=1/√n. Then L=O(n), s=O(n) from the analytic bracket and the errors are at most C c exp(Cc)/√n. These witnesses match the respective orders. Rounding to whole fine steps preserves the orders.

## The exact endpoint faces a stricter limit

The proof needs an estimate on the last true increment f₁. It cannot assume the diffusivity stays fixed through deposition. The following argument treats both reacting liquids, including baths, as a pair uⱼ in the volume norm. The passive estimate follows by omitting reaction. Write Lⱼ for the positive diffusion operator, Pⱼ=I−δLⱼ, qⱼ=Pⱼuⱼ, rⱼ=(uⱼ₊₁−uⱼ)/δ=−Lⱼuⱼ+Rⱼ. For this paragraph Rⱼ is the bounded signed liquid reaction rate. To evaluate f₁, extend the same baths by one formal step. Use C for different constants independent of n and k.

1. **Energy.** The quadratic form of Lⱼ is the sum of squared jumps times conductance, including film links. Here δ‖Lⱼ‖≤1.2 by the row sums. Mineral increments are O(δ), the mobility has a strictly positive floor, and every face conductance changes by a relative O(δ). Expanding ‖Pⱼuⱼ+δRⱼ‖² in the Lⱼ form dissipates at least 0.8δ‖Lⱼuⱼ‖² before adding reaction. The cross term is at most 2δ‖Lⱼuⱼ‖‖Rⱼ‖ and the last term at most 1.2δ‖Rⱼ‖². Absorb part of the dissipation by Young's inequality and change forms. For Eⱼ=⟨uⱼ,Lⱼuⱼ⟩ this gives Eⱼ₊₁+cδ‖rⱼ‖²≤(1+Cδ)Eⱼ+Cδ. Initial energy is bounded by the total film conductance. All energies are uniformly bounded.
2. **Sharp startup estimate.** Put I=Σⱼ<ₖ δ‖rⱼ‖², v=uₖ−u₀ and B=⟨v,Lₖv⟩. Sum the energy inequality and expand Eₖ. Changing the form on u₀ costs O(H). Thus I+B ≤ C(H+|⟨v,Lₖu₀⟩|). Only film edges occur in this last term. The squared surface norm of v with weights 1/n² is bounded by C(‖v‖²+‖v‖√B). Along each inward column telescope v₁²−vⱼ², average the comparison index and use Cauchy–Schwarz with the mobility floor. Repeat for each face. The bath part costs C‖v‖. Since ‖v‖≤√(HI), this gives
   \[
   I+B \le C\left(H+\sqrt{HI}+H^{1/4}(IB)^{1/4}\right)\le C'\sqrt H+(I+B)/2 .
   \]
3. **Rate at the endpoint.** The pre-reaction difference divided by δ is Pⱼ₊₁rⱼ−(Lⱼ₊₁−Lⱼ)uⱼ. By the face duality estimate its squared norm is at most ‖rⱼ‖²+Cδ Eⱼ. Indeed the relative conductance change squared divided by δ costs O(δ). The reaction is Lipschitz over the bounded range even at the kink, and mineral changes by O(δ). Therefore ‖rⱼ₊₁‖²≤(1+Cδ)‖rⱼ‖²+Cδ. Choose an index below k with ‖rⱼ‖²≤I/H and propagate to k. This proves ‖f₁‖≤Cδ H⁻¹ᐟ⁴.

For k→∞, ‖J f₁‖ₙ ≤ C n δ H⁻¹ᐟ⁴ = o(n⁻¹ᐟ²). In particular ‖J b‖ₙ ≥ c k/√n. The first obstruction then gives √S ≥ c k/√n − C√n. If nH→∞ the bound fails. Hence nH stays bounded on accepted sequences.

To sharpen this conclusion even when nH is small, use the energy estimate ‖J y‖ₙ≤C and |h₁−h₀|≤C H. Their product is negligible relative to k/√n. Thus √S ≥ c k/√n. Some inward edge has |J b|≥c k/n≥c nH. The code uses the absolute bend in the force, so max β≥c n⁴H². The conductivity, secant factor and prices have strictly positive lower bounds. At that cell the capped weight w≤2000 and the lower C corner in the reaction test is bounded by the clean starting product. Both the analytic bracket and the Schur gap require s≥c n⁴H²−C whenever this is positive. We already know nH is bounded, so δ times the positive part of this lower bound is bounded. Hence
\[
 E'\ge c (nH)^{3/2}\exp(c n^4H^3-C H).
\]
A bounded result implies n⁴H³=O(log n). Bounded k already satisfies the conclusion.

### Matching exact endpoint

Choose H≈c n⁻⁴ᐟ³(log n)¹ᐟ³. Initially both species in the cells are at most C n(H+δ) through the extra step by the maximum principle and the O(n) maximum input rate. This bound closes by induction for large n since it puts the product below saturation. Thus mineral remains zero during this **shrinking** interval, even when both reactants enter. The upper bound above made no such assumption. The diffusion matrix is constant on this interval. Contraction and commutation give f₁=Pᵏf₀, ‖f₁‖∞≤C/n and ‖f₁‖ in the face energy norm ≤C/√n. The initial energy estimate for f₀ follows by counting the affected surface and film edges.

For both liquids and tracer the bend is O(nH), √S and √Sₜ are O(k/√n), β and βₜ are O(1+n⁴H²), and k(D+Dₜ)≤C H√n. The virtual product stays below saturation, so V=0. With the physical cap and fixed R the analytic growth estimate is O(1+n⁴H²). Without the cap set R=n⁻¹ᐟ⁴. Then δβ=o(1), δS=O(nH²)=o(R²) and L=O(n⁵ᐟ⁴). The extra O(L+δL²) in the growth estimate contributes o(1) to the log multiplier. In both cases
\[
 E'\le C n^{C'c^3}\left((nH)^{3/2}+H\sqrt n\right)=o(n^{-1/4})
\]
for sufficiently small c. The tracer bound gains at most another O(√log n) factor. The trial closes, proving the matching power.

## Reproduce the finite obstruction

[The Rust attack](examples/boundary_block.rs) passes genuinely evolved exact-to-roundoff endpoints and stationary proposals to the monitor. The [table](evidence/boundary_block.tsv) reports both lower bounds in E units before the √20 readout multiplier. Infinity in the monitor is a refusal, never evidence of physical explosion. At side 32 and duration 0.05, occupancy reaches about 0.028. Before using a single interior time sample or knowing the proposed endpoint the first bound already exceeds 0.52, against a budget of 0.0022. Using the full reference endpoint raises the lower bound to 0.886. This explains why the first steps after a change of supply deserve different treatment.

## Does joint cancellation evade this limit?

The [third monitor](STRIDE.md) uses the physical cap, sharper spatial time weights and a competing signed chemistry estimate. The two capped exponents above survive these changes. As above, the asymptotic result extends the real-arithmetic formulas to arbitrary even n, independent of the CLI size limit and the actual proposal schedule. A lower bound on D alone would no longer suffice because a signed reaction error can cancel part of the defect.

Project onto the conserved combination A+mineral. Write \(\bar d_m\) for the constant defect before adding the bend clipping correction. The correction has mean zero over j=0,…,k−1. At every old point
\[
 (d_a+e)^2+w(d_m-e)^2\ \ge\ (2/3)(d_a+d_m)^2 .
\]
Use Jensen and the fact that both geometric sums are at least k. Both additive branches in the new monitor therefore cost at least \(k\sqrt{2/3}\|d_a+\bar d_m\|\) on the cells. The mineral endpoint jump is at most 1/4. The endpoint transport is convex and inputs are in the stated box. The range of the reaction rate has width below 34, including the small negative tolerance on proposed liquids. Thus on each disjoint edge
\[
 |J k\bar d_m|\le 1/4+34H.
\]
Replace 1.024 in W by \(1.274+34H\) and \(4v/n\) by \(4v\sqrt{2/3}/n\) in the minimum. The same proof now gives the all-endpoint obstruction. The new spatial multiplier is at least one and at least Q, so the exact-endpoint lower bound keeps an exponential with a possibly smaller constant in its exponent. The Bernstein secant bound is bounded above and away from zero uniformly because of the positive mobility floor. The analytic bracket and positive Schur gap still require the same order of growth when β is large. The old matching proposals use only the upper estimate from the unsigned additive branch, which is still available. This proves both capped powers under the same hypotheses as above.

The [second table](evidence/boundary_joint.tsv) is generated with the same command and the additional flag `--joint`. For the 32³ example at 0.05 the new all-endpoint floor is 0.3231, the exact-endpoint spatial floor is still 0.8863, and the allowed radius is 0.0022. The measurements use the real model update in binary64. This obstruction is to these particular tests on a first jump, with no lower bound on a method using a different path or evidence.
