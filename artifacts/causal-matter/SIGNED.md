# Signed face errors and the cost of resolving a refill

This calculation supplements [the block proof](ACTIVE_BOUND.md). It changes the estimate of interpolation error at a face. It leaves the split map, comparison targets, chemistry inequality, measurement scale and fallback rule intact.

## Keep the sign until the face is assembled

For any time-dependent quantity F with chord F̄ let F̂ = (F−F̄)/θ and use limits at θ=0. Put U=1−4Xₘ, so U=Ū−4θBₘ. Expanding the cube gives the identity
\[
 \widehat D=-0.99g\left[(\Delta U)^2(U_0+U_1+\bar U)
              +4B_m(U^2+U\bar U+\bar U^2)\right].
\]
Use signed intervals with the same bounds on U as before. For two mobilities X,Y and H=2XY/(X+Y),
\[
 \begin{split}
 \widehat H={}&2\left[
 \frac{Y}{X+Y}\frac{\bar Y}{\bar X+\bar Y}\widehat X+
 \frac{X}{X+Y}\frac{\bar X}{\bar X+\bar Y}\widehat Y\right]\\
 &+\frac{2(X_0Y_1-X_1Y_0)^2}
 {(X_0+Y_0)(X_1+Y_1)(\bar X+\bar Y)} .
 \end{split}
\]
Subtract the harmonic mean of the chords first, then subtract the chord of harmonic means. The positive denominators allow ordinary interval products. Ratios of affine chords attain extrema at endpoints. For each liquid with jump J the required remainder divided by θ is exactly
\[
 H J B + \widehat H\,\overline{J X_{\rm liquid}}
       -\Delta H\,\Delta(J X_{\rm liquid}).
\]
Take the larger absolute endpoint of the resulting interval and cap it by the unsigned bound Uₑ from the earlier proof. Both bound the same expression. Use the existing face price λₑ inside the sum, giving S=Σ λₑ Uₑ²/(16 n H⁻). Each face contributes once to this sum. Both cells still pay for the uncertainty in the mineral affecting that face.

A [Rust test](examples/active/signed.rs) includes 20,000 randomized edges with 15 interior sample times, thin films, extreme bends and changing signs. It can expose errors in the algebra. It cannot replace the identities. The [CUDA implementation](scripts/signed.cuh) uses independent row evaluation and reduction. Binary64 calculations have no outward rounding claim.

## A conditional complexity bound

This is a **sufficient condition** for an alternative geometric time schedule. It identifies which regularity would make skipped work scale on a fixed physical domain. The measured policies have different schedules. No smoothness of unseen fine trajectories is assumed here, and no theorem says the proposed stages always pass the conditions.

Consider a bounded number of exposures of fixed positive durations. Let a be the elapsed time within one exposure and h the physical length of a proposed block. For a parameter ε take single steps while a<2δ/ε, then k≈εa/δ, at least one, truncated at the exposure end. This restarts the spacing at each renewal, retaining the specimen error. Monitor even the single steps if their entry is approximate. Pick a fixed trial bound, not the finite pilot's retry policy. For the following result use the physical cap in [the first-block note](FIRST_BLOCK.md).

Here are sufficient uniform conditions on the **proposed** path for every nonsingle block, with constants independent of n and ε. Keep each cell weight fixed in [2,2000] throughout, including renewals.

* The endpoint ranges pass. All proposed endpoint liquid jumps at internal faces are at most C/n. Film jumps can be order one.
* Write f=F−I for the original split increment including internal-stage clipping. For the starting endpoint, the intermediate recurrence stages and the projected end, the maximum absolute rate |f|/δ is at most C/√a. Rates at stages and end differ from the starting rate by at most Cε/√a in maximum norm. It suffices to bound the latter quantity as a volume norm for the internal stages if the endpoint bounds are still pointwise and the endpoint change bound below holds in maximum norm.
* At every single step, including a truncated final remainder, require the same interior jump condition and validity at both endpoints. The proposal equals one original update with no projection correction. These conditions include any early interval after a renewal. Keep weights between 2 and 2000.

The initial growth estimate needs a discrete consistency lemma. Use the [stage coefficients](examples/active/stage.rs) with effective starting displacement zero, first stage x+f(x) and s=⌈√(3.2k)⌉. Unroll the recurrence with second-kind Chebyshev polynomials U to obtain for the raw endpoint
\[
 Y_s-x=k f(x)+\sum_{i=1}^{s-1}
   \frac{2d b_s U_{s-1-i}(w)}{b_i}\,[f(Y_i)-f(x)] .
\]
The coefficient for a constant increment follows by differentiating the scalar stability polynomial at zero. The correction weights are positive and sum to O(k). In detail, w=1+2/s², so Uⱼ₋₁(w)≤2j for 1≤j≤s, by the hyperbolic formula and s arcosh(w)≤2. Hence j²≤T′ⱼ(w)≤2j². Also T″ⱼ(w)≥T″ⱼ(1)=j²(j²−1)/3 by the nonnegative Taylor coefficients at one. Thus bᵢ≥1/16 for i≥2, 1/b₁=d≤2 and d bₛ=k/T′ₛ(w)≤k/s². This gives the bound 32k.

It follows that the raw endpoint differs from x+k f(x) by O(h ε/√a) in volume norm. The extrapolated mineral xₘ+k fₘ(x) lies in range for small h under the stated endpoint bounds. Indeed the rate uses a bounded product and precipitation and dissolution are capacity limited. Projection therefore changes this estimate only by a constant factor. The chord defect after projection satisfies D/δ and Dₜ/δ ≤ Cε/√a, including the bend clipping term. All bends are O(ε²√a) pointwise before and after clipping. Endpoint changes are O(ε√a), as follows from the same unrolling with the pointwise rate assumption. With volume-only bounds on intermediate stages, assume this last endpoint change bound separately. Consequently V≤Cε√a even with a branch crossing, since the kink cost is at most the change in the product.

At interior faces, |J B|≤C ε²√a, |ΔH|≤Cε√a, and the curvature coefficient of H is O(ε²). In the face sum the square root costs a factor n on interior amplitudes. The chord jumps and differences of jumps cost O(1/n). For film faces H=O(1/n), its cell derivative is O(1/n²) and H⁻≥c/n. The film has zero bend. Its derivative and the harmonic chord gap give Ĥ=O(ε²/n²). The square root also costs at most O(n) on film amplitudes. This proves
\[
 \sqrt S+\sqrt{S_t}\le C(n\varepsilon^2+\varepsilon).
\]
Both β bounds are O(1) whenever nε²≤1. The fixed conductivity floor makes all secant factors bounded even using the entire admissible mineral range. The capped local L and bounded weights then imply a common s in the matrix inequality bounded independently of n. Here s denotes the growth estimate, distinct from stage count. For a single fine step the interpolation terms in the final error update vanish. The code also uses a bend to bound β on single steps. In that case bounded starting and ending jumps and δ=O(n⁻²) give liquid increments O(1/n) at cells and O(δ) at baths, so the same β bound holds.

The product of growth multipliers is bounded on the physical horizon. The squared face charges add under a square root and the other defects sum linearly. Since \(h/\sqrt a\le\sqrt{1+C\varepsilon}\int_a^{a+h} t^{-1/2}dt\) on each graded segment, the global E and T bounds are at most C(nε²+ε). Bath replacement does not increase these norms. Take ε=c/√n with small c to close the constant trial and reach the prescribed tolerance for all sufficiently fine grids. The total number of proposal stages per exposure is
\[
 O(\varepsilon^{-1} + n/\sqrt{\varepsilon})=O(n^{5/4}).
\]
Indeed there are O(1/ε) steps or blocks per doubling of elapsed age and the square roots of their lengths sum as a geometric series. Monitors cost O(ε⁻¹ log n) full passes. Thus the **conditional** work is O(n¹⁷ᐟ⁴) against Θ(n⁵), with Θ(n³) storage. If n|J B|≤Cε throughout the interior on nonsingle blocks, √S and √Sₜ are O(ε) and a small fixed ε suffices, giving O(n⁴). The result makes no claim of avoiding spatial allocation. Singular gradients at patch boundaries, diverging stage rates or excessive refill shocks can invalidate the hypotheses. The [startup obstruction](FIRST_BLOCK.md) explains why simply taking fixed physical steps from the first instant fails.
