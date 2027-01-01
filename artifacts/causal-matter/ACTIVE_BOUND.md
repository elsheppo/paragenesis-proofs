# Paying for a block once while chemistry changes

Consider the [frozen split law](MINERAL.md) in **real arithmetic**, at its original time step δ and mesh n. The unknown is its solution after k ≥ 1 consecutive updates within a fixed exposure, with unchanged active faces and δ, including bath depletion. Evaluate the same algebraic expressions on any finite proposed liquids. Only the true concentrations must be nonnegative. The [proposer](examples/active/stage.rs) can be replaced. The theorem below needs any two proposed endpoints x,y with mineral between 0 and 1/4, and the two fine increments f₀ = F(x)−x and f₁ = F(y)−y. No computed interior fine states enter the test.

## Claim

Begin with a nonnegative bound E on the discrepancy at x for the pair of liquids and mineral, and T for tracer. Use vertex volumes μ = 1/n³ in the sample and 0.05 in baths. With wᵢ ≥ 2 fixed per cell, use
\[
 E^2\ \ge\ \|e_a\|_\mu^2+\|e_b\|_\mu^2+\sum_{\rm cells}\mu_i w_i e_{m,i}^2,
 \qquad T^2\ge\|e_t\|_\mu^2.
\]
Weights may be chosen at the first accelerated step with zero entry error. A fresh bath sets its errors to zero. It cannot erase any specimen error. A direct prefix has zero error. All computed bounds below must be finite.

Compute the block bound at the end of this note using a trial radius R ≥ E. **Accept only if the returned E′ ≤ R**. Then E′,T′ bound the endpoint discrepancies. In particular every original normalized reading is within √20 max(E′,T′). This follows from the bath volume, Cauchy–Schwarz for specimen means and 4/√2 < √20 for scaled mineral. Zero transfers are prescribed for reflecting ports. Check the required tolerance at every exposure. On failure one may return to the last exact checkpoint and pay for the full remaining calculation. This gives a deterministic alternative to sampling missed time steps.

## A path with the correct discrete endpoints

Use u=j/k, θ=u(1−u), brackets for straight interpolation, and the comparison path X = [x,y]+θB, where B=k(f₀−f₁)/2. For mineral clip B to [−(x_m+y_m),1/2−(x_m+y_m)]. The middle quadratic Bernstein coefficient is now in [0,1/4], so the whole mineral path stays in range. Subtract [f₀,f₁] from X(j+1)−X(j). The result before clipping is
\[
 d=(y-x)/k-(f_0+f_1)/2+(f_1-f_0)/(2k).
\]
Increase |dₘ| by |clip(Bₘ)−Bₘ|(1−1/k)/k. Take the corresponding norms D and Dₜ. In particular this is a **discrete** defect. The 1/k correction matters even for a perfectly smooth solution.

Let z be the straight interpolation of **post-transport, pre-reaction** endpoint liquids plus θ times the original liquid B. The transport and chemistry comparisons below are to this virtual state. No assumption of slowly changing diffusivity is required.

## Transport

Use a single oriented difference ∇ per physical face, H(p,q)=2pq/(p+q), conductance K=H/n, and p,q equal to the neighboring diffusivities (4/n on the film side). In volume coordinates let A=√(δK)∇, using **true** K, so P=I−A* A. Let rᵢ be the outgoing fraction in row i. Row Cauchy–Schwarz bounds ‖A*Av‖² by Σ(rᵢ+rⱼ)|(Av)ᵢⱼ|². Expansion gives
\[
 \|Pv\|^2 +\sum_e(2-r_i-r_j)|(Av)_e|^2\le\|v\|^2.
\]
By duality, adding a face divergence A* b to P times an error costs at most Σ |bₑ|²/(2−rᵢ−rⱼ) **in squared norm**, in addition to the old squared norm. Use price λₑ = 1/(2−rᵢ⁺−rⱼ⁺). For cells r⁺=12δn²D⁺/(1+D⁺) since every neighbor D≤1. For a bath use 48δ ≥ 40δ. Both are ≤6δn².

At cell i let v=1−4Xₘ. Enclose it in [l,h] using the two endpoint extrema extended by −max(Bₘ,0), −min(Bₘ,0), intersected with [0,1]. Extend again by ±4R/√(μᵢwᵢ) and intersect with [0,1] for the true v. A smaller weight lower bound is safe. Map both intervals through D(v)=gᵢ(0.01+0.99v³), giving nominal [A⁻,A⁺] and true [D⁻,D⁺]. Let H⁺ be H at both nominal upper ends and H⁻ at both true lower ends. For a fixed film use equal bounds. Writing H* for true H and Hₓ for H on X, the pre-reaction error is \(v=P e_{\rm liq}-A^* b\), with
\[
 b_e=\sqrt{\delta/(nH^*)}\left((H^*-H_X)\nabla X_{\rm liq}
 +H_X\nabla X_{\rm liq}-[H_0\nabla x_{\rm liq},H_1\nabla y_{\rm liq}]\right).
\]
There are two face errors.

1. **Wrong mineral.** For true and nominal conductances H*, Hₓ use the difference of reciprocals. Cauchy–Schwarz with weights 1/(2Dᵢ*) gives
\[
 (H^*-H_X)^2/H^* \le (H_X^2/2)\sum_{s=i,j}
 (D_s^*-D_{Xs})^2/(D_s^*D_{Xs}^2).
\]
When only the cell varies multiply the right side by at most Dfilm/(D⁻+Dfilm), the varying resistance's share. For each cell bound the summand by σᵢ eₘ², using the cubic secant. Divide the true v interval into four parts [z,w]. Use
\[
 \sigma_i=(3.96g_i/A^-)^2 \max_{[z,w]} (w^2+wh+h^2)^2/D(z).
\]
For each liquid let Pₑ be the larger absolute endpoint face difference, and Qₑ=|∇B|. Define βᵢ = n² σᵢ/2 times the sum over incident edges of λₑ (H⁺)² Σ(Pₑ+Qₑ/4)² with the film share where applicable. The inner sum is over a,b. Define βₜ separately. The charge for this perturbation is ≤ δ Σ μᵢ βᵢ eₘ².

2. **Interpolated flux.** A nominal D differs from the chord between endpoint D values by at most θ times
\[
 C_i=g_i(11.88h^2|B_m|+47.52\max(v_0,v_1)(y_m-x_m)^2).
\]
Use the first derivative for the bend, half the maximum second derivative for linear interpolation. If p₀,q₀ and p₁,q₁ are endpoint pairs, the chord interpolation gap for H on *linearly* changing arguments is exactly θ 2(p₀q₁−p₁q₀)² divided by (p₀+q₀)(p₁+q₁)[p₀+q₀,p₁+q₁]. Bound the last factor below by its smaller endpoint. To that coefficient add 2(Aⱼ⁺/(Aᵢ⁻+Aⱼ⁺))² Cᵢ and its reverse using the partial derivatives. Call the result Cₑ. The face product then deviates from the chord by at most θ times
\[
 U_e=H^+Q_e+C_eP_e+|H_1-H_0|\,|\nabla(y-x)|.
\]
Define S = Σ Uₑ²/[16 n H⁻(2−12δn²)] over a,b, each edge once, and Sₜ for tracer. This second charge is ≤ δ S (4θ)².

For the joint step use (a+b)² ≤ 1.25a²+5b². Also, independently, the two charges can be combined by adding their square roots. Thus a pointwise bound on the pre-reaction two-liquid discrepancy from z is
\[
 L=\sqrt{n^3\left(R^2+\delta(\sqrt{\max_i\beta_i/w_i}\,R+\sqrt S)^2\right)}.
\]

## Reaction and its change of sign

At a cell write (a,b),(c,d) for the two transported endpoints, p₀=ab−0.0225, p₁=cd−0.0225. For example a=xₐ+f₀ₐ+f₀ₘ. Set bₐ=|Bₐ|/4, bᵦ=|Bᵦ|/4. Then p=zₐzᵦ−0.0225 lies within
\[
 J=\max(|a|,|c|)b_\beta+\max(|b|,|d|)b_a+b_a b_\beta+|(c-a)(d-b)|/4
\]
of [p₀,p₁]. Write the reaction rate as 32φ(p,m) with φ=p₊−4m|p|. At fixed m its slope in p is either 1−4m or 4m. Use q⁺=h when both p endpoints exceed J, 1−l when both are below −J and max(h,1−l) otherwise. A bound on the rate's discrepancy at the virtual state from the chord of endpoint rates is
\[
 V_i=32\left(q^+ J+|B_m|\,P+|(y_m-x_m)(p_1-p_0)|+K\right),
 \qquad P=\max(|p_0|,|p_1|)+J.
\]
Here K=0 unless p₀,p₁ have opposite signs, in which case K=|p₀p₁/(p₁−p₀)| max(|1−8xₘ|,|1−8yₘ|). Indeed the positive-part chord gap is largest at zero, and |p|=2p₊−p. The product of interpolated m and interpolated |p| contributes at most 4θ |Δm| |Δp|. The bend in m costs at most 4θ |Bₘ|P. Set V²=Σ μᵢ(2+wᵢ)Vᵢ². For one step set V=0 since θ=0 at its only old point.

Split the true minus virtual rate by changing liquids at true m, then m at virtual liquids. With v the pre-reaction liquid error pair, the rate difference is exactly
\[
 r^\top v-C e_m,\qquad C=128|p|,\quad
 r=32q\,(z_b+v_b/2,z_a+v_a/2),
\]
for a secant slope q in [0,1]. Use 128 times the distance of zero to the interval enclosing p as C⁻ and 128P as C⁺. With
\(M^2=(\max(|a|,|c|)+b_a)^2+(\max(|b|,|d|)+b_\beta)^2\)
the product changes by ≤ L(M+L/2). Extend the sign test by this amount. Enclose q using [l,h] on the positive side, [1−h,1−l] on the negative side, their hull when ambiguous. Extend by ±4R/√(μᵢwᵢ) and intersect with [0,1]. Write qₘₐₓ for the resulting upper end, ρ=32 qₘₐₓ(M+L/2). Bound A=r₁+r₂ by multiplying 32 times the q interval by the range of a+b,c+d widened by bₐ+bᵦ+0.71 L. Bound |B|=|r₁−r₂| by S₀=32 qₘₐₓ(max(|a−b|,|c−d|)+bₐ+bᵦ+0.71 L). The constant exceeds 1/√2.

### A three-by-three test

With \(J_r=I+\delta(-1,-1,1)^\top(r_1,r_2,-C)\), find a common s ≥ 0 with Z=1+δs such that
\[
 J_r^\top\,{\rm diag}(1,1,w)\,J_r
 \preceq Z\,{\rm diag}(1,1,w-1.25\delta\beta)
\]
at each cell. This pays for the mineral-dependent diffusion term from the same energy. Reject if w ≤ 1.25δβ. Convexity of the squared norm in the three parameters reduces this test to the rectangle corners in A,B,C. Swapping the liquids reverses B so the positive extreme suffices. Rotating to liquid sum and difference over √2 and taking the mineral Schur complement gives
\[
 G=ws-1.25Z\beta+2wC-\delta(2+w)C^2,\quad r_*=w-\delta(2+w)C,
 \quad H=\tfrac12(\delta(2+w)+r_*^2/G),\quad j=Cr_*/G-1.
\]
Require G>0, U=s−HA²−2jA−2C²/G ≥ 0, W=s−H S₀² ≥ 0 and UW ≥ S₀²(HA+j)².

The initial upper bracket also needs justification since the code may use it directly. Let η=max(0,bₐ−min(a,c),bᵦ−min(b,d)). True pre-reaction liquids are nonnegative, so each r component is ≥ −16η. The largest eigenvalue of the liquid linear part is √(A²+B²)−A. Adding 16η to both r components gives a nonnegative pair, hence this eigenvalue is at most (√2−1)S₀+64η by the norm of the shift. In coordinates (‖v‖,√w |eₘ|), the expansion of the matrix discrepancy at s=0, divided by δ, is bounded above by the quadratic form with entries
\[
 \begin{split}
 l_{11}&=(\sqrt2-1)S_0+64\eta+\delta(2+w)\rho^2,\\
 l_{22}&=(1.25\beta+\delta(2+w)(C^+)^2)/w-2C^-,\\
 l_{12}&=(\sqrt2 C^++\max(w,\delta(2+w)C^+-w)\rho)/\sqrt w.
 \end{split}
\]
Use its largest eigenvalue divided by 1−1.25δβ/w as the upper bracket. Larger s remains valid. This bracket bounds all attainable states. Artificial corners of the larger rectangle may violate the bounds on ρ or η, so the bracket itself need not pass the corner test. A successful corner test suffices to replace a safe bracket by a smaller safe value. A failed test leaves the previous bound intact. Independent versus sequential bisection can produce slightly different bounds.

## Composing the block

Let Mₛ=√Z, Q=Mₛᵏ, Hₖ=Σ₀≤ⱼ<ₖ Mₛʲ, and Aₖ the average of (4θ)² over those j. Summing fourth powers gives Aₖ=(8/15)(1−k⁻⁴). Use
\[
 E'=\sqrt{Q^2(E^2+5k\delta A_k S)}+H_k(D+\delta V),
 \qquad
 T'=\sqrt{T^2+k\delta(\sqrt{\max\beta_t/w}\ E'+\sqrt{A_k S_t})^2}+kD_t .
\]
In a cell the next joint error is
\[
 J_r (v,e_m)^\top +\delta(-1,-1,1)^\top(32\varphi(p,X_m)-[32\varphi_0,32\varphi_1])-d_j
\]
with dⱼ the corrected path defect. Baths use identity for reaction. Thus the one-step joint update is bounded by Mₛ √(Eⱼ²+5δS(4θ)²)+D+δV. The square-root map before multiplying by Mₛ is 1-Lipschitz on nonnegative inputs. Move the additive terms outside and bound all squared source amplifications by Q². All prefix bounds are dominated by this full-block expression. Starting at j=0, E′≤R closes the induction, eliminating reliance on an unverified trial radius. Tracer does not affect the other three fields. Sum its squared transport sources by Minkowski over steps with this same E′. Its additive defect costs kDₜ.

Two endpoint increments and a constant number of loops over faces and vertices suffice **for the check**, independent of k. The current proposer uses ⌈√(3.2k)⌉ stages for k>1. Each stage evaluates a split increment in an affine recurrence. For internal stages outside the physical range, the mobility and rate use clipped mineral fractions as an algebraic extension. After the recurrence the endpoint projection adds raw minus clipped mineral to both liquids. All stages preserve combined A+mineral, B+mineral and tracer inventories with the baths in exact arithmetic by shared flux cancellation. No stage accuracy or stability theorem is assumed. Acceptance, the work saved and floating-point behavior are distinct questions. The implementation uses binary64 without directed rounding. A small observed discrepancy does not prove a machine error bound.
