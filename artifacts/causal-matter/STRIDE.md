# Paying for an interval of reacting time

A long uniform time grid resolves the very first arrival of a reagent at the outside of the specimen. Later, when the front has spread out, the same spacing can cost far more than the required measurements warrant. The question is whether one can tell **before computing the intervening fields**.

## Conditional guarantee

Take the fixed [finite-bath map](MINERAL.md), its original time step, an even side n from 4 to 256, an initially empty specimen, 1 to 1,024 exposures with durations in (0,1] and active bath values in [0,1], and the observation convention in [the protocol](ACTIVE_PROTOCOL.md). In real arithmetic, the protected mode of the [Rust implementation](examples/active/stride.rs) with the following test returns each of the 76 readings per exposure to absolute error less than 0.01. It may elect to do everything directly. If a block of k steps passes, its proposal used one ordinary increment for k=1 and ⌈√(2.05 k)⌉ for k≥2. One more endpoint increment and a bounded number of full-field passes per check suffice, without visiting any of the k−1 missing fields. There are at most four checks per block. The result gives a computable work count on a particular run, with no guarantee that the run will be cheaper.

The proof starts from [the block estimate](ACTIVE_BOUND.md) and [its signed face version](SIGNED.md). Keep the original volumes, the same mineral weights over the whole accelerated interval, the quadratic comparison path, two endpoint increments, the signed flux remainders and the closure test. The main cost uncertainty is how a local error at the start might change every subsequent flux through the mineral. The following refinements all upper-bound the same error.

### 1. Keep the mobility numerator and denominator together

Write z for true free fraction, h for an upper bound on the nominal one. The cubic secant in the face estimate needs an upper bound on

\[
 \frac{(z^2+zh+h^2)^2}{g(0.01+0.99z^3)}.
\]

On each half [a,b] of the allowed true interval, put \(p=a^2+ah+h^2,\ q=ab+(a+b)h/2+h^2,\ r=b^2+bh+h^2\). In the degree-four Bernstein basis the numerator coefficients are \(p^2,pq,(pr+2q^2)/3,qr,r^2\). Those of the cubic are \(a^3,a^2(a+3b)/4,ab(a+b)/2,b^2(3a+b)/4,b^3\). Apply the affine diffusivity formula to the latter. The denominator coefficients are strictly positive. The quotient is a weighted average of the five coefficient ratios, so their maximum is sufficient. This works even for coincident endpoints.

### 2. Keep the kinetic slope shared

Use U=1.023. Actual pre-reaction liquids are between 0 and U and their difference has magnitude at most one by the [reachable-state argument](MINERAL.md). With M the norm bound on the two virtual liquids, cap the pointwise error L at \(M+\sqrt2 U\) and their true/virtual midpoint norm at \((M+\sqrt2 U)/2\). Apply these limits in the product test and analytic growth bracket.

If the virtual sum is in [l,h] and the absolute difference is at most D, intersect the old midpoint sum bounds with \([l/2,h/2+U]\). Cap its absolute difference by (D+1)/2. Both components of the reaction gradient use **one** slope q. Test corners in q, midpoint sum, difference and mineral derivative separately. At each fixed vector the squared norm after a linear step is convex in each variable separately because the matrix is affine in any one of them with the others fixed. This justifies the reduced set of tests. The analytic upper bracket still applies to attainable states if a corner test fails. Scratch weights chosen before a first successful block are fixed once chosen. Unused lower weight bounds only widen the first test.

### 3. Sum the chemistry over missing time levels

Let u=j/k for 0≤j<k, θ=u(1−u), use bars for endpoint chords, Δ for end minus start, B for the path bend. Here a,b denote **post-transport** endpoint liquids, \(z_a=\bar a+\theta B_a\), and similarly for b. Put \(p=ab-0.0225\) at endpoints. At the virtual liquids the product minus saturation is \(\bar p+\theta\widehat p\), where

\[
 \widehat p=B_a\bar b+B_b\bar a-\Delta a\Delta b+\theta B_a B_b .
\]

The reaction is \(32\varphi(p,m)=32(p_+-4m|p|)\). Let q be the secant in product at the **virtual** mineral \(\bar m+\theta B_m\), independently of the earlier stability secant. The deviation e of the virtual reaction increment from the chord of the endpoint reaction increments is exactly

\[
 e=32\delta\{\theta[q\widehat p-4B_m|\bar p|+
            4\Delta m\Delta |p|]-(1-8\bar m)K\}.
\]

Here \(K=\min(|p_1|u,|p_0|(1-u))\) for strictly opposite signs and zero otherwise. To see this, change product first at fixed virtual mineral, then change mineral at the chord product. The positive-part chord gap is K, and the absolute-value gap is 2K. The product of two chords differs from the chord of products by −θ times the product of the endpoint differences.

Bound the bracket multiplying θ by a signed interval of midpoint c and radius r. Use endpoint extrema of the affine terms, 0≤θ≤1/4 and the two possible slopes \(1-4m,4m\), eliminating a branch only when the product enclosure excludes it. Substitute c to obtain \(e_c\), with \(|e-e_c|\le32\delta r\theta\). The sign switch of the chord has at most two pieces, split at the ceiling of its real crossing index. A single segment of l old indices has centered coordinate v in units of 1/k. For \(Q=q_0+q_1v+q_2v^2\),

\[
 \operatorname{mean} Q^2=(q_0+\mu_2q_2)^2+\mu_2 q_1^2+\nu q_2^2,\quad
 \mu_2=(l^2-1)/(12 k^2),\qquad
 \nu=(l^2-1)(l^2-4)/(180 k^4).
\]

These follow by summing the first four powers, with odd centered moments zero. Use the signed discrete defects d in the block proof, including the affine mineral correction \((B_m-B_m^{raw})(1-2u-1/k)/k\). On each piece the three central defects \(d_a+e_c,d_b+e_c,d_m-e_c\) are quadratics. Compute their weighted mean square with weights 1,1,w. Add \(32\delta r\sqrt{(2+w)\operatorname{mean}\theta^2}\) to its square root, then square. This is the triangle inequality over time and components. Sum with segment weights l/k and volume weights, adding the bath defects. The result J bounds the mean squared norm of the **combined** additive perturbation ψ. Both signs of growth, bends clipped at capacity, integer crossings and k=1 are covered. See [the Rust moments](examples/active/kinetic.rs) and [CUDA](scripts/kinetic.cuh).

### 4. How much can the errors grow?

Write M here for the **step** growth multiplier ≥1, \(Z=M^2,\ Q=M^k,\ H=\sum_{j<k}M^j,\ G=\sum_{j<k} Z^j=H(Q+1)/(M+1)\). Let \(A=(8/15)(1-k^{-4})\), \(S\) the signed face sum and \(D,V,D_t\) as in the original block bound. The new check computes

\[
 L_1=H(D+\delta V),\quad L_2=\sqrt{kJG},\qquad
 E'=\sqrt{Q^2 E^2+5\delta k A S [Q+(Q-1)^2/14]}+\min(L_1,L_2).
\]

For any prefix j, put \(Y_j=M^{k-j}E_j\). Then \(Y_{j+1}\le\sqrt{Y_j^2+5\delta S Z^{k-j}(4\theta_j)^2}+M^{k-1-j}\|\psi_j\|\). The square-root map has Lipschitz constant one in the nonnegative old norm. Move the additive costs outside. Extend both nonnegative sums to the entire block **before** any use of symmetry. The additive sum is bounded by L₁ and by L₂ using Cauchy–Schwarz.

For the spatial term pair j with k−j, adjoining the zero at j=k. The paired weight is \(Q\cosh((1-2u)\log Q)\). The power series gives \(\cosh(vx)\le1+v^2(\cosh x-1)\) for |v|≤1. The average of \((1-2u)^2\) weighted by \(\theta^2\) is \([1-20/(k^2(k^2+1))]/7\le1/7\) for k≥2 by summing powers. This proves the displayed formula. For k=1 the spatial term vanishes. In particular the **same upper estimate** bounds every scaled prefix. Requiring \(E'\le R\) closes the trial-radius induction.

For passive tracer we can now bound the root mean square of the k old joint errors by \(U_1=E'\sqrt{G/k}/Q\). A second bound is

\[
 U_2=\sqrt{(G/k)E^2+5\delta AS\max(0,G/2-1)}
   +\min\left(L_1\sqrt{\frac{(k-1)(2k-1)}{6k^2}},
              L_2\sqrt{\frac{k-1}{2k}}\right).
\]

For this second result, unroll each prefix without rescaling. The geometric sums up to j are at most j/k times their full sums. Cauchy–Schwarz on the first j terms may still use kJ. Average the two resulting squared bounds separately. In the spatial double sum, the term from old level i has coefficient \((Z^{k-i}-Z)/(Z-1)\) summed over later old levels. The straight chord for \(Z^{k-i}\) and symmetry give the factor \(G/2-1\), with its limiting value at Z=1. For k=1 the old-state RMS is E. No earlier step contributes. Apply the triangle inequality for the time RMS. The new tracer bound is

\[
 T'=\sqrt{T^2+k\delta\big(\sqrt{\max_i\beta_{t,i}/w_i}\min(U_1,U_2)
                    +\sqrt{A S_t}\big)^2}+kD_t.
\]

All these sums use a bounded number of scalar expressions per check, with geometric powers computable in O(log k). Replacing the bath cannot increase either discrepancy. Each block must have both estimates below 0.0022, giving \(\sqrt{20}\cdot0.0022<0.01\) on all readings. A rejected path discards every affected reported row, restores the exact first checkpoint and replays the ordinary steps. Stage increments preserve the three joint inventories in exact arithmetic. The [recurrence](examples/active/stable.rs) has damping 0.35/s² and the same second discrete moment as [the earlier recurrence](ACTIVE.md). Its internal stages need no nonlinear stability assumption for the test.

### What the claim costs

The charged work metric includes full n³ steps, two vector passes per stage, two per proposed block, seven per check (one extra for the moment calculation), all on n³+24 vertices, plus the setup and scalar charges in [the protocol](ACTIVE_PROTOCOL.md). It is an accounting convention for full passes. A transcendental function, memory traffic and a scalar addition have different machine costs. Timing separately captures those effects. One failed attempt can cost more than the original simulation.

The [audit](scripts/score-stride.py) reconstructs all stage, block, monitoring and setup counts from the attempted spans and retry counts. For the independent activity witness, one-step blocks already compute an ordinary increment. To obtain lower bounds restricted to longer blocks, remove their **maximum possible** contribution from the whole-interval measurements, separately per pulse. The scaled mineral increment lies in \([-128\delta K,128\delta(U^2-K)]\), where K=0.0225 and U=1.023. Its mean absolute value is at most \(128\delta(U^2-K)\). Half its mean absolute deviation is at most \(32\delta U^2\) by Cauchy–Schwarz and the variance bound for an interval. Both quantities satisfy the triangle inequality. Set both lower bounds to zero on rollback. These are measurements of reaction within accepted multistep intervals. They cannot locate every crystal or say which time within a block mattered most.

The implementation uses binary64 without directed rounding. The theorem treats the fixed fine updates in real arithmetic. It does not bound roundoff, certify a continuum solution or remove spatial allocation. There is no claim of guaranteed acceleration for all schedules.
