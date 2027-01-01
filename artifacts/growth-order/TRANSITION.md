# What a scan can guarantee when bands cancel

[Lean theorem](../../lean/growth-order/GrowthOrder/Transition.lean) · [Definition of a history](../../lean/growth-order/GrowthOrder/History.lean) · [Explicit ray positions](../../lean/growth-order/GrowthOrder/Design.lean) · [Verification](../../lean/growth-order/README.md)

Take a grain with a known rim and seed. Two stories can write almost identical path lengths through it. How many straight rays must we choose **before** seeing either story to guarantee that at least one reading separates them?

The result below covers every pair of binary histories with at most $k$ switches **each**, starting in either phase. Switch locations are arbitrary real numbers and can be arbitrarily close. Both histories use the same known growth clock. All three rates are proved in Lean.

## The theorem

Let $k\ge1$ be an integer. Remaining dose $t$ is recorded at normalized squared depth $x=t^a$, $a\ge1$. A seed extends the available depth to $1+\rho$, where $\rho>0$. We compare histories that disagree on at least $\delta$ of the dose. Put $U=1/\delta\ge1$. Scale dose by $U$ and squared depth by $T=U^a$. The grain now spans depths $0$ to $T$ and a dose difference of one is the detection target.

A signed disagreement on $[l,h]$ contributes

$$\pm\left(\sqrt{(z-l)_+}-\sqrt{(z-h)_+}\right)$$

to the **half-chord** difference at $z$. Sum the contributions before taking the absolute value. In a physical sphere with radii $R_0<R$, $\Delta=R^2-R_0^2$ and impact parameter $p$, the conversion is $z=T(R^2-p^2)/\Delta$ and $\rho=R_0^2/\Delta$. The [paper convention](RESOLUTION.md) uses the full chord, twice the half-chord here. A threshold $c$ in the proof corresponds to a full path-length difference of $2\sqrt{\Delta}\,c\,\delta^{a/2}$.

For each $a,k,\rho$ there exists $c_0>0$. Fix **any** $0<c\le c_0$. For all $U\ge1$, the minimum number of rays lies between $A F(U)$ and $B F(U)$ for some strictly positive $A,B$ independent of $U$, where

$$F(U)=
\begin{cases}
U^{(2k-a)/(2k-1)}, & a<2k,\\
1+a\log U, & a=2k,\\
1+\log(1+a\log U), & a>2k.
\end{cases}$$

The lower bound ranges over every fixed design. The upper bound constructs a design independent of both hidden histories. The theorem `GrowthOrder.Layers.transition` states the bounds directly using a universal quantifier over successful designs and an existential quantifier for a successful design. The ones in the logarithmic formulas keep the bounds meaningful down to $U=1$.

[The continuous-scan theorem](../../lean/growth-order/GrowthOrder/Decoder.lean) pins down what a perfect instrument could do. One pair disagrees only on the last $\delta$ of the dose. Its strongest possible reading is **exactly one** in the scaled units, attained at $z=1$, the tangent to the inside of that layer. The finite construction guarantees at least $c_0$ for every admissible pair. Thus even the best continuous scan has worst-case signal of order $\delta^{a/2}$ in unscaled units. The ray-count theorem buys a fixed fraction of that worst-case benchmark. This fraction need not be the same fraction of each individual pair's peak.

The common threshold is important. Faster closure also makes the physical target dimmer. A gain in ray count at large $a$ can accompany a loss in detectability against a fixed noise floor. See [the change of objective for doublets](QUARTIC.md#a-control-that-changes-the-answer).

## What this means for a noisy measurement

[Decoder.lean](../../lean/growth-order/GrowthOrder/Decoder.lean) proves an equivalent statement for every $k$. Suppose each of two possible readings can suffer any error of magnitude **strictly below** $c/2$ in each channel, in the scaled half-chord units. They can never give the same observation exactly when some ideal channel differs by at least $c$. One direction is the triangle inequality. For the converse, the midpoint could have come from either reading. The same three costs therefore apply to ruling out ambiguous data at that resolution. In full physical path lengths, the open error radius is $\sqrt{\Delta}\,c\,\delta^{a/2}$.

For approximate stored templates the relevant quantity is different. Take the distance of an actual reading from the nearest wrong template and subtract its distance from the correct template, using the largest absolute error across rays. A positive gap $g$ guarantees that every perturbation strictly below $g/2$ per channel keeps the correct template closest. This is the criterion that mattered on [the textured grains](PROBES.md).

## Why the crossover is at twice the number of switches

**What the scanner is up against.** Within one interval of width $m$, cut at $u_j=(1-\cos(j\pi/k))/2$ and alternate signs. In each program the internal boundaries cost $k-1$ switches. One program pays for the entry, the other for the exit. The profiles agree outside the interval.

[Moments](../../lean/growth-order/GrowthOrder/Moments.lean) telescopes the cosine terms to cancel all endpoint powers below $k$. [Tail](../../lean/growth-order/GrowthOrder/Tail.lean) then proves for a ray at distance $d\ge m$ from the near edge that the magnitude is at most $2k\sqrt d\,(m/d)^k$. The proof uses $b=1-\sqrt{1-v}$ and $2b=v+b^2$. Reducing a monomial $v^j b^p$ raises $2j+p$ in both branches until a vanishing moment applies or the total degree reaches $k$. This avoids a Taylor remainder.

**Why the same exponent suffices.** At rescaled depth $y\ge1$, one dose unit has width of order $y^{(a-1)/a}$. If the next useful ray is a distance of order $H$ away, the competing powers are $m^k$ and $H^{k-1/2}$. Equating them gives

$$H=y^r,\qquad r=\frac{2k(a-1)}{a(2k-1)}.$$

The difficult part is guaranteeing the bound against all the other signed bands. The Lean argument takes a different route from [the paper proof](RESOLUTION.md).

1. **Count what can cancel.** [History](../../lean/growth-order/GrowthOrder/History.lean) joins adjacent intervals and charges a switch to each label that changes. If $q$ is the number of signed runs and $i,j$ the two switch counts, $2q\le i+j+e_0+e_1$, with $e_0,e_1$ the two endpoint disagreement indicators. Thus $q\le k+1$. Equality requires disagreement at both ends.
2. **Force a sign change to disappear.** Normalize a clean probe window so all visible material is at $x\le0$ and rays are at $z\in[1,2]$. For any root $t\le0$ set $R=(z-t)/(1-t)$. The derivative in $z$ of $R^p(z-x)^{-p}$ is
   $$pR^{p-1}\frac{t-x}{1-t}(z-x)^{-p-1}.$$
   This inserts a factor changing sign at a chosen material depth. [Primitive](../../lean/growth-order/GrowthOrder/Primitive.lean) checks the identity for the integrated endpoints. [Eliminate](../../lean/growth-order/GrowthOrder/Eliminate.lean) uses a mean value argument on nearby small readings to repeat the operation once per reversal.
3. **Keep a measurable contribution.** Choose a root in each sign-changing gap so the final terms have the same sign. At most $k-1$ factors can be small on the interior of the target. If all $k$ roots are needed, either a run is macroscopic or the separated endpoint runs permit one root far from the target. [Local](../../lean/growth-order/GrowthOrder/Local.lean) proves the resulting lower bound on the actual finite grid.
4. **Make the window available before seeing the labels.** Use the last band wide enough relative to the local clock. Later bands are too thin to block two of the proposed disjoint windows. There are at most $k+1$ blockers and $k+2$ windows. A seed cluster handles macroscopic runs. [Layout](../../lean/growth-order/GrowthOrder/Layout.lean), [Scale](../../lean/growth-order/GrowthOrder/Scale.lean) and [Reveal](../../lean/growth-order/GrowthOrder/Reveal.lean) prove the placement and rescaling bounds.
5. **Count the groups.** Both directions reduce to $X_0=1,\ X_{j+1}=X_j+C X_j^r$ with constants independent of resolution. [Rates](../../lean/growth-order/GrowthOrder/Rates.lean) proves the growth bounds in both directions. The algebra $r=1\iff a=2k$ then gives the three cases above.

## What to put into the studio

The proof supplies adversarial layers for test fixtures, a contrast metric and a principled choice of the coordinate to sample. With a quadratic clock, the worst-case order for two switches is $U^{2/3}$, for three it is $U^{4/5}$, and for six it is $U^{10/11}$. More possible alternations progressively remove the savings.

The certified construction spends $(n(k+2)+1)(3^k+1)$ rays for $n$ anchors. For six switches that is 5,840 rays per anchor plus 730 seed probes. These are sufficient constants for a proof. They give little guidance at a budget of four observations. [The finite-stack test](PROBES.md) uses known layer radii to ask the more practical question.

The theorem chooses different impact parameters across a grain. It gives no rule for stepping along one refracted path. Distorted lobes, finite pixels, unknown or label-dependent clocks, scattering and overlap need their own checks. The [quartic base 17](QUARTIC.md) has stronger constants for a restricted family of pairs. Those constants have not been extended to the full class.
