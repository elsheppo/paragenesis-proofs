# What Lean checked about seeing a stone's history

[The full transition](../../artifacts/growth-order/TRANSITION.md) is machine-checked for every integer $k\ge1$ and real $a\ge1$ in the shared power-clock model. [Transition.lean](GrowthOrder/Transition.lean) gives matching lower and upper bounds on fixed chord counts uniformly in inverse dose resolution. [Decoder.lean](GrowthOrder/Decoder.lean) bounds the best continuous scan, proves the same three rates for bounded errors and supplies the error test used in the [four-chord experiment](../../artifacts/growth-order/PROBES.md).

A smaller example is [three_vs_sixty_seven](GrowthOrder/Cost.lean). A layer can have any squared-radius width from 1 to 100. Its outer squared radius can be anywhere from 100 to 184. The detector must retain half the strongest possible path-length difference for **every** combination.

| Radius information at placement | Necessary and sufficient number of contrast rays |
|---|---:|
| Only the range | 67 |
| The exact rim | 3 |

The two endings have the same radius. The radius locates the layer without identifying its label. Measuring the radius first lets a designer use a different set of offsets for each rim. All the contrast rays are then fixed. Nothing in this result allows sequential adaptation to the contrast measurements themselves.

This example concerns a single terminal layer. The [doublet proof](GrowthOrder/Budget.lean) treats a second problem with cancellation between neighboring layers. The [65 simulated pairs](GrowthOrder/Certificate.lean) are a third, separate test.

## Run the checks

From this directory, run `./verify.sh` to build and run the `--trust=0` axiom audit. The replay option needs Node. Without it the proof uses the frozen numbers and needs no numerical solver.

~~~sh
./verify.sh
~~~

The project pins Lean 4.19.0 and mathlib through the toolchain and Lake manifest. On a fresh checkout with Lean and Lake available, fetch the pinned packages and only the needed cache entries. The interpreted cache client below also works if a locally linked cache executable fails on macOS.

~~~sh
MATHLIB_NO_CACHE_ON_UPDATE=1 lake update
lake build Cache.Main
lake env lean --run .lake/packages/mathlib/Cache/Main.lean get \
  Mathlib.Data.Real.Sqrt Mathlib.Data.Fintype.Pigeonhole \
  Mathlib.Tactic.Linarith Mathlib.Tactic.Positivity Mathlib.Tactic.Ring \
  Mathlib.Tactic.NormNum Mathlib.Tactic.FieldSimp \
  Mathlib.Analysis.Convex.SpecificFunctions.Basic \
  Mathlib.Analysis.Calculus.Deriv.MeanValue \
  Mathlib.Analysis.SpecialFunctions.Pow.Deriv \
  Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
./verify.sh
lake env lean --trust=0 -DwarningAsError=true Audit.lean
~~~

[Audit.lean](Audit.lean) checks 79 named theorems and examines their transitive axiom dependencies. It fails on anything outside Lean's standard propositional extensionality, classical choice and quotient soundness. The finite list certificate uses kernel reduction. It has no native computation oracle. A local negative control replacing the first row by a duplicate of the second failed the pairwise spacing check.

## From ray geometry to an optimal design

Use squared coordinates throughout. Write $Y$ for the outer squared radius, $P$ for squared impact parameter, and $m$ for outer minus inner squared radius. With the common material canceled, [Chord.lean](GrowthOrder/Chord.lean) starts from the half-chord difference

$$S(m,Y,P)=\sqrt{(Y-P)_+}-\sqrt{(Y-P-m)_+}.$$

The factor of two for a full chord cancels in every relative contrast. The maximum is $\sqrt m$ at $P=Y-m$. For $0<c\le1$ a ray reaches fraction $c$ of that maximum exactly when

$$P+c^2m\ \le Y\ \le P+F(c)m,\qquad F(c)=\left(\frac{1+c^2}{2c}\right)^2.$$

This turns a continuous measurement problem into a covering problem. [Cover.lean](GrowthOrder/Cover.lean) proves both directions for known width and a given absolute threshold. For a relative threshold the width available to one ray is $(F(c)-c^2)m$. A report $z$ within $e$ of $Y$ reduces the worst uncertainty range $[L,H]$ to length $D=\min(H-L,2e)$. At least one ray is required.

With unknown $a\le m\le b$ and $0<a\le b\le L\le H$, the [one-ray theorem](GrowthOrder/Relative.lean) instead requires exactly

$$D\le F(c)a-c^2 b.$$

The right side can be negative. Even perfect location information cannot always compensate for unknown width.

### Why the rule switches from addition to multiplication

The [general theorem](GrowthOrder/Optimal.lean) gives an exact finite test for any positive integer budget $n$. Use $a,b$ here as bounds on squared width. They are independent of the clock exponent used later.

$$x_0=c^2 a-D,\qquad
x_{j+1}=x_j+(F(c)-c^2)\max\{a,x_j/c^2\}.$$

The scan is feasible **if and only if** $x_n\ge c^2 b$. Place the rays at

$$P_j=\max(L,z-e)-\min(c^2 b,x_j),\qquad j=1,\ldots,n.$$

For fixed rays use the whole range and replace the first term by $L$. The first increments are equal. Once $x_j\ge c^2a$ each step multiplies by $F(c)/c^2$. [Intervals.lean](GrowthOrder/Intervals.lean) proves optimality for the underlying family of moving closed intervals. [Cost.lean](GrowthOrder/Cost.lean) evaluates the recurrence.

In the example $c=1/2$ gives stride $21/16$ and ratio $25/4$. The 84 units of location uncertainty cost exactly 64 strides. The factor of 100 in width costs three geometric steps because $(25/4)^2<100\le(25/4)^3$. The three guided offsets in squared units are $Y-1.5625$, $Y-9.765625$ and $Y-25$, including the clip in the formula. The finite certificate proves both success and failure one ray below each budget. A smaller set can always be padded by repeating positions.

## The original 65 comparisons

[Measurements.lean](GrowthOrder/Measurements.lean) stores exact dyadic representations of the simulation's binary64 squared rims and widths at dose difference $1/1024$. [Certificate.lean](GrowthOrder/Certificate.lean) checks all 65 widths, all 65 rim ranges and all 2,080 ordered-index pairs. It proves that

- For **any** 64 real offsets there is a pair where all 64 get less than 3.04% of its peak.
- One nonnegative offset chosen solely from the report reaches at least 98.97% on every pair, even with squared-radius error up to $3\cdot10^{-10}$ in model units.

The input list is a premise about which stones we wish to study. Its arithmetic and the real-valued statements about that list are checked. The [numerical diffusion algorithm](../../artifacts/growth-order/pilot.mjs), its physical modeling and its accuracy relative to a continuum PDE are outside the proof. Optional `./verify.sh --replay` compares `node ../../artifacts/growth-order/pilot.mjs --lean` against the frozen `Measurements.lean`; different floating-point/V8 builds can differ by 1 ULP on a few entries.

## Two opposing bands and the threshold

Take a clock $x=t^a$, $a\ge1$, and express remaining dose in units of the proposed resolution $\delta$. The squared depth range in rescaled units is $T=\delta^{-a}$. For each allowed start $x\ge0$ set $m=(x^{1/a}+1)^a-x$. Consider two histories that swap A and B on the two equal halves in squared depth of $[x,x+m]$ and agree elsewhere. They differ for one rescaled unit of dose. The observation at depth $z$ is the absolute second difference of square roots at $d=z-x$,

$$\left|\sqrt{d_+}-2\sqrt{(d-m/2)_+}+\sqrt{(d-m)_+}\right|.$$

[Scan.lean](GrowthOrder/Scan.lean) quantifies over every $x$ with $x+m\le T$ and every possible real placement of the prescribed number of rays. The threshold $1/64$ in scaled half-chord units corresponds to $\delta^{a/2}/64$ in the original half-chord units.

[The cancellation identity](GrowthOrder/Doublet.lean) and [the necessary gap bound](GrowthOrder/Obstruction.lean) limit how far beyond the near edge a detecting ray can land. A ray just beyond the entire doublet avoids the interior point where the two contributions cancel. The two estimates use different constants and give the same power of the depth. [Budget.lean](GrowthOrder/Budget.lean) assembles the two directions for finite $n,T$.

With $r=4(a-1)/(3a)$ define $X_0=1$ and $X_{j+1}=X_j+C X_j^r$. Lean proves that $T\le X_n$ at $C=1$ suffices, and success forces $T\le(1+a2^{a-1})X_n$ for some fixed $C\ge1$ independent of $n,T$. [Gaps.lean](GrowthOrder/Gaps.lean) bounds the recurrence explicitly. Reading those bounds as orders of growth gives

| Clock exponent | Number of rays for translated doublets |
|---|---|
| $1\le a<4$ | Order $\delta^{-(4-a)/3}$ |
| $a=4$ | Order $\log(1/\delta)$ |
| $a>4$ | Order $\log\log(1/\delta)$ |

The formal statements are finite inequalities. For instance, at $a=2$, $T\le(1+n/6)^3$ suffices and detection forces $T\le5(1+256n/3)^3$. At $a=4$ the corresponding bounds are $2^n$ and $33\cdot4097^n$. These conservative constants certify the exponents. The upper bounds supply actual placements, without promising optimal constants.

### The sharp quartic bound

[Quartic.lean](GrowthOrder/Quartic.lean) improves both sides at $a=4$. For every $0<c\le1/64$ put $B=1+c^{-2/3}$. When $T\le B^n$ there is a successful scan with $n+4$ rays. Conversely any successful scan with $n$ rays requires $T\le16 B^n$. This fixes the leading coefficient of the logarithm. The threshold refers to the scaled half-chord difference and the result covers all translations of one equal-half doublet.

At $c=1/64$ the base is 17. [The derivation and placement rule](../../artifacts/growth-order/QUARTIC.md) show why, along with a separate paper argument for a different contrast target. The [literature review](../../artifacts/growth-order/PRIOR-ART.md) identifies a precedent for the response and its two-sided decay.

## What remains on paper

The main ray-count theorem from [Design](../../artifacts/growth-order/DESIGN.md) is formal. It uses a grouped construction with a quantitative mean value argument. The separate estimates for each prescribed power mesh in [Resolution](../../artifacts/growth-order/RESOLUTION.md), the coupled growth ODE and the [finite-detector theorem](../../artifacts/growth-order/APERTURE.md) remain on paper. The [numerical experiment](../../artifacts/growth-order/PROBES.md) measures a textured field in Rust. Lean verifies the implication from an observed gap to noise tolerance. It does not verify the Rust evaluation, fixture or numerical gaps.

The proofs choose **which chords** to measure. A renderer marching through a single chord chooses longitudinal integration points, a different variable with its own quadrature weights. The proof also makes no assumption about a probability distribution on endings. Equal radii within a pair imply indistinguishability by the radius alone on that pair. Any statement about mutual information needs an explicit distribution.
