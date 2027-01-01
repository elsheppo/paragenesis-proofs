# Fixed accuracy can cost bounded spatial work

## Claim and the source of the saving

Use the [frozen finite-volume equations](MINERAL.md) in **real arithmetic**. At every resolution sample one and the same spatial function $g$. Assume $0.15\le g\le1$ with a common known Lipschitz bound, as in the prescribed warp. Start clean. Use at most $P$ pulses of lengths in $(0,1]$, with the same baths, patch boundaries and durations on each mesh. Let $O_n$ be the vector of all [76 measurements per pulse](SKIP_PROTOCOL.md) on the even mesh of side $n$. Each mesh uses its own specified time steps.

**Spatial comparison.** There are effective constants depending only on $P$ and the common bounds above such that, for all sufficiently large even $b$ and every even $b\le n\le 2b$,

$$
  \|O_n-O_b\|_\infty
  \le b^{-1/24}\exp\big(C_P (1+\log b)^{3/4}\big).
$$

**Consequence.** At any fixed positive tolerance there exists a finite cutoff, independent of the requested mesh, beyond which the same bounded amount of work suffices. Run the exact scheme at the lesser of that cutoff and the requested resolution. This construction uses no fine simulation, offline response library, learned coefficients or knowledge of a final deposit. It conserves all constituents in the computed specimen. It promises accuracy of measurements. It does not construct a fine-scale deposition history consistent with those measurements.

This is a worst-case **asymptotic** result. The constants below are even less practical than in the [time-only construction](FIRST_PASS_THEOREM.md). The default implementation uses separate, much tighter decisions for particular inputs. An experimental 16³ run cannot invoke this argument to replace 32³. The proof also excludes newly sampled pore roughness at every scale, shrinking minimum diffusivity, growing query sets and discontinuous seal predicates. The result is a Cauchy estimate between discrete solutions. It needs no uniqueness or regularity assumption on a continuum limit.

## Setup

Write $H=1/b$, $h=1/n$, $L=1+\log b$ and $\rho=H^{1/12}$. Take $b$ large enough that $H\le\rho/8$, $\rho\le1/16$. Constants denoted by $C$ may increase and depend only on the fixed bounds and $P$. All order estimates are upper bounds uniform in bath data. We provide a deliberately loose bookkeeping rule at the end. For this proof each graph has cell weights equal to cell volume and a weight 0.05 on each attached bath. The symbol $A$ denotes the **generator** so that one simultaneous transport step is $I+\delta A$. On cells use centered face conductivities $a_{i,i+e}$ equal to the harmonic mean of the two diffusivities. On an exterior face use the film coefficient $K=(1/8+h/(2D_i))^{-1}$ on the fine grid, and replace $h$ by $H$ on the coarse grid.

The Euler matrices are stochastic with weighted detailed balance, diagonal at least 0.1. The diffusivity lies between 0.0015 and 1. The bulk rates, liquid concentrations and deposits are uniformly bounded and the constitutive functions are Lipschitz on the invariant range, including at the reaction switch. See [Sections 1 and 2](FIRST_PASS_THEOREM.md).

Use [the translation estimate](SHIFT.md) on the **coarse solution only**. For any cells separated by distance $r\ge H$ after even reflection, each component varies by at most

$$
  C\sqrt r\,\exp(C L^{3/4}).
$$

This also bounds changes in one coarse step with $r=H$, including its pre-reaction values. Indeed the transport is an average of neighbors with at most $24H$ total exterior weight, and the reaction changes each cell by $O(H^2)$. A bath changes by $O(H^2)$, excluding resets. No spatial estimate across two different baths is used. At overlapping coarse and fine steps, a fine reaction itself changes each component by $O(h^2)$.

### Compare through a smooth average

Extend the cells evenly to the period-two torus, including the diffusivity. Internal edge sums on the torus equal eight copies of the original sums since the normal jump across each mirror is zero. Average back on the original cube. Keep each bath coordinate unchanged. On cells use the matrix $J$ given by

$$
  (Jv)_i = \sum_j H^3 K_{ij}v_j,\qquad
  K_{ij}=\operatorname{avg}_{x\in i,y\in j}\,k_\rho(x-y).
$$

Here $i,j$ index the fine and coarse cells on the torus. The kernel is the periodization of the normalized product of three factors $(1-(x_l/\rho)^2)_+^3$. It is even in every coordinate. Both $J$ and its volume adjoint $J^*$ preserve constants, by exact integration, hence are positive contractions. This comparison average is used only in the proof. Its first and second kernel derivatives are bounded by $C\rho^{-4}$ and $C\rho^{-5}$. Write $W=\exp(C L^{3/4})$ large enough to include the coarse translation estimate and set

$$
  e=W H^{1/24},\qquad
  W\sqrt{\rho}=e,\quad W\sqrt H\,\rho^{-4}\le e,\quad
  H\rho^{-5}\le e .
$$

Only large $b$ with $e\le1$ need be considered. Take piecewise linear interpolation in time of each coarse component, including the bath levels within one exposure. Also interpolate its **squared values** separately, without squaring the interpolant. Let $v$ denote an old coarse dissolved field at time $s$ rounded down to the coarse step. Its difference from the interpolated field at the beginning of the overlapping fine step is at most $C W\sqrt H$. This follows from the one-step bound and the fact that a fine step is no longer than a coarse step on the same exposure. The same holds for squares.

### Weights for an observed discrepancy

Stay within a pulse. For any prefix of fine steps and any endpoint coordinate propagate a unit point density backwards using the actual fine transport matrices as in [the entropy lemma](FIRST_PASS_THEOREM.md). Write $p$ for the density immediately **after** each step, held constant over that step, and $q=J^*p$. Both have unit weighted mass, with baths included. Use the indicated cell reflection for torus estimates. For $D_h$ a forward difference divided by spacing and the sum over the positive coordinate edges,

$$
 I=\int\sum h^3\frac{|D_h p_i|^2}{p_i+p_{i+}}\,ds\ \le C L .
$$

This discards the nonnegative bath terms from the entropy bound and divides by the minimum diffusivity. Use zero for $0/0$. By the [plane estimates](SHIFT.md), the time integral of the largest plane density $h^2\sum_{\rm plane}p_i$ is at most $C\sqrt L$. An integrated absolute displacement along a plane or normal to it, over a physical distance $r\ge h$, costs at most $C\sqrt r L^{3/4}$ in plane measure. The same bounds with modified fixed constants apply to the piecewise constant extension at non-grid shifts, by splitting cell overlaps, with $r$ replaced by $r+2h$. These estimates apply to the restriction of an adjoint that includes the finite baths. The integral of the largest coarse plane density for $q$ is also bounded by $C\sqrt L$ since it is a positive average of translates.

For one coarse dissolved field define

$$
 Y^2=\int \sum H^3(q_j+q_{j+})|D_H v_j|^2\,ds.
$$

Here and below the sums are over cells and internal edges on the indicated mesh. Constants absorb the eight copies. The **unweighted** space-time integral of $|D_H v|^2$ is $\le C$. Indeed, stochastic variance at each node dominates the sum of outgoing squared differences weighted by transition probabilities times the diagonal lower bound. Integrate with cell and bath volumes. Transport dissipates squared norm, reaction replenishes at most $C\delta$ per step. Sum over the pulse. This argument also bounds the gradient of $v^2$ by using $|D_H(v^2)|\le 2.6 |D_Hv|$.

## The space and time comparison estimate

Let $M$ bound the discrepancy in mineral between a fine state and the averaged coarse state at the beginnings of fine steps in the prefix. For $w=v$ or $v^2$, write $w_*$ for the corresponding interpolated coarse quantity at the beginning of the overlapping fine step. With $A_h,A_H$ taken at actual old mineral values on their respective grids, we claim

$$
 \int\left|\langle p,A_h Jw_* - J A_H w\rangle_h\right|ds
 \le C\left[\sqrt L\,(M+e)\,Y + e L^{3/4}\right]. \tag{1}
$$

We give the details because an estimate using a worst-case second difference of the chemical field would lose the gain.

**Time mismatch in the interior.** Replacing $w_*$ by $w$ under $D_h J$ costs $C W\sqrt H\,\rho^{-4}$ uniformly. Pair with the gradient of $p$ and use Cauchy–Schwarz, the bound on $I$ and the density mass. This costs $C e\sqrt L$.

**Two interior forms.** Summation by parts on each torus gives two forms containing $a^h D_h p\, D_h Jw$ and $a^H D_H J^*p\,D_H w$. Transfer each kernel derivative to the other field by periodic summation by parts. More explicitly, in one direction

$$
 (D_h^+K)_{ij}=-(D_H^-K)_{ij}+O(H\rho^{-5}),\quad
 (D_H^+K)_{ij}=-(D_h^-K)_{ij}+O(H\rho^{-5}).
$$

These follow by translating entire cell pairs in the defining integral. Thus the difference up to sign is

$$
 \sum_{ij} h^3 H^3 K_{ij}
 (a^h_{i,i+}-a^H_{j,j+})\,D_h p_i\,D_H w_j.
$$

The integrated remainder is at most $CH\rho^{-5}(1+\sqrt L)$ by the unweighted energy, the density mass and $I$. On the kernel support the coefficient difference is bounded by $C(M+e)$. Indeed the neighbor pairs and all samples in either average are within $C\rho$ of one another, the coarse mineral has the stated spatial and temporal modulus, and both $g$ and the harmonic mean are Lipschitz. Cauchy–Schwarz bounds the last display integrated in absolute value by

$$
 C(M+e)\sqrt I\left(Y+C\sqrt{H\rho^{-4}}\right).
$$

For clarity, the weight containing $p_i$ gives $q_j$ exactly. The weight with $p_{i+}$ gives at most $q_j+C H\rho^{-4}$ by moving the index on the kernel. The unweighted energy handles the extra term. Since $M$ is bounded and $\sqrt{H\rho^{-4}}\le e$, these contributions satisfy (1).

**Surface forms.** Write the two boundary terms on each patch as area integrals against $(p_{\rm cell}-p_{\rm bath})$ or $(q_{\rm cell}-p_{\rm bath})$. The flux multiplying this difference is the film coefficient times the difference between the bath and the adjacent cell value of the test field. Use the same coarse face flux density on both grids, constant on each coarse face cell. The error in that substitution on the fine grid is $C(e+H)$ pointwise. Both film coefficients differ from 8 by $O(H)$ even if the minerals differ. The remaining error follows from the time and spatial estimates on $w$ and the identical port definition. Its integral costs at most $C e\sqrt L$ by the plane bound. Bath density terms cancel exactly for the common flux. For the other terms, the $L^1$ distance on the patch between the fine trace of $p$ and the coarse trace of $J^*p$ integrated in time is at most $C\sqrt\rho L^{3/4}$. Indeed the latter trace is the mean over the adjacent coarse cell of the convolution of piecewise constant $p$. First translate by a kernel displacement at most $\rho$ per coordinate and move through a layer of thickness $H$ in the normal direction. Use the plane displacement bound on the entire plane. Averaging within coarse tangential squares adds at most four times the maximum integrated tangential translation bound for shifts within $H$ per coordinate, by integrating pairs in the same square and enlarging to the whole plane. This proof uses integrated bounds uniform for each **fixed** shift and averages them. It does not integrate a pointwise supremum over arbitrary shifts. The common flux is bounded, proving (1).

## Why the gradient cost is affordable

The coarse variance estimate gives a differential inequality for the interpolated **squares** $U$ within a coarse step,

$$
 \partial_s U_j \le (A_H v^2)_j + C -
  c\sum_{l\sim j}|(v_l-v_j)/H|^2 ,
$$

where the sum includes only internal neighbors for cells and is empty on baths. For example take $c=0.1\times0.0015$. To see this subtract the square of the convex average from the convex average of the squares. The positive diagonal pairs with each neighbor and yields the stated loss. Squaring the subsequent bounded reaction contributes at most $C\delta_H$. Here $\delta_H$ denotes the coarse step, not the spacing.

Pair with $q$, integrate and insert (1) for squares. On each fine interval $[t,t+\delta]$, the main term after moving the time derivative to the other side is

$$
 \langle p,(I+\delta A_h)J U(t)-J U(t+\delta)\rangle_h.
$$

These terms telescope exactly, by the backwards recursion, even across unmatched time partitions. They cost at most $B^2$ in total, $B=1.023$. Hence

$$
 cY^2\le C\left[1+\sqrt L (M+e)Y+ e L^{3/4}\right].
$$

On any prefix on which $\sqrt L (M+e)\le1$ and $e L^{3/4}\le1$, this gives $Y\le C$. No lower bound on $q$, gradient bound on the exact fine field or inverse heat problem is required. This step avoids bounding the product of a coefficient error and a worst-case pointwise gradient.

## Closing the comparison

Take a common initial sup error $E_0$ for liquid and mineral relative to the averaged coarse state at the start of this pulse. Baths are refreshed to identical values. Within each fine step $i$ let $R_i$ and $R_H(s)$ be the actual post-transport rates on the two grids. Define

$$
 Z_k=E_0+\sum_{i<k}\int_{t_i}^{t_{i+1}}
               \|R_i-JR_H(s)\|_\infty\,ds .
$$

Solid error at step $k$ is at most $Z_k$. To test the liquid at step $k$ **just after transport**, include transport of step $k$ in the adjoint. Omit the final reaction on the fine side and omit the coarse integrated reaction over this last fine interval on the comparison side. Restoring only that coarse term costs at most $54\delta$. Telescoping the linear terms exactly as for the squares and applying (1) with $M=Z_k$ bounds the liquid error relative to the averaged coarse interpolant at $t_{k+1}$ by

$$
 Z_k+54\delta+C[\sqrt L(Z_k+e)+e L^{3/4}].
$$

Use the coarse one-step and spatial estimates once more. On every coarse step overlapping this interval, each coarse input to reaction within the averaging support is within $Ce$ of the corresponding averaged value, apart from the displayed discrepancies. In particular there is no substitution of the reaction of a mean for the mean reaction without paying for the difference. The Lipschitz bound for the rate implies

$$
 Z_{k+1}\le Z_k+C\delta L^{3/4}(Z_k+e).
$$

For liquid **after** reaction, telescope through the end with both reactions included. The resulting bound is $Z_{k+1}+C[\sqrt L(Z_k+e)+e L^{3/4}]$. For the next pulse, both liquid and mineral errors are therefore bounded by $(E_0+e)\exp(C L^{3/4})$. Starting clean and iterating at most $P$ times gives the stated estimate. More formally, up to the first prefix violating either smallness condition above, all earlier estimates hold. At the proposed first violation the exponential upper bound still holds by the preceding step and is strictly below both thresholds for large enough $b$, since $e$ contains a negative power of $b$. This closes the induction. The fresh-minus-spent flux is a single bath value difference. The volume averages use the exact mean preservation of $J$. Multiplication by four for the solid is absorbed in $C_P$.

## From comparable meshes to a cutoff

Here is one way to replace the constants by loose numbers. This is to make the construction effective, not to predict the useful numerical scale of a simulator. Take $D=10^{60}(P+1)^{10}$ for the specified warp. For another substrate with Lipschitz constant $G$, enlarge 75 in the shift argument to $\max(75,G)$, use $4\max(75,G)/0.15$ instead of 2000 and multiply $D$ by $(1+G)^{10}$. For $b\ge16^{12}$ use $W=\exp(D L^{3/4})$ in the coarse estimates. The following slack bounds describe the constant accounting.

* In [the shift lemma](SHIFT.md), $I\le20L$, $R\le10^4(P+1)\sqrt L$, $N\le10^5(P+1)L^{3/4}$, its variance constant is below $10^5(P+1)L^{1/4}$, and its feedback coefficient below $10^9(P+1)L^{3/4}$. The translation radius is at most $12\rho$ for the cells compared here. This allows the prefactors, time interpolation and three components in $W$.
* On the fine adjoint use reflected mass 8, weighted Fisher integral at most $10^3 L$ before dividing by the minimum diffusivity, integrated plane bound $10^5(P+1)\sqrt L$, displacement coefficient $10^7(P+1)L^{3/4}$ per axis, and unweighted squared-gradient integral below $10^8(P+1)$ on the coarse graph. For the last number use the variance coefficient above, eight reflected copies and reaction squared-norm change at most $200\delta$ per cell. Kernel derivative factors through order two cost at most $10^4$, excluding the stated powers of $\rho$. The film differs from 8 by at most $32H/0.0015$ on either grid. Harmonic means have sum of absolute partial derivatives at most two, and $|D_m|\le11.88$.
* Substitution in (1) allows $D$ for its outer constant for either field. For example the shifted squared-gradient contribution uses at most $8\times10^4 H\rho^{-4}$ times the unweighted gradient integral. At the boundary there are 24 patches, each tangential square average uses at most four full-plane bounds, and the bounded test flux is below 32. The quadratic inequality for $Y$ then allows $D^2$ for $Y$ in the smallness regime. Use $D^5$ for the outer rate-recursion constant, including the 220 rate bound, $D^7$ for one pulse in the exponent, and $C_P=D^{10}$ for the whole result and intermediate bootstrap quantities.

For instance take an even cutoff $b_0$ with
$\log b_0\ge\max((200C_P)^4,\,48\log(100/\varepsilon),\,12\log 16)$
for $0<\varepsilon<1$. For all $b\ge b_0$ the bound above is below $b^{-1/48}$ and all bootstrap inequalities hold. For an arbitrary larger even requested mesh, start at $b_0$, double until the requested side is within a factor of two, and finish by one comparable pair. This is an argument about the error, **not** an instruction to simulate all these grids. The errors sum to at most $b_0^{-1/48}/(1-2^{-1/48})<\varepsilon$. For smaller meshes use the exact requested scheme.

At fixed duration, law and tolerance this gives $O_{P,\varepsilon}(1)$ arithmetic and storage in the requested mesh side, plus reading the description of the request. The construction counts unit-cost real arithmetic. A binary request can cost $O(\log n)$ to read. The displayed cutoff is so large that using it literally would revert to the requested solve for every physically buildable computer. The theorem addresses the *existence* of a bound uniform in spatial refinement for this model. It provides no guarantee of a practical crossover. Neither a linear lower bound for resolving an arbitrary hidden specimen nor high-precision observability of many coordinates contradicts this finding. The public geometry is generated by one fixed smooth law and the observer has fixed precision.
