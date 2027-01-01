# The cost of predicting a cut when the walls are unknown

## Scope and access

There are two well-mixed unit reservoirs. A family of three-dimensional, quasi-static conducting passages joins them in parallel. The passages need not close in the same order or share a height, growth coefficient or cross section. The reservoir concentrations set the growth at both banks of every passage. A surviving passage affects the subsequent growth of its competitors. There is no imposed insulating membrane between each advancing front and the conducting region.

The chemical state changes in unit ticks. A query reveals **one initial height** exactly. All other parameters, the number of passages and their indexing law are public. The answer must contain the entire cumulative downstream deposition curve in coordinate intervals of full width at most $\epsilon$, and must give the exact first post-step loss of all passages, including the case of no loss before the horizon. Use worst-case deterministic queries. The inputs are independent allowed choices in a Cartesian product, with no probability law. In particular a known seed that freely generates every height would be a different information model. Test callbacks implement oracles and count accesses. Computation and storage are separate costs.

## Geometry and conservation

Let height $x_j$ and transverse span $w_j$ define a rectangular tube of length one, with diffusivity one. At cumulative bank deposits $A,B$ its remaining height is

$$
h_j=[x_j-\alpha_j A-\beta_j B]_+,\qquad 0\le\beta_j\le\alpha_j,\qquad \sum_j w_j\alpha_j\le 1.
$$

The two walls intrude into the fluid from opposite sides. In unit solid density, assign $w_j\alpha_j$ of each new unit at A and $w_j\beta_j$ at B to these fronts until contact. If a front meets the opposite one within a tick, allocate the fitting fraction of that tick's growth to the passage. Deposit the rest on the banks. Account for all bank material exactly once. The model assumes rapid redistribution on each bank. The passages have a steady diffusive flux and no transient storage. A finite reservoir of slowly releasing precursor is present on both sides. There is no external feed.

For prescribed end concentrations and reflecting sides the linear axial field solves the three-dimensional Laplace problem, so the exact transfer coefficient is $w_j h_j$. This argument applies also to arbitrary axially invariant cross sections of the same area. It does not assume a thin-tube asymptotic expansion. It assumes quasi-static transport and well-mixed end data. No one-dimensional spatial discretization error is involved.

More generally, allow Lipschitz passage domains inside an outer through prism, containing an inner through prism when its height is positive. Contacts are their full sections on the same end planes. Walls are insulating during each solve. The minimum Dirichlet energy at unit potential drop equals conductance. Restricting any trial function to a smaller domain preserves the end data and reduces its energy. Thus inner and outer prism conductances enclose the true one, even with hidden dead ends, bends or disconnections. Zero inner height gives a zero lower bound. Empty outer prism implies no route. For a concrete conservative family, truncate an unknown fixed rough open set between the two advancing planes, with a known clear interior strip and bounded deviations of the two exterior walls. The through heights must remain bracketed by $[x^-_j-Z_j]_+$ and $[x^+_j-Z_j]_+$ with $Z_j=\alpha_j A+\beta_j B$. The swept material fits in the full prism's allocation. Lost space outside the rough open set is already solid. Require well-defined end traces and an open through component for positive inner conductance. If a passage is nonempty but has no through component its conductance is zero. General moving absorbing side walls are outside this comparison.

## Feedback and an exact ordering

Take equal release $\lambda=1/8$ and capture $r=1/4$, common initial precursor $P_0=1/4$ per bank, mobile concentrations $(1,1/8)$ and initially zero deposits. Write $G_t$ for conductance at the start of tick $t$. Let $s,d$ denote sum and A-minus-B difference of mobile concentrations. The two implicit balances diagonalize to

$$
P_t=P_{t-1}/(1+\lambda),\quad
s_t=(s_{t-1}+2\lambda P_t)/(1+r),\quad
d_t=d_{t-1}/(1+r+2G_t).
$$

Then $M_t=A_t+B_t=r\sum_{u\le t}s_u$, $E_t=A_t-B_t=r\sum_{u\le t}d_u$ and $2P_t+s_t+M_t$ is constant. Thus $M_t$ is independent of geometry. The advance at the next solve is

$$Z_{jt}=\tfrac12(\alpha_j+\beta_j) M_t+\tfrac12(\alpha_j-\beta_j) E_t.$$

**Order lemma.** With larger initial heights the difference $d_t$ is smaller or equal at every time, the downstream deposit $B_t$ is larger or equal, and final disconnection is no earlier. Indeed the smaller contrast through the previous tick implies smaller $E$, hence smaller $Z$, hence larger $G$ now. Positive initial contrast closes the induction. Internal topology may differ starting at the very first step. The same induction compares an unknown rough passage with its moving inner and outer prisms. On independent rectangular inputs the two opposite height corners are feasible and realize all prefix extrema simultaneously. This ordering relies on the sign of $\alpha-\beta$, equal reservoir kinetics and one direction of contrast. It does not extend to arbitrary conductance graphs.

**Uniform size of the effect.** Write $+$ for the larger geometry, $-$ for the smaller, $a=1+r$, $U=\sum_j w_j(x_j^+-x_j^-)$ and $L=\sum_j w_j(\alpha_j-\beta_j)$. At the same public parameters, $z_t=B_t^+-B_t^-\ge0$ and $e_t=d_t^--d_t^+\ge0$. The positive part is one-Lipschitz, so $G_t^+-G_t^-\le U+Lz_{t-1}$. Subtract the two contrast recursions:

$$
a e_t\le e_{t-1}+2d_t^-(U+Lz_{t-1}).
$$

Sum, use $e_0=0$ and $z_t=(r/2)\sum_{u\le t}e_u$, and drop the nonnegative terminal term. It follows that

$$
z_t\le\sum_{u\le t}d_u^-(U+Lz_{u-1})
\le U\frac{\prod_{u\le t}(1+L d_u^-)-1}{L}
\le U\frac{\exp(L d_0/r)-1}{L}.
$$

Use the continuous limit at $L=0$. This also bounds uncertainty from imperfect wall measurements, independently of the number or timing of individual closures. It applies to any larger surrogate whose extra conductance at each step is bounded by $U+Lz_{t-1}$. At tick one, for the two rectangular realizations, nonnegative initial heights give the lower bound

$$
z_1=\frac{r d_0 U}{(a+2G_1^-)(a+2G_1^+)}\ge \ell U,\qquad
\ell=\frac{r d_0}{(a+2G_{\max})^2}.
$$

The lower bound requires actual attainable worlds. It cannot be inferred from arbitrary outer prisms.

## Query theorem

Consider a main passage of span $1/2$, $\alpha=1/2,\beta=15/32$ and unknown height either $57/128$ or $5/8$. For $i=1,\ldots,N$ give auxiliary passages span $1/(4i^2)$, unknown height in $[0,1/4]$, $\alpha_i=3/4+(i\bmod5)/16$, $\beta_i=(i\bmod4)/8$. The horizon is at least 11. The auxiliary passages may independently start open, close on different ticks or never exist. Assume exact arithmetic in this statement.

Every auxiliary passage closes by tick 4 since $3M_4/8>0.279>1/4$. In the main passage the advance is $(31M_t+E_t)/64$ with $0\le E_t\le d_0(1-a^{-t})$. Direct substitution brackets the advances before and after each possible loss.

| Tick | Lower bound | Upper bound |
|---:|---:|---:|
| 5 | 0.4191 | 0.4284 |
| 6 | 0.4688 | 0.4790 |
| 10 | 0.6054 | 0.6177 |
| 11 | 0.6285 | 0.6411 |

Thus the main bit fixes global closure at 6 or 11 independently of the tail. A solver must read that bit. The chemistry and local order of loss still depend on the other apertures. Here $G_{\max}\le1/2$, $L\le 1/64+1/2$ (using the span sum bound), $\ell=7/162$. With the tighter sum $\sum_{i\ge1}i^{-2}<1.65$, we can use $L\le0.429$ and the upper multiplier is less than 9. The looser bound $L\le33/64$ gives a multiplier less than 10. Use 10 throughout.

On **every** transcript with $k$ auxiliary reads, two feasible completions put all unread heights at zero and at 1/4. They share the same queried values and hence the same adaptive transcript. The first-tick diameter is at least

$$
\frac{\ell}{16}\sum_{i=k+1}^N i^{-2}\ge\frac{\ell}{16}\left(\frac1{k+1}-\frac1{N+1}\right).
$$

No exact deterministic strategy can stop while this exceeds $\epsilon$. Conversely read the first $k$ heights in order of decreasing span. The unseen conductance is between zero and $\frac14(1/k-1/N)[1/4-3M/8]_+$ for $k>0$. This upper surrogate and the zero tail enclose every history by induction. Their B diameter is at most $10(1/k-1/N)/16$. For $k=0$ use $\sum i^{-2}\le2$. Test after $0,1,2,4,\ldots$ reads and at $N$. This uses no hidden-height lookup or summation over the tail.

**Consequently**, for $Q_*$ the optimal worst-case number including the main read and $Q$ the doubling strategy,
$$
\max\{1,(1/(N+1)+16\epsilon/\ell)^{-1}\}\le Q_*\le Q
\le\min\{N+1,3+20/(16\epsilon)\}.
$$
This gives $\Theta(1+\min\{N,1/\epsilon\})$ for fixed physical parameters, with an explicit factor of at most $4+20/\ell$ by bounding $(Q-3)/Q_*$ termwise. A direct bound for a particular observation can be much tighter. Including every discarded pass costs $O(T Q)$ arithmetic and $O(T+Q)$ storage in the real-arithmetic model. This does not grant free access to initial geometry beyond the specified scalar queries. It does not price a full reconstruction of all walls or their individual seal times. If the wall brackets have an additional half-width budget, include their total weighted **full** width in $U$ and reserve the resulting chemistry error before applying the query bound. An exact seal still needs a common discrete crossing. Arbitrarily small geometry error does not imply one.

## A sharp obstruction for closure

Keep the banks and set the main initial height to $1/8$, span $1/2$, $\alpha=9/16$. Give each auxiliary passage height either zero or $1/16$, so they all close by tick 1. Let $g_*=1/16+1/(128N^2)$ be halfway between the no-auxiliary conductance and the weakest singleton. Choose

$$
\beta=\frac{1/8-\alpha A_1(g_*)}{B_1(g_*)}.
$$

Substitution for $N\ge1$ gives $0<\beta<\alpha$, and the mass shares fit. Since $B_1$ is strictly increasing, the main passage closes on tick 1 exactly when **all** hidden passages were absent. With any present it closes on tick 2, since $\beta>0.35$ by substitution and $(\alpha+\beta) M_2/2>0.19$. Hence any exact strategy must inspect all $N$ bits in the all-absent world, even for a loose mass budget. Each individual finite instance has a strict margin. There is no uniform margin as $N$ grows. This is a physical embedding of Boolean OR, an elementary decision-tree lower bound. No unconditional complexity independent of the quantity of hidden geometry follows.

## Implementation and checks

[aperture.rs](src/aperture.rs) uses outward-rounded nonnegative intervals with ordinary finite normal inputs and conservative subtraction. The exact query theorem is a real-arithmetic result. Near a floating-point tie, interval code can refuse to decide even after all heights are known. The [cost example](examples/geometry_cost.rs) makes unique ordered calls to the height oracle and counts re-evaluated prefixes separately. At large N the tail is enclosed analytically. These are virtual unknown geometries, not N explicitly simulated fluid volumes.

The numerical routine assumes binary64 operations without overflow or flush-to-zero. The input prisms must have positive guaranteed initial conductance. The public envelope requires an outward upper bound on total bank allocation at most one, so it can decline an exactly saturated budget. Exact cut means the first disconnected **tick**, not a real-valued time of first contact. After isolation, the two reservoirs continue releasing precursor and accumulating mass. The cost table records one run, including wall time in microseconds. Regenerate the deterministic columns with `cargo +1.95.0 run --release --locked --offline --example geometry_cost`.
