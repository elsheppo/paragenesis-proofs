# Which hidden geometry should be measured first?

## Access and what the theorems optimize

A specimen chooses one response $a_i$ from each public set $A_i$, independently in the sense that every combination is admissible. A unit probe of i reveals that coordinate, including its response to **any** admissible host drive. For a slit this is simply its initial height. For a complicated hidden compartment this might be an expensive observation. A probe of just the current flux would be a different model. No probe reveals a joint function of several coordinates. We count the worst-case depth of a deterministic, always correct tree. We may assume distinct probes on each path. Arithmetic is initially exact. The proofs address information even if constructing a tree takes exponential time.

Responses are elements of an additive function space. The host receives their sum. They can be scalar conductance curves, vectors grouped by channel, or entire causal maps from boundary histories to flux histories. Include any precursor load and initial memory required for correct feedback. We assume well-posed dynamics and that required outputs factor through that summed map. Two identical maps give identical host outputs through all internal events. They need not have identical internal growth. Queries for individual microscopic identities violate this factorization.

An answer can be a discrete label and one interval of specified full width for each reported real coordinate. Under other answer conventions use the explicitly stated scope of each theorem.

## 1. Ordering by what a measurement can remove

Suppose each set has attained bottom and top responses $l_i,u_i$ in the pointwise order. Assume the output vector is isotone in the aggregate response on the relevant domains. Reverse coordinates that are antitone. Encode an ordered seal tick as a discrete coordinate. The comparison must hold under feedback, not just with an external fixed drive. The [two-bank induction](APERTURE.md) verifies it with $z=(A,B)$ and responses $w_i[x_i-\alpha_i A-\beta_i B]_+$. More formally, to compare two different aggregates first compare them at the same nonnegative bank state, then use monotonicity of the larger aggregate in the contrast at fixed total deposit. Starting with equal concentration difference, this orders every future contrast, terminal mass and surviving connection. Other host models require their own comparison.

For every transcript, filling unobserved coordinates at their bottoms and tops gives two **real** worlds. Every completion lies between them in all reported coordinates. An answer is possible exactly when these worlds agree on the discrete label and all continuous coordinate diameters fit. A singleton tie on a cut is decided by the physical convention. Replacing attainable endpoints by numerical outer bounds leaves sufficiency only.

Say i precedes j if for every $a\in A_i$ there is $b\in A_j$ satisfying both
$$
 b-l_j\le a-l_i,\qquad u_j-b\le u_i-a
$$
over all drives at once. The relation composes. For slits of common allowed height range, $w_i\ge w_j$, $\alpha_i\le\alpha_j$, $\beta_i\le\beta_j$ suffice with the same realized height at j. Each increment $[v-z]_+-[u-z]_+$ for $v\ge u$ is nonnegative and nonincreasing in z. This compares gains from below and losses from above. Nonnegative bank concentrations suffice. It also applies to a common discrete alphabet of heights.

**Theorem 1.** On one such chain, inspect in order until the two end worlds suffice. This has optimal worst-case depth among all adaptive policies. On c disjoint chains covering the coordinates, successive rounds of one new head per nonempty chain, testing at the end of each round, cost at most c times optimal worst-case depth.

**Proof.** If some completed m-round transcript is undecided, fix its answers. Consider an arbitrary competing policy of at most m total probes. On a query to rank j in one chain, assign it the largest unused canonical rank $k\le\min(j,m)$ in that chain. Return a response at j matched to the canonical answer at k by the two inequalities. Such assignment cannot fail. For any set of at most m distinct ranks, the r-th in increasing order is at least r, so assigning rank r in this order is feasible. On an incoming request, a feasible assignment for the entire sequence so far can be changed to agree with each earlier greedy choice. If that choice was reserved by another request, give that other request the smaller rank freed in the exchange. Thus the construction is online.

For the competing transcript, the sum of gains over all matched ranks is at most the canonical sum. The sum of losses is also at most the canonical sum, even when some canonical slots are unused. The competing lower world therefore lies below the original lower world, and the upper one above the original upper world. They are actual completions and still incompatible. No such competing policy can succeed. Taking m equal to optimal depth proves the round bound. On one chain this is equality. The zero-probe case is included. For the periodic family in [APERTURE](APERTURE.md) the auxiliaries have at most 20 chains by index modulo 20.

**Sharp separation.** For c channels take m strong and one weak continuous height per channel, all in $[0,1]$, with
$$
 U_i(z)=2\sum_{k=1}^m [x_{ik}-z]_+ + [j_i-z]_+,\qquad
 F=\max\{\min(2,8\min_i U_i(3/4)),\ \min(1,2[\max_i U_i(0)-1]_+)\}.
$$
Use full width 1. This is a continuous isotone output of two evaluations of each response. Read all c weak coordinates. If all are at least $7/8$, return $[1,2]$. Otherwise read all m strong coordinates in one failing channel. A height above $3/4$ in it gives $[1,2]$. In the remaining case return $[0,1]$. Cost is at most $c+m$. On all strong heights zero and weak heights one, F equals 2. Changing any one weak height to zero gives 0. A policy restricted to chain heads must therefore spend $c(m+1)$ even with adaptive scheduling between chains. The ratio approaches c for fixed c. This proves sharpness for the stated isotone class. F is an adversarial observable, not the native two-bank uptake. A shortest certificate for a particular specimen is a different benchmark too. An OR with just one true bit can have a one-probe certificate yet force a deterministic policy to search all positions.

### A converse for one-step replacement

This gain and loss order is also necessary for a **universal two-coordinate swap** under isotone interval outputs. If the condition fails at a, let $L=a+l_j$ and $U=a+u_j$. The weak response has nonzero range, since a singleton could always be matched. Take F equal to 0 on the downset of L, 2 on the upset of U and 1 elsewhere. F is isotone. Reading i and getting a leaves diameter two, while reading j and getting any b leaves diameter at most one. Indeed, hitting both extreme regions would require $l_i+b\le L$ and $u_i+b\ge U$, the two inequalities that cannot hold simultaneously. In the other direction, under dominance every set left by reading i fits between the extremes of a matched set left by reading j. This proves the converse for full width one.

There is a continuous witness for compact response sets in the uniform norm. Put $P(z)=\|(z-L)_+\|_\infty$, $N(z)=\|(U-z)_+\|_\infty$. Choose positive $\delta$ no larger than $\|U-L\|_\infty$ and $\min_b\max(P(l_i+b),N(u_i+b))$, positive by compactness and failure. Then
$$ F(z)=\min(1,P(z)/\delta)+\max(0,1-N(z)/\delta) $$
is isotone, has values 0 and 2 at L and U, and lies wholly in one unit band for each fixed b. This is a necessity result over all such outputs, not a claim that every failure of dominance worsens the particular chemical output.

## 2. Substitution that works through arbitrary feedback

Suppose instead that a stronger property holds for ordered pairs in a chain,
$$
 \forall a\in A_i\quad \exists b\in A_j\quad (a-b)+A_j\subseteq A_i .
$$
Equivalently $A_i$ is the Minkowski sum of $A_j$ and its erosion from $A_i$. No convexity is needed for this equivalence. If $A_i=w_i K$ and $A_j=w_j K$ for a common convex K, with $w_i\ge w_j>0$, use $b=(w_j/w_i)a$. Physically K may describe arbitrary areal mixtures of disjoint parallel microchannels driven by the same boundary histories. Mixing preserves their total response if the channels do not interact except through that drive. This is a stronger hypothesis than order.

**Theorem 2.** There is an optimal adaptive policy that probes only chain heads, even for nonmonotone history dependence and arbitrary valid-report relations on the sum. The inclusion is necessary for universal one-step replacement for that pair under arbitrary valid-report relations.

**Proof.** When an optimal root asks for j behind i, read i, observe a, and pass the matching b to a virtual copy of the policy. If the virtual policy later wants i, read actual j with response y and supply $a-b+y$ as virtual i. The total response is identical. Before that later query the same construction works for every still feasible y, so early stopping is sound. Relabel the remaining queries in the simulated subtree by their actual indices. It is a valid tree of the same or smaller height on the remaining actual product. Apply induction in each subtree, replacing the first requested non-head by the current head. Conversely allow a report $b\in A_j$ precisely when the sum lies in $b+A_i$. Reading j works. If inclusion fails at a, reading i there cannot give a uniform report. This necessity concerns the entire family of relations.

## 3. Exact price of switching two individual apertures

The set of single-slit responses is nonconvex. What is lost by applying the previous substitution anyway? Normalize heights by H and conductance by $w_i H$. Let $p=w_j/w_i\in(0,1]$ and $h_a(z)=[a-z]_+$ for $z\in[0,1]$. Both slits experience the same advance z. For a pair of heights its last open drive has cutoff equal to their maximum, zero if both are empty.

Read the stronger actual aperture a first. Choose weaker virtual b **before** learning the weaker actual y. Then choose the virtual stronger x. Require the cutoff discrepancy to be at most $\sigma\in[0,1]$ for every reply. The worst uniform error in the total response is
$$
 D_\sigma(p)=\sup_a\inf_b\sup_y
 \inf_{x:\ |\max(a,y)-\max(x,b)|\le\sigma}
 \|h_a+p(h_y-h_b)-h_x\|_\infty ,
$$
where heights range over the unit interval, an empty infimum is infinite, and the norm ranges over all common drives. This is a local online response-substitution game. It is not the minimax error of every possible host.

**Theorem 3.** Let
$$
 D(p)=p\min\left\{\tfrac12,\frac{1-p}{1+\min(p,1-p)}\right\}.
 \qquad
 D_\sigma(p)=
 \begin{cases}
 \max\{D(p),1-\sigma-p\}&0\le\sigma<1/2,\\
 D(p)&1/2\le\sigma\le1.
 \end{cases}
$$
Thus preserving support exactly costs $1-p$, while ignoring it costs at most $3-2\sqrt2$ over all p. At $p<1/3$ the optimal error **jumps** downward by $(1-3p)/2$ at allowance $1/2$. For instance, when the weaker aperture is 5% of the stronger span, changing the cutoff allowance from just under half to exactly half changes the limiting error from 0.45 to 0.025.

**Lower bound.** Write d for the promised error. If $a=0$, taking $y=0$ forces $d\ge pb$. If $b<1/2$, take $y=1$. When $x\le b$, testing at $z=b$ forces $d\ge p/2$. Otherwise $z=0,x$ give $x\le p(1-b)+d$ and $d\ge p(1-x)$, so $d\ge p(1-p+pb)/(1+p)$. This gives the needed lower bound up to $p=1/2$. For $p\ge1/2$ set $a=1$. Taking $y=1$ gives $d\ge p(1-b)$. If $b>2/3$, take $y=0$. The same two drives give $x\le1-pb+d$ and $d\ge1-x-p[b-x]_+$. For $x\ge b$ they imply $d\ge pb/2$, otherwise $d\ge p(1-pb)/(2-p)$. Together these imply $d\ge p(1-p)/(2-p)$. Finally at $a=0$, $y=0$ forces $b\le\sigma$ for support. With that same b, $y=1$ forces $x\ge1-\sigma$ when $\sigma<1/2$. Test at zero to obtain $d\ge1-\sigma-p$.

**Upper bound.** For $\sigma\ge1/2$, $p\le1/3$, take $b=1/2,x=a$. Both requirements hold by the Lipschitz dependence on height. Otherwise take $b=a$. The target is a convex mixture of two hinges. Write l and r for the smaller and larger height and q for the larger height's weight, either p or $1-p$. Set
$$
 x_0=l+\frac{2q}{1+q}(r-l),\qquad x=\max(x_0,y-\sigma).
$$
At $x_0$ the extrema of the signed error are opposite at $z=l$ and $z=x_0$, giving $q(1-q)(r-l)/(1+q)$. The fitted fraction $2q/(1+q)$ of the height span is the [Bernoulli 2/3-expectile](https://www.aimsciences.org/data/article/export-pdf?id=c8adb5a0-35b4-4ebe-a3b9-a2c63cae0fb8#page=14). The modification enforces the cutoff. It raises x only when $y>a$. Any increased overestimate is largest at zero and bounded by $(1-p)(y-a)-\sigma$. For $p<1/3$ and $\sigma<1/2$, $1-\sigma-p$ already dominates $p(1-p)/(1+p)$. For $p\ge1/3$ and $\sigma\ge1/2$ the unmodified cutoff error is at most $(1-p)/(1+p)\le1/2$. Maximizing the remaining expressions gives the formula.

**Transfer to closed-loop predictions.** At one replacement in Theorem 2, an error bound in response norm holds uniformly for every y, including early leaves. Under recursive replacements compare consecutive actual and virtual full worlds along the path. Sum the per-swap errors by the triangle inequality. For slits of the same drive within each swapped pair take $U=\sum w_i H D_\sigma(p)$ over replacements on that path, or a uniform upper budget. Each newly queried head can incur its charge only once. At a common state the difference in conductances is at most U. For the two-bank equations, changing feedback further costs at most $L|B_{t-1}-\widetilde B_{t-1}|$. The [contrast proof](APERTURE.md) with absolute values gives error at most $C U$ on each cumulative B coordinate with $C=(\exp(Ld_0/r)-1)/L$ and the continuous extension at zero. A report expanded by $CU$ on each side is sound. A width budget must reserve $2CU$.

For each common-drive group the maximum initial height changes by at most the sum of its $H\sigma$ allowances along the path, by nonexpansiveness of max. In that group's raw clearance add $(\alpha-\beta)CU$ for feedback. If a virtual route at tick s−1 has clearance larger than its total allowance and **every** group's raw clearance at s is below the negative allowance, the physical cut is also s. Use the analogous one-sided condition at the horizon. The assertions must hold for every virtual completion at that leaf. An exterior seal predicate can also be recomputed independently. At a tie or ambiguous margin no exact event guarantee follows from a small response error. These are sufficient transfer conditions. The sharp constants apply to the local game.

## Verification

[Order implementation](src/order.rs), [tests](tests/order.rs). A separate four-move integer minimax exhausts heights on a 1/32 grid for nine ratios and seven cutoff allowances. Since all lower witnesses have endpoint a,y and allowed b,x are restricted, the same lower argument applies. The constructive b values are on the grid for grid a. Rounding the reply x inside the allowed interval costs at most half a grid step because its interval endpoints are grid points. The exact finite minimax must lie in this band. The tests also check 6,112,722 continuous-height strategy combinations and independent exhaustive minimax compilation for nine-bit physical populations.

The actual scanner enforces the stated simple sufficient chain inequalities and tests directed numerical enclosures. The depth theorem concerns exact stopping. Outward numerical refusal can make the implementation more expensive. Full counterfactual trees for nine bits and the tested tolerances had matching certified lower and upper costs. The nine-bit inverse-square case with modified coefficients for 1, 2 or 4 chains forced every query at the tested worst cases. A second family with successive span ratio 1/8 had optimal depths 1 to 7 and both cut times were possible. See [the claim chart](PRIOR_ART.md) for what is inherited, including weighted-threshold ordering. A physical realization of the sharp c-chain separation specifically for native bank chemistry is open.
