# Skipping time steps during first formation

**Theorem.** Fix a positive finite number of pulses, their physical
durations in $(0,1]$ and the unit cube in [the frozen law](MINERAL.md).
Start with zero liquid concentrations and zero solid throughout the cube.
At every even $n\ge4$ the target is the real-arithmetic version of
[the prescribed split update](src/mineral.rs) on that very mesh. There is
a deterministic first-pass algorithm with worst-case work
$n^{4+o(1)}$ as $n\to\infty$, uniformly over allowed bath contents, ports
and geometry seeds. It returns all 76 readings on **each** pulse within
0.01 on the [prescribed scales](SKIP_PROTOCOL.md). It also conserves
the three component totals including the attached baths.

The bound counts unit-cost arithmetic and comparisons. It includes a
check on the known schedule and full fallback wherever that check fails.
For every fixed experiment the check eventually passes. The ordinary
stencil loop takes $\Theta(n^5)$ operations. The saving comes from time.
The construction still visits and stores the full spatial grid.

The idea is to hold transport coefficients fixed briefly, predict the
chemical rate at selected times in each block, and apply one polynomial
in the frozen transport matrix for each required heat evolution or sum
of evolutions. The main issue is stability when an error in the solid
changes all later transport. Bounding each face rate separately would
introduce $n^2$ into that stability estimate. Two energy budgets below
reduce the dependence to a square root of a logarithm.

## 1. The finite graph and the reaction

Write $h=1/n$. During a pulse of duration $t$ let
$N=\lceil t(10n^2+256)\rceil$ and $\delta=t/N$. Vertices are the cells
of volume $\mu_i=h^3$ and all attached baths of volume $0.05$ each.
The total volume $V$ is at most $2.2$. The inner product weights every
coordinate by its volume. Use the maximum norm over coordinates and,
for several fields, over species.

Put $C=0.25$, $K=0.0225$, $r=1-m/C$. At cell $i$ the diffusivity is
$D_i=g_i(0.01+0.99r_i^3)$ with the original sampled $0.15\le g_i\le1$.
For each interior face use conductance $G_{ij}=h\,2D_iD_j/(D_i+D_j)$.
For an attached exterior face use $h^2/(1/8+h/(2D_i))$ to its common
patch bath. Reflecting faces have no edge. One transport step is

$$
(Pu)_i=u_i+\frac{\delta}{\mu_i}\sum_j G_{ij}(u_j-u_i).
$$

It is self-adjoint in the volume inner product and preserves constants
and volume sums. It is stochastic with diagonal at least $\alpha=0.1$.
Indeed the outgoing rate is at most $9n^2$ at a cell and 40 at a bath.
Writing $P=\alpha I+(1-\alpha)S$ with stochastic self-adjoint $S$
puts the spectrum in $[-0.8,1]$.

Write $u=(a,b,\text{tracer})$. After transport the cells use the rate

$$
R(a,b,m)=32\big[(ab-K)_+ r-(K-ab)_+(1-r)\big].
$$

Here $x_+=\max(x,0)$. Add $\delta R$ to $m$ and subtract it from each
of the two transported reactants. Baths and tracer have no reaction.
The true trajectory has $0\le a,b\le1.023$, $0\le m\le C$ and tracer
in $[0,1]$. To see this, transport is convex and reaction preserves
$a-b$, whose magnitude stays at most one. The extent $q$ to equilibrium
satisfies $ab-K=q(a+b-q)$ and $q\ge-0.15$. The numerical extent is a
fraction at most $32\delta(a+b+0.15)<1$ of $q$. Thus the liquid moves
toward an equilibrium with larger concentration at most
$(1+\sqrt{1+4K})/2<1.023$. The solid stays in range because even on
$[0,1.3]^2$ the fractions of remaining or occupied capacity consumed
are bounded by $32\delta\,1.3^2/C$ and $32\delta K/C$, both below one.

For the approximate rate evaluations only, clip the liquid arguments to
$[0,1.3]$ and the solid argument to $[0,C]$. Also clip the solid used
to construct a frozen transport matrix. On these ranges $|R|\le54$ and

$$
|\Delta R|\le 220\big(\|\Delta u\|_\infty+|\Delta m|\big).
$$

Indeed the product difference costs at most $2.6\|\Delta u\|_\infty$,
the piecewise linear dependence on excess has slopes at most 32, and
the solid slope is bounded by $32(1.3^2-K)/C$. Clipping cannot enlarge
differences to true arguments.

Two conductance fields on the same graph from solids at maximum distance
$d_m$ after clipping satisfy

$$
\eta=\max_e\frac{|G_e-G'_e|}{\sqrt{G_eG'_e}}
 \le 2\sinh(15d_m)\le171d_m.
$$

The logarithmic derivative of $D$ in absolute value is at most 30,
by maximizing $11.88r^2/(0.01+0.99r^3)$ on $[0,1]$. The ratio bound
$\exp(\pm30d_m)$ passes through sums of resistances and inversion,
including the fixed film resistance. The last inequality uses the secant
on $[0,C]$. This comparison requires the same active edges in the two
runs of a given pulse.

## 2. Stability for a changing transport matrix

Consider any prefix of $k$ steps in one pulse. The two prescribed
sequences of matrices $P_l,Q_l$ may vary at every step. They have the
properties above and conductances $G,G'$ respectively, with the time
index suppressed. Let a scalar comparison field obey
$v_{l+1}=Q_l v_l+b_l$, with $\|v_l\|_\infty\le B$ and
$\sum_l\|b_l\|_\infty\le J$. The additions can include endpoint
errors of polynomial approximations.

To read vertex $i$, propagate a density backwards by
$p^k=e_i/\mu_i$, $p^l=P_l p^{l+1}$. It is nonnegative and has volume
sum one. In the sums below $p=p^{l+1}$, $\Delta$ denotes the difference
across an edge $xy$ in either consistent orientation, and every
undirected edge is counted once per step. The symmetric edge formula
used below follows by pairing the two ends of each edge,

$$
\langle p,(P_l-Q_l)v\rangle
=\sum_{xy}\delta(G'_{xy}-G_{xy})\Delta p\,\Delta v.
$$

**Entropy budget.** With a zero contribution when both densities vanish,

$$
F=\sum_{l,xy}\delta G_{xy}\frac{(\Delta p)^2}{p_x+p_y}
 \le \alpha^{-1}\log(V/\mu_i).
$$

For $\phi(z)=z\log z$ with $\phi(0)=0$, the Jensen gap of a row of
$P_l$ is at least the row variance of $\sqrt p$. Indeed, for row mean
$y>0$ the scalar gap $x\log(x/y)-x+y$ dominates
$(\sqrt x-\sqrt y)^2$. Their difference is
$2ys(s\log s-s+1)\ge0$ with $s=\sqrt{x/y}$ and limits at zero.
Taking row averages gives the variance bound because the mean minimizes
squared deviations. A zero mean gives zero gap. Pairing the diagonal
entry with every other entry in the
variance gives at least
$\alpha\sum_y P_{xy}(\sqrt{p_x}-\sqrt{p_y})^2$ at vertex $x$.
Use $(\sqrt a+\sqrt b)^2\le2(a+b)$ and sum with the volume weights.
The two orientations yield the claimed factor $\alpha$. The entropy
differences telescope from $\log(1/\mu_i)$ to at least $-\log V$.

**Weighted gradient budget.** Let

$$
Y^2=\sum_{l,xy}\delta G'_{xy}(p_x+p_y)(\Delta v_l)^2.
$$

The same diagonal pairing in the variance of $v_l$ under $Q_l$ gives

$$
\alpha Y^2
 \le\sum_l\langle p,Q_l(v_l^2)-(Q_l v_l)^2\rangle
 \le B^2+2BJ+2B\eta\sqrt F\,Y.
$$

For the second inequality replace $Q_l(v_l^2)$ by $P_l(v_l^2)$.
The difference costs at most $2B\eta\sqrt F\,Y$ by the symmetric edge
formula, $|\Delta(v_l^2)|\le2B|\Delta v_l|$ and Cauchy–Schwarz over
edges and time. Here $\eta$ is the maximum over the prefix. Replacing
$(Q_l v_l)^2$ by $v_{l+1}^2$ costs at most $2BJ$ by stochasticity.
What remains telescopes since $P_l p^{l+1}=p^l$.

**Consequence.** For a field $u_{l+1}=P_lu_l+c_l$, test the difference
of the two recursions against the backwards density. The total effect
of the terms $(P_l-Q_l)v_l$ is at most $\eta\sqrt F\,Y$ by the same
edge formula. Solving the quadratic inequality above gives

$$
|u_k(i)-v_k(i)|\le
 \|u_0-v_0\|_\infty+\sum_{l<k}\|c_l-b_l\|_\infty
 +z\left(\sqrt{(B^2+2BJ)/\alpha}+2Bz/\alpha\right),
 \qquad z=\eta\sqrt F.
$$

This holds even when both matrix sequences depend on their own solution
histories. It also applies just after transport by omitting the last
additions. With $B=60$, $J=55$ and $z\le1$ the last term is at most
$1600z$. This prefix estimate will be used separately for each species
and restarted at every bath replacement.

## 3. A block of frozen transport with time-dependent reaction

Let $b_*=\lceil\log_2 n\rceil$ and
$H=2^{-\lceil b_*^{3/4}\rceil}$. Partition each pulse into blocks of
$M=\lfloor H/\delta\rfloor$ fine steps, shortening the final block.
A zero block length triggers fallback. Use the original $\delta$ and
keep the same baths throughout the pulse. At each block start freeze
the matrix $Q$ from the current approximate solid $w_0$. Let $v_0$
include the current approximate liquid in cells and baths.

Partition the indices $s=1,\ldots,M$ into consecutive groups $I$ by
the rule below. At the first index $j$ of a group, predict the liquid
by an approximation to $Q^j v_0$, then evaluate the clipped rate $f_I$
at that prediction and $w_0$. Denote by $A f_I$ the liquid vector with
this rate on both cell reactants and zero on tracer and baths. Compute

$$
\begin{aligned}
w_M &= w_0+\delta\sum_I |I| f_I,\\
v_M &\simeq Q^M v_0-\delta\sum_I
 \left(\sum_{s\in I}Q^{M-s}\right)A f_I .
\end{aligned}
$$

The approximation sign concerns only the polynomial evaluations described
below. With exact powers and these same computed rates the formula is
the endpoint of the virtual sequence
$v_s=Qv_{s-1}-\delta A f_I$, $w_s=w_{s-1}+\delta f_I$ for $s\in I$.
Treat the polynomial error in the endpoint as one liquid jump after
the final reaction. This virtual trajectory is for the proof. The
algorithm only needs the group forecasts, sums and block endpoints.

### Uniform variation of autonomous heat on integer times

For $d=8b_*$ and $j\ge16d^2$, each coordinate of $Q^s v_0$ at integer
times in $[j,j+\lfloor j/2\rfloor]$ lies within
$\epsilon=2B n^{-6}$ of a degree at most $d$ polynomial in $s$,
provided $\|v_0\|_\infty\le B$. To prove this, consider any positive
eigenvalue $\lambda$ and put $t_\lambda=-\log\lambda$. Expand
$e^{-jt_\lambda}e^{-(s-j)t_\lambda}$ to degree $d$ in $s-j$.
The remainder has magnitude at most

$$
2^{-d-1}e^{-jt_\lambda}
 \frac{(jt_\lambda)^{d+1}}{(d+1)!}\le2^{-d-1}.
$$

For nonpositive eigenvalues take the zero polynomial, with error at
integer times at most $0.8^j$. Both scalar bounds are at most $n^{-8}$.
The spectral theorem and the factor $\sqrt{V/\mu_i}\le1.5 n^{3/2}$
from maximum norm to weighted norm and back give the claimed coordinate
bound. This argument requires no computed eigenvectors.

On an interval of length at least $j/3$, a polynomial of degree at
most $d$ and supremum $U$ has derivative bounded by $12d^2 U/j$.
For completeness, on $[-1,1]$ interpolate at $\cos(q\pi/d)$ for
$q=0,\ldots,d$. The Lagrange basis derivatives at 1 have alternating
signs $(-1)^q$ by their product formulas. Their absolute sum is thus
$T_d'(1)=d^2$, since $T_d(\cos\theta)=\cos(d\theta)$ interpolates
those signs. Reflect for the other endpoint. Use the longer subinterval
from the desired point to an endpoint and rescale to obtain the bound.

Every real time in our interval is within $1/2$ of an integer in it.
Stochasticity at the integers then implies
$U\le B+\epsilon+6d^2 U/j\le B+\epsilon+3U/8$.
Consequently, for an integer offset $0\le r\le j/2$,

$$
\|Q^{j+r}v_0-Q^jv_0\|_\infty
 \le 24d^2(B+\epsilon)r/j+2\epsilon.
$$

Use singleton groups before $16d^2$. Starting at each subsequent $j$,
include all successive indices through

$$
\min\left(M,\ j+\left\lfloor\frac{jH}{24d^2(B+\epsilon)}\right\rfloor\right).
$$

This keeps the variation within $H+2\epsilon$. In each dyadic range
$[2^l,2^{l+1})$ the untruncated lengths are at least
$\max(1,2^lH/(24d^2(B+\epsilon)))$. Hence the number of groups is
$O(d^2+(B+\epsilon)d^2 H^{-1}(1+\log M))$.

### Short polynomials for powers and their sums

For the position $S_j$ of a simple symmetric walk of $j$ unit steps
from zero, $x^j=\mathbb E\,T_{|S_j|}(x)$ on $[-1,1]$. Take real parts
of the characteristic function at $x=\cos\theta$ to see this identity.
For every exponent from zero through $M$ move all coefficient mass
above degree

$$
L=\min(M,\lceil\sqrt{40M b_*}\rceil)
$$

to the constant polynomial $T_0$. The scalar error is zero if $L=M$.
Otherwise it is at most $4\exp(-L^2/(2M))\le4n^{-20}$, since each
Chebyshev polynomial is bounded by one and
$\mathbb E e^{tS_j}=(\cosh t)^j\le e^{jt^2/2}$. Applying the exponential
moment bound to both tails with $t=L/M$ suffices.

Write $\tau=6n^{-18}$. The spectral theorem with the same volume factor
gives a maximum-norm operator error at most $\tau$ per power. For a
range sum add the truncated coefficients before applying the polynomial.
The error is at most the number of terms times $\tau$. Thus a group
forecast differs from any pure heat value in that group by at most

$$
\theta=H+2\epsilon+\tau B .
$$

The endpoint jump is bounded by
$\rho=\tau(B+54)$, since $\delta M\le H\le1$. Errors in the rates
from the forecasts will be charged separately. Every approximating
power has value one at 1, so each preserves volume sums. Each group
therefore subtracts exactly the mass added to the solid from each
reactant, and the tracer mass is preserved. Signed polynomial outputs
and intermediate predictions are allowed. The pulse endpoints will
be put in physical range while preserving the totals.

## 4. An error certificate computed before formation

Precompute the following scalar bounds for every pulse of the supplied
schedule. Begin with $e_{\rm in}=0$. In later pulses use the previous
certified endpoint error. If any guard fails, run the full reference
from clean for the schedule. All guards use only $n$ and pulse durations.

Let $q$ count blocks in this pulse. Require $\delta\le H$ and
$q\rho\le1$. With pulse inputs in $[0,1.2]$ for the dissolved fields,
the virtual liquid and its block endpoints then stay bounded in absolute
value by $1.2+54+1< B=60$. This follows by induction on blocks from
stochasticity, bounded clipped rates and the jump bound at each block
whose starting norm is at most $B$. The sum of norms of the virtual
additions on a pulse is at most $J=55$.

Take $\sigma=1200\lceil\sqrt{b_*}\rceil$. In Section 2,
$F\le10\log(2.2n^3)\le40b_*$, so $z\le\sigma d_m$ with $d_m$ the
maximum solid discrepancy used in the matrices up to the test time.
Initialize the scalar error budget at $Z_0=e_{\rm in}$ and iterate

$$
Z_{k+1}=Z_k+
 220\delta\left[(2+1600\sigma)(Z_k+54H)+\theta\right]
 +\rho\,\mathbf1_{\{k+1\text{ ends a block}\}}.
$$

Require

$$
\sigma(Z_N+54H)\le1,\qquad
E=Z_N+1600\sigma(Z_N+54H),\qquad
e_{\rm out}=2E\le0.001 .
$$

**Proof of the certificate.** At step $k$, $Z_k$ bounds the starting
error plus the sum so far of $\delta$ times the maximum rate discrepancies
and the liquid jump bounds. This holds initially. In particular it bounds
the error in the virtual solid, which has no transport. In any block
of the prefix through the next transport, the true solid has changed
by at most $54H$ from that block's start. Thus the difference from its
frozen comparison solid is at most $Z_k+54H$, including after clipping.
The guard and monotonicity of $Z_k$ allow Section 2 to be used with
$z\le1$ at every such prefix.

Immediately after the next transport the true and virtual liquids
therefore differ by at most $Z_k+1600\sigma(Z_k+54H)$. Within the
current block the virtual liquid at that moment differs from the
corresponding pure heat evolution by at most $54H$ from earlier
reactions, by stochasticity. Its difference from the group predictor
is at most $54H+\theta$. The true rate and the group's computed rate
thus differ by at most

$$
220\left[(2+1600\sigma)(Z_k+54H)+\theta\right].
$$

This proves the induction after charging that rate error and any endpoint
jump. Applying Section 2 once more with the final additions included
proves the bound $E$ on the raw pulse endpoint, including every spent
bath. This closes the small-error condition without needing a fine
trajectory to check it.

### Conservative endpoints and observations

The raw endpoint may have very small values outside the physical range.
For each coordinate intersect its interval of radius $E$ around the
raw value with $[0,1.2]$ for each reactant, $[0,1]$ for the tracer and
$[0,C]$ for the solid. Include the spent baths for the liquid fields.

A feasible point with the required totals exists. Consider just this
pulse run exactly from its **approximate corrected** starting state
and fresh baths. The same certificate applies with smaller or equal
starting error, so this local solution belongs to the intervals.
Indeed at the start its liquid concentrations are at most
$1.023+0.001$ and its reactant difference is at most $1+0.002$ by
induction from the true history. The equilibrium argument of Section 1
then keeps both concentrations below $1.06$ on this pulse. Its totals
are exactly the required ones. This local solution is only a witness
in the proof.

To construct the point, let $\mathcal A,\mathcal B,\mathcal M,\mathcal T$
be the intervals of possible volume sums of the individual fields,
obtained by summing lower and upper endpoints separately. Let $I_A,I_B$
be the starting totals of each dissolved reactant plus solid, and $I_T$
the starting tracer total, all with fresh baths included. Choose the
left endpoint of

$$
\mathcal M\cap (I_A-\mathcal A)\cap(I_B-\mathcal B)
$$

as the total solid $M_c$. Here subtraction from a scalar reflects an
interval. For each array interpolate between its lower and upper vectors
with a single fraction chosen to attain the respective target
$I_A-M_c,I_B-M_c,M_c,I_T$. A singleton sum needs no interpolation.
This deterministic correction costs $O(n^3)$, preserves all three
totals and moves no coordinate by more than $E$. The error to the true
history is therefore at most $2E=e_{\rm out}$, as used for the next
pulse. The correction is global and need not represent actual local
transfers at intermediate times.

The signed inward amount on an attached patch is
$0.05\,(u_{\rm fresh}-u_{\rm spent})$ using corrected spent
concentrations. The corresponding normalized
error is at most $e_{\rm out}$, with zero flux at a reflecting port.
The three liquid means have the same error bound and the normalized
solid mean has error at most $4e_{\rm out}$. Thus each of the
$24\times3+4$ numbers is within 0.004. Even subtracting two such
readings for a matched control costs at most 0.008. Replacement occurs
only after these readings. No earlier drives or precomputed specimen
responses enter the state.

## 5. Why the check eventually passes and what the algorithm costs

Write $P_*$ for the fixed number of pulses and $T$ for their fixed total
physical duration. Each pulse uses at most $1+2t/H$ blocks once
$\delta\le H$, since $\lfloor H/\delta\rfloor\ge H/(2\delta)$.
In particular $q\rho\to0$. The recurrence gives, with
$A_*=220(2+1600\sigma)$,

$$
Z_N+54H \le e^{A_*t}
 \left(e_{\rm in}+54H+220t\theta+q\rho\right).
$$

This follows by shifting by $54H$ and bounding the geometric growth
by $(1+\delta A_*)^N\le e^{A_*t}$. The next input is at most
$2(1+1600\sigma)(Z_N+54H)$. Iterating the scalar bounds from zero
for fixed $P_*$ gives a uniform bound on the guarded quantities of order

$$
(1+\sigma)^{P_*+1}
 \exp\!\big(O((1+\sigma)T)\big)
 \left(H+n^{-6}+H^{-1}n^{-18}\right).
$$

This tends to zero because $\sigma=O(\sqrt{\log n})$ and
$H=\exp(-\Theta((\log n)^{3/4}))$. One can evaluate these recurrences
even before any guard has passed. The limit proves all guards for
sufficiently large $n$. The previously conditional error proof then
applies. No smallness assumption on the drives was used.

The preflight costs $O(P_*+Tn^2)$ scalar steps. Geometry, clean
initialization, graph construction per block and conservative output
per pulse each require $O(n^3)$ operations per occurrence. There are
$n^{o(1)}$ blocks and $n^{o(1)}$ groups per block. Their boundaries can
even be selected by a scalar scan of the fine indices. For each block
generate the walk probabilities for $j=0,\ldots,M$ by averaging the
two neighboring entries of the previous row. Folding signs and moving
the tail to degree zero costs $O(M^2)$ total arithmetic, at most
$O(n^4)$ per block. Retain the rows needed for group forecasts and
accumulate the reversed, disjoint exponent ranges for the forcing sums.
This needs only one running walk row and $O((1+\#\text{groups})(L+1))$
polynomial coefficients, besides the grid arrays.

Apply each polynomial by the recurrence $T_0=1$, $T_1=x$,
$T_{l+1}=2xT_l-T_{l-1}$. Degree $L=O(n\sqrt{\log n})$ costs
$O((L+1)n^3)$ operations including all interior and bath exchanges
and vector additions. There are a constant number of applications per
group plus the block heat solve. Forecasts and forcing contributions
can be processed one group at a time. This gives $n^{4+o(1)}$ total
arithmetic as an upper bound and $O(n^3)$ words of storage. The guard
and all coefficient work are included. The dyadic schedule parameters
and integer roots can also be generated by integer comparisons with
polylogarithmic overhead. Exponentials and logarithms in the estimates
need not be evaluated to run the test.

On a failed check the cost includes preflight and the full
$\Theta(n^3\sum N)$ reference, which is $\Theta(n^5)$ at fixed positive
total time. Such failures are confined to a finite initial range of
mesh sizes for each fixed schedule length and duration list. The
constants are large enough that this fact supplies no useful crossover
prediction. The operation count assumes exact real arithmetic with
unit-cost scalars, including the frozen geometry inputs. It excludes
bit complexity, roundoff analysis and elapsed-time claims. A floating
implementation would still need its own error control. The result gives
no continuum error bound, guarantee for a growing number of interventions
or unbounded time, or claim about spatial compression or preserving
the full microscopic history.
