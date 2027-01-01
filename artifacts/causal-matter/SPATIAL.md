# What has to be known to predict the last open route?

Version 1. A deterministic information bound for a growing three-dimensional graph, with a separate sufficient condition on general meshes.

A measurement reveals one specified piece of geometry. The observer must give the exact first **post-step** loss of the path into B and an interval of full width at most $\epsilon>0$ for every cumulative B deposit through tick $T$. All public parameters stay fixed when answering counterfactuals. The solver has to work on the whole Cartesian product of inputs. Bits may be inspected in any adaptive order. No distribution, public generator for the hidden bits, global geometry summary or cost-free observation of uptake is supplied.

In the cubic family below there are $N=n(n+1)^2$ possible side passages. Let $m$ be the distance from first-tick gate uptake to its threshold, and $\eta=\min(1,\epsilon,m)$. For $m>0$ the constructive bound is

$$
1+Q=O\left(1+\min\{N,(1+\log(1/\eta))^3\}\right).
$$

This bound is tight up to constants on worlds with a positive density of switches able to move the gate in the adverse direction. The chemistry part holds with matching order on **every** world even when only the chemistry output is requested, provided no information about the actual cut is supplied. The fixed gate at 1/8 is a special case with a public cut on the entire family. Revealing the actual cut for free can invalidate the lower bound. For instance, in the critical-cut construction of §3, a cut at one identifies the all-zero input. The lower bound uses realizable changes of geometry, including a family that forces all $N$ reads just for the cut. An exact test of whether a particular partial observation is sufficient uses two attainable completions. The local algorithm certifies sufficient observations without solving either full completion.

The statements distinguish real-arithmetic query complexity from finite arithmetic and the work of computing the certificates. The observed site B is a single terminal. The cubic lattice has cycles and competing sinks but one final gate. The topology of the interior can change in many places. Arbitrary downstream volumes, an arbitrary number of cross-cuts and continuous moving boundaries are outside the matching bound.

## 1. A sufficient radius on irregular meshes

Use a known finite supergraph of possible diffusion and growth contacts. A hidden assignment gives the initial phases and can also specify local coefficients. Require that querying a neighborhood fixes its initial states, inventories, capacities, and all data needed for each row with its neighbors in that neighborhood. Transport coefficients, growth coefficients, contact status and parent selection must agree whenever the local **discrete** pre-step phases, labels and public data agree. No unstated comparisons against continuous fields are allowed. Liquid concentrations can differ even on an identical local mask. The graph used to test paths has fixed positive links between surviving fluid sites and can only lose paths. Sites freeze irreversibly and keep their previous uptake. Sites still fluid retain their two chemical fields even after isolation.

At each positive-volume fluid site the precursor and mobile balances have the form of [the implicit reactor](FLUX.md). The diagonals before adding incident fluid conductances are $(1+\lambda)V_i$ and $V_i+F_i+\kappa_i$. The nonnegative coefficients are known on a shared local front, with common conversion $\lambda$ and total uptake coefficient $\kappa_i\le\kappa_*$. The sources are $V_i p_{i,t-1}$ and $V_i c_{i,t-1}+\lambda V_i p_{it}+F_i b_t$. All liquid fields lie between zero and their respective ceilings $P^*,C^*$. Suppose a uniform bound for either species in every eligible mask is

$$
\frac{\sum_j g_{ij}}{d_i+\sum_j g_{ij}}\le\theta<1,
$$

where $d_i$ is the diagonal before fluid edges. Time steps are one. The ceilings may be taken from the maximum principle. Arbitrary new long-range contacts would violate the neighborhood hypothesis.

**Erosion lemma.** Fix an observation set $S$, a horizon $T$ and positive integer $K$. Compare any two completions agreeing within graph distance $2KT$ of $S$. Designate one as reference. At step $t$ retain sites of distance at most $2K(T-t)$. Put

$$
H=(1+\lambda)P^*+C^*,\qquad
D_t=\kappa_* H\theta^K t(t+1)/2 .
$$

Require the reference's absolute gap from capacity immediately after adding the current uptake to exceed $D_t$ at every retained, initially fluid-on-this-step site. Then all retained captures and parent labels agree at that tick and each retained cumulative uptake differs by at most $D_t$. The rest of the two histories may diverge.

*Proof.* Assume shared pre-step states on the previous retained set. For a scalar solve, if the local absolute load difference is at most $d_i b$, subtract the constant $b$ from the absolute solution difference and take its positive part. The resulting error at any common interior row is at most $\theta$ times the maximum neighboring positive error. A path of $K$ such comparisons leaves at most the field ceiling times $\theta^K$. After eroding $K$ layers for precursor and then $K$ more for mobile, the individual error bounds satisfy

$$
E_{p,t}\le E_{p,t-1}/(1+\lambda)+P^*\theta^K,
\qquad
E_{c,t}\le E_{c,t-1}+\lambda E_{p,t}+C^*\theta^K.
$$

Starting at zero, their sum is at most $tH\theta^K$. Summing the mobile contribution to uptake proves the claimed $D_t$. The strict margin forces the same decision. Parent choice uses the still common pre-step neighborhood. Previously frozen sites retain their earlier bound. This closes the induction.

One can construct the reference on the measured neighborhood by closing its artificial outer faces if this preserves the assumed ceilings and local laws. The proof treats that boundary as unconstrained, with no comparisons there. Use $D_T$ on either side of a reference value, plus its numerical error. A sum over $S$ costs at most $2|S|D_T$ in full width before numerical slack. For a global cut at $s$, include in $S$ an open path just before $s$ and a closed vertex separator at $s$ that blocks **every** possible path in the public supergraph. Irreversibility handles all earlier and later path tests. An open path at the horizon certifies no cut. Discovering these witnesses can cost extra. A reference path alone cannot rule out a bypass.

The discrete-law condition is essential. Take a path 0 through 41 with unit volumes and edges, no precursor or feed, T=2, K=10, S consisting of site 0, all capacities 1/4. The reference starts with mobile concentration one everywhere. The alternative changes only site 41 to 0.9. Suppose a different constitutive model switches on unit uptake at 0 precisely when its **previous** concentration is below one. No other site absorbs. Tick one has no uptake, but strict positivity of the connected implicit inverse makes the alternative value at 0 strictly less than one. Tick two then captures 0 in the alternative since even the constant subsolution 0.45 exceeds capacity. The reference margins 1/4 exceed $3(2/3)^{10}$ and the two initial states agree through distance 40. The hidden constitutive guard defeats the lemma if its hypotheses are removed. Likewise an unguarded tie rule using tiny fluid differences cannot be justified by a dose margin.

[`Erosion::check`](src/spatial.rs) evaluates the outward error recurrence from supplied one-sided constants and certified lower margins. A failed margin voids the horizon certificate. The function does not construct these inputs or find the witnesses. At fixed horizon, fixed $0<\theta<1$ and a bounded observation set, a graph with cubic ball growth requires at most order $\log^3(1/\eta')$ sites for sufficiently small prescribed gap and tolerance scale $\eta'$, subject to these hypotheses. The constant can deteriorate without bound as the mesh spacing shrinks, the horizon grows or event margins vanish.

## 2. A family with an attainable lower bound

Place junctions at $4(a,b,c)$ for $0\le a,b,c\le n$, $n\ge1$. Subdivide each nearest-neighbor junction segment into four unit edges. For each positive x segment starting at $u=(a,b,c)$, $a<n$, its midpoint is $i=4u+(2,0,0)$. A query reveals whether $i+(0,1,0)$ is fluid (one) or an inert wall (zero). Put a permanent grain at $i+(0,2,0)$. Add a gate $v_1=(-1,0,0)$ and B at $v_0=(-2,0,0)$, each with a grain one unit in the negative y direction. The inlet is the origin. Use the six axial contacts only. Unspecified space is insulating. Each missing side fluid cell has a compensating isolated unit of fluid, with identical initial contents, no grain and no exchange. This fixes total inventory across worlds. Its location plays no role in transport.

All fluid volumes, fluid conductances and uptake per grain contact equal one. Initially $p=1/4$ everywhere, $c=1$ on the backbone and terminals, and $c=0$ in the side or compensating cells. There is no external feed. Uniform precursor on the surviving fluid gives $p_t=p_{t-1}/(1+1/8)$ for any nonnegative precursor conductance. With $k_i$ current grain contacts, the mobile balance on each active site is

$$
(1+k_i)c_{it}+\sum_{j\ {\rm fluid}}(c_{it}-c_{jt})
=c_{i,t-1}+p_t/8.
$$

Add $k_i c_{it}$ to its deposit. Capture synchronously at or above capacity. Keep the entire dose including overshoot and trap all remaining solution at capture. Any deterministic parent tie rule suffices since each new grain has the same unit contact coefficient. Cancellation of internal fluxes and $p_t+p_t/8=p_{t-1}$ conserve mobile plus precursor plus trapped solution plus precipitate. Every possible side is independent of the others at input, but transport couples all of them during growth.

Capacities are $1/20$ on sides, $1/8$ on backbone sites, $\tau\in[1/8,3/4]$ on the gate and $10$ at B. Take $T\ge2$. The normal gate has $\tau=1/8$ and also allows $T=1$.

### Which sites change state?

At tick one set $b=37/36$. Side elimination gives $c_u=(c_i+1/36)/3$ for an open side attached at $i$. This adds $2/3$ to the diagonal at $i$ and $1/108$ to its load. The remaining backbone and terminal values are in $[b/2,b]$ by testing these two constants in every row. Thus every present side captures. No backbone site yet has a grain contact. Denote the gate's first dose by $G=c_{v_1,1}$. If $G\ge\tau$ the cut is at one.

Otherwise the gate stays fluid for tick two. Each present side now supplies a unit grain contact to its midpoint. Every active backbone or terminal has at most one such sink. The minimum second solve exceeds $b/4$ because its load is at least $b/2+p_2/8$. So the gate reaches more than $3b/4=37/48$ cumulatively and cuts at two. In either case every midpoint with a present side grows across that contact at tick two. If the gate closed earlier, apply the minimum argument to the remaining backbone component, where the origin additionally touches the newly captured gate. Interior histories continue to diverge after separation.

On either cut tick $s$ B has received a single-contact dose per tick so far. After the cut its retained mobile concentration obeys $c_{v_0,t}=(c_{v_0,t-1}+p_t/8)/3$ and it receives twice that concentration in new deposit. Before isolation concentrations are below two, so at most four units have been deposited and less than three remain in B at the cut. Capacity ten can never be reached. A change in pre-cut inventory affects the entire later curve.

### Exact local elimination

Write $x,y$ for endpoint values on a segment. Let $r_a,r_m,r_c$ be the loads of its three intermediate sites from near to far, and $\delta$ the extra sink on the midpoint. The three intermediate values satisfy

$$
D=7+3\delta,\qquad
m_{\rm seg}=\frac{x+y+r_a+3r_m+r_c}{D},\qquad
a=\frac{x+r_a+m_{\rm seg}}3,\qquad
c=\frac{y+r_c+m_{\rm seg}}3 .
$$

The segment adds $(2D-1)/(3D)$ to the endpoint diagonal, $1/(3D)$ to its neighbor weight and $r_a/3+(r_a+3r_m+r_c)/(3D)$ to its load. At tick one the loads are all $b$ except for $1/108$ added to $r_m$ when a side is present. For terminal loads $r_0,r_1$ and origin value $x_0$,

$$
c_{v_1}=(3x_0+3r_1+r_0)/11,\qquad
c_{v_0}=(x_0+r_1+4r_0)/11.
$$

Eliminating the terminals adds $8/11$ to the origin diagonal and $(3r_1+r_0)/11$ to its load. The first-tick segment coefficients are

| Side | Diagonal | Neighbor weight | Load |
|---|---:|---:|---:|
| Absent or no slot | $13/21$ | $1/21$ | $37/63$ |
| Present | $17/27$ | $1/27$ | $173/324$ |

At tick two with a surviving gate, $D=10$ at a changed midpoint, $7$ elsewhere. Each site load is its actual stored first value plus $2/81$. The first segment formulas recover all required storage from neighboring junctions.

### A sharp test on any transcript

Turn one zero into a one. The first reduced system $Ax=f$ gains $2/189$ in both diagonal and off-diagonal entries of the two affected rows, with each affected load decreasing by $121/2268$. Its inverse is nonnegative. Consequently all first-tick junction values decrease weakly. Both terminal values decrease. On the changed segment the new denominator is nine instead of seven and the numerator gains at most $1/36$. Since the old numerator was at least $5b$, the midpoint and both intermediate neighbors decrease as well.

The extreme completions of any partial assignment set every unqueried bit to zero or every unqueried bit to one. The cut is nondecreasing in the bits. If both completions cut at one, B's remaining evolution preserves the order. If both cut at two, the entire backbone and both terminals are active in every second solve. More present sides increase the second diagonal sinks and decrease the common-site loads. Comparison orders the second solution. Subsequent B trajectories again preserve order. In either case the cumulative gap is nondecreasing through $T$.

Thus an exact observer can stop **if and only if** these two completions agree on the cut and their terminal cumulative B values differ by at most $\epsilon$. The completions are feasible. Their coordinate intervals suffice by order, and either violated requirement gives an indistinguishable pair. There is no ordering claim for B across different cut times. This exact test may require global arithmetic, so the implementation uses a sufficient local certificate instead.

## 3. Information forced by one hidden passage

Write $d=a+b+c$ for the junction distance of the start of slot $u=(a,b,c)$. In the first reduced system let $A=D_0-W$ with diagonal $D_0$ and nonnegative neighbor matrix $W$. Every diagonal is at most $43/9$ since the origin has only three neighbors. Every neighbor weight is at least $1/27$. The row sums of $D_0^{-1}W$ are at most

$$
\rho=\frac{6/21}{1+6(13/21)}=\frac{2}{33}.
$$

The same upper contraction holds at tick two. The Neumann series for the first inverse contains the positive contribution of any one shortest path to $u$, hence $(A^{-1})_{0u}\ge(9/43)129^{-d}$. For one flip the load difference minus the matrix difference applied to the original solution, with the sign chosen for old minus new, is at least $121/2268$ on both affected rows and zero elsewhere. Therefore

$$
\Delta c_{v_0,1}\ge\frac{1}{11}\frac{9}{43}\frac{121}{2268}129^{-d}
> \ell_u=10^{-3}129^{-d},\qquad \Delta G=3\Delta c_{v_0,1}.
$$

The inequalities hold at **any** setting of the other bits. On a completed deterministic transcript let $U$ be its unread set. Comparing the two feasible corners by flipping one bit at a time proves the necessary chemistry condition $\sum_{u\in U}\ell_u\le\epsilon$. In particular every bit with $\ell_u>\epsilon$ is mandatory. This last, simpler count is [`required`](src/spatial.rs). It can underestimate the optimum.

For a cut at one the adverse bits are the actual zeros. For a cut at two they are the actual ones. Flipping those bits moves the gate dose toward the other decision. With $m=|G-\tau|$ the unread adverse subset $U_a$ must satisfy $3\sum_{u\in U_a}\ell_u\le m$. If that inequality fails, flipping exactly that subset preserves the adaptive transcript but changes the cut. Strict inequalities in the individual lower bound avoid relying on a tie convention.

For integer $k>0$, the number of slots with $d<k$ is

$$
S(k)-S(k-n)-2S(k-n-1)+2S(k-2n-1)+S(k-2n-2)-S(k-3n-2),
\quad S(j)=\binom{j+2}{3}\ \text{for }j>0,\ \text{else }0.
$$

This is inclusion-exclusion on three coordinates with lengths $n,n+1,n+1$. The count has order $\min(N,k^3)$ by containment between a cube of side proportional to $\min(n,k)$ and the positive simplex. The individual chemistry test gives a matching lower order in $\log(1/\epsilon)$ on every input as $\epsilon$ decreases. For the gate use the radius defined by $3\ell_u>m$. If a fixed positive fraction of the slots in that ball have the adverse direction, the gate bound gives matching order in $\log(1/m)$ too. No such density is assumed in the unconditional upper bound. The all-zero world with a threshold just below its $G$ and the all-one world with a threshold just above its $G$ give instances of both signs, with all bits adverse.

**Exact worst case for the cut.** Let $G_*$ be the publicly specified first dose in the all-zero world, $\delta=10^{-3}129^{-(3n-1)}$, and choose $\tau=G_*-\delta/2$. The threshold lies in range by the terminal bounds. The largest slot distance is $3n-1$. With no side present the cut is at one. Any present side pushes it to two. Thus a transcript on the empty world must query all $N$ bits, even with arbitrarily loose chemistry tolerance. [`critical_cut`](src/spatial.rs) evaluates this Boolean OR reduction for the cut alone. The public threshold is symbolic. Generating it numerically would itself require precision growing with $n$, and is unnecessary for that decision procedure. For a general exactly tied threshold, all reads followed by exact solution of the finite rational systems also suffice, with potentially much higher arithmetic work.

## 4. A local upper certificate

Read just the slots starting at distance $d<K$. All adjacent coefficients needed for every junction with $d<K$ are now known, including those at the outer faces of the ball. Incoming edges start closer to the origin. Initialize first-tick junctions in $[b/2,b]$ including distance $K$, leaving the outer boundary at that interval. Apply the monotone map $x\mapsto D_0^{-1}(f+Wx)$ inside the ball $K$ times. Every iterate includes every actual solution. With $h=b/2$, each first-tick interval at distance $d\le K$ has width at most $h\rho^{K-d}$ by tracing $K-d$ steps toward the boundary. In the normal gate case only the origin is needed, so the active set can shrink by a layer on each iteration.

The resulting gate width is at most $3h\rho^K/11$. If the lower endpoint reaches $\tau$, certify tick one. If the upper endpoint is strictly below $\tau$, certify tick two. Otherwise enlarge the ball. An early cut gives a full deposition spread at most $(2h/11)\rho^K$. The factor two accounts for all future uptake of a difference in terminal mobile inventory, since it decays by $1/3$ on each isolated tick.

For a late cut, use the very same ball and the first-tick intervals from **all** its rows. Start the second solve with $[0,2]$ everywhere, a valid ceiling by the maximum principle. Let $e_{it}$ denote interval widths. The normalized second right-hand side at $i$ has width at most $\max_{j:\operatorname{dist}(i,j)\le1} e_{j1}$. Indeed, reconstruction on any incident segment and at the terminals is nonexpansive in the junction values. Each segment's new load uses first-value coefficients summing to $(D+5)/(3D)\le(2D-1)/(3D)$, bounded by that segment's diagonal increment. The corresponding terminal load factor is $4/11\le8/11$. Division by the full row diagonal gives the assertion.

A walk of length $l<K$ starting at the origin reaches a second load of width at most $h\rho^{K-l-1}$ with weight sum at most $\rho^l$. After $K$ applications the origin's second width therefore satisfies

$$
e_{0,2}\le 2\rho^K+Kh\rho^{K-1}.
$$

For $K=0$ omit the second term. The second terminal width is at most $(e_{0,2}+5h\rho^K)/11$ by the terminal formula. Counting the first deposit and the isolated tail gives

$$
\operatorname{width}(B_T)
\le \frac{h\rho^K+2(e_{0,2}+5h\rho^K)}{11}
\le(1+2K)\rho^K\le(3\rho)^K .
$$

This estimate holds at every horizon. The active graph in the second solve differs across completions in its grain contacts. The argument accounts for that change and the correlated liquid left by the first solve.

For $m>0$, taking $(3\rho)^K<\eta$ forces both requirements in exact arithmetic. The observer need not know $m$. It starts with a radius for the normal curve, checks the two requirements, and on failure increases $K$ to $\max(1,\lceil3K/2\rceil)$. Each measured bit is reused. The final radius has order at most $1+\log(1/\eta)$. For final radius $K$, all passes together use $O(K\min\{(K+1)^3,(n+1)^3\})$ junction updates and $O(\min\{(K+1)^3,(n+1)^3\}+T)$ storage. Computing and checking the $T$ explicit outputs can add $O(T\log(2+K))$ work if width tests cause restarts. The oracle costs are distinct from these arithmetic counts.

## 5. Numerical and independent checks

[The Rust implementation](src/spatial.rs) multiplies first reduced rows by 24948 and second rows by 249480 so all fixed integer coefficients are exactly representable. Remaining positive arithmetic uses outward binary64 intervals, including rational constants, propagation of the stored first solution and the final width comparison. The derivation assumes ordinary IEEE operations without contraction across explicit rounding, overflow or flush-to-zero. The callback must implement one fixed assignment. The code supports $1\le n\le2^{20}$ and at most 4096 ticks. It rejects widths below $2^{-53}$, caps refinement at 16 layers, and returns a refusal for unresolved comparisons or excess widths. These are implementation limits. A refusal is not evidence of physical ambiguity.

[The tests](tests/spatial.rs) independently construct every unit cell using Cartesian coordinates and six axial contacts. They solve the uneliminated rows in reverse order, apply synchronous thresholds, and check inventory including trapped solution and compensating cells. Floating field comparisons allow $10^{-12}$ absolute slack. This test does not use the reduced formulas.

- For $n=1$, all 16 configurations passed exact first-tick checks for both terminal concentrations. Cramer's determinants are reconstructed modulo four primes by the Chinese remainder theorem. The positive matrix has at most 50 rows and determinant at most $5\cdot4^{49}$ by Hadamard's bound. The two replaced determinants are each smaller than 36 times that, safely inside the product modulus. Exact binary long division checks the two adjacent representable endpoints.
- A separate integer interval iteration with 100 fractional bits enclosed every full-graph threshold and every B value at all 16 ticks under two gate settings on those same 16 worlds. The tested near-critical threshold is a binary64 approximation of the symbolic one. Both binary64 values bracketing the exact empty-world dose caused an explicit refusal. A mixed-cut threshold also tested all 81 partial assignments against their attained corners.
- The fixed-gate comparison includes all single flips and the empty world at $n=2$, plus 32 seeds each at $n=3,5,8$ from `0x5a7100` through `0x5a711f`. Including $n=1$ gives 115 worlds. The second ensemble used seeds `0x5a7200` through `0x5a721f`. On each of 96 new worlds the reference placed test thresholds on either side of the first gate dose at distances $10^{-8}$ and $10^{-4}$. All 192 early and 192 late cuts and curves passed. These are adversarial, input-calibrated checks. The observer never receives the reference dose.
- [Fixed-gate costs](evidence/spatial.tsv) use a virtual geometry oracle. At $n=2^{20}$, $T=16$, $\epsilon=10^{-7}$, the algorithm queried 35 of 1,152,923,703,631,151,104 possible bits. Four were independently mandatory by the individual lower test. It used 70 junction updates, 7,400 bytes of owned buffer capacity and a maximum B width of $2.793\times10^{-8}$ rounded up. No full graph of that size was constructed.
- [Gate costs](evidence/spatial_gate.tsv) use the same public threshold for opposite actual geometries. The reference for setting a threshold is the public all-zero or all-one geometry specified in `public_anchor`. The column `precompute_updates` charges this calculation separately. At $n=2^{20}$ with offset $10^{-10}$ on the adverse world, both signs required 120 reads with 20 proved mandatory. Their buffer capacities were 24,329 and 35,993 bytes. The [first pass](evidence/spatial_gate_first.tsv) took 2,600 reads for both. It used a radius $2K$, shrank both solves one layer per iteration, targeted $2\rho^K\le0.875\epsilon$ and doubled $K$ after a failed gate. Reusing one ball with the distance-dependent storage bound and smaller radius increments removed the excess. The first pass is historical evidence. Wall times are medians of 31 calls, excluding output formatting. Buffer capacity excludes the callback, allocator overhead, stack and executable.

Run from this crate with the cached dependencies.

~~~sh
cargo +1.95.0 test --offline --locked --release --test spatial
cargo +1.95.0 run --offline --locked --release --example spatial_cost
cargo +1.95.0 run --offline --locked --release --example spatial_gate
~~~

## 6. Boundaries of the claim

Local matrix decay is established mathematics. [Benzi and Razouk, Theorem 3.4, equation 3.7](https://etna.ricam.oeaw.ac.at/vol.28.2007-2008/pp16-39.dir/pp16-39.pdf#page=9) bound analytic matrix functions by graph distance. [Ozdaglar, Shah and Yu, Theorem 5.1 and discussion on pp. 7–8](https://arxiv.org/pdf/1411.2647#page=7) give local Neumann approximation, geometric error and neighborhood work for a single solution component. [Andoni, Krauthgamer and Pogrow, Theorems 1.3 and 3.1](https://drops.dagstuhl.de/storage/00lipics/lipics-vol124-itcs2019/LIPIcs.ITCS.2019.3/LIPIcs.ITCS.2019.3.pdf#page=13) study randomized local linear-system algorithms and lower bounds in a different information model. The charged-tail argument has close relatives in [Ding et al., Theorems 1–2](https://www.ricam.oeaw.ac.at/files/reports/19/rep19-13.pdf#page=6).

The candidate contribution is the two-sided link between attainable geometry changes, the endogenous gate margin, the post-seal inventory and spatial query volume for this interacting class. The cubic logarithm counts independent slots in a graph ball with fixed screening per step. It is not a resolution-independent PDE estimate. The general erosion certificate requires independently verified local margins, while the matching result uses the special two-step gate and unit reactions. The continuum comparison in [APERTURE.md](APERTURE.md) concerns another physical model. None of the calculations establishes priority, continuum convergence of the evolving lattice, or the cost of obtaining all microscopic histories.
