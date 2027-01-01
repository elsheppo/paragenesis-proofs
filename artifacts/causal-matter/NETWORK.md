# What does it cost to predict a growing network?

Revision 1. Start with a counterexample, fix exactly what the observer has to predict, then count bits. The resulting theorem also applies when an uncertain rate persists through many different active sets. The physical construction below is a subclass. Separate the mathematical query strategy from its bounded Rust implementations.

## A two-route physical family

Two reflecting cubic banks of side n have unit mixed volumes at the sites of $\{0,\dots,n-1\}^3$. Nearest-neighbor conductance is 1/8. Join their corner feeders $F_1,F_2$ by another 1/8 link. Add a loop of unit links

$$
 F_1 \longleftrightarrow G_1 \longleftrightarrow B
 \longleftrightarrow G_2 \longleftrightarrow F_2.
$$

The two gates and B each have unit storage and unit wall loss. Every lattice site has a unit-link chain to two more mixed volumes $u_i,v_i$ in that order. A tip at v is either reflecting ($r_i=0$) or connected to an absorber through a prism of length $2-x_i$, $0\le x_i\le1$, so $r_i=1/(2-x_i)$. Length and existence are unknown. With unit diffusivity, unit area, constant terminal values and reflecting sides, the linear axial profile is harmonic, and uniqueness follows by the energy identity. Its exact integrated conductance gives this formula. A depth d prefix leaves length uncertainty $2^{-d}$ and conductance uncertainty between $2^{-d}/4$ and $2^{-d}$. This is a **continuous spatial connector model**, with perfect mixing at junctions and zero transit storage. The length error is propagated through changes of topology below. There is no assertion about the error of replacing an arbitrary transient pore by this idealization. See [APERTURE](APERTURE.md) and [TRANSFER](TRANSFER.md) for rougher boundaries.

Initially solute $c=1$ and precursor $p=1/4$ throughout. For unit ticks of backward Euler, use
$$
 p_t=8p_{t-1}/9,\quad A_tc_t=c_{t-1}+p_t/8,\quad
 A_t=I+L_{\rm live}+\operatorname{diag}(\text{loss}).
$$
Restrict loads to survivors. The symmetric graph Laplacian uses the positive sign. Deposit each loss times $c_t$ at its wall. When a site captures at the end of a tick, keep its full deposit including overshoot, seal its residual liquid and precursor in an inert inclusion, and turn every surviving neighbor's link to it into an equal-strength absorbing wall. Thus deletion leaves every surviving diagonal unchanged. Summing the equations cancels paired exchanges. Loss equals the fall in total active inventory before capture, then capture transfers the remainder to the trapped account. Active plus deposited plus trapped mass is invariant. The mechanism assumes enough solid storage for overshoot and prescribes a connectivity change at a dose. It does not derive a crystal shape from the dose.

* B and lattice sites stay fluid. Gate a closes at the first cumulative wall dose at least $h_a>0$. Decisions are simultaneous. The gate dose at a live gate is its own loss, since it has no captured neighbors. Cutting the last route isolates B, which continues to react with three wall losses, solute and unreleased precursor. Retaining just the time of isolation would lose its subsequent curve.
* In the fast growth law u and v capture at wall dose 1/8. At tick one all full row sums are in $[1,2]$. Positivity gives $c_1\ge37/72$. A present v therefore captures, while an absent v has zero loss. The newly exposed wall makes u capture at tick two since $c_2\ge(37/72+2/81)/4>1/8$. Absent pairs stay fluid. This crosses the v to u interface and changes which lattice walls draw mass. No hidden gate timestamp is supplied by the oracle.
* A second law allows public passivated sites with reactive surface but sufficient capacity to remain fluid through T. The unmeasured length there affects **every** solve. Arbitrary patterns of the two laws can coexist. In either law the survivor mask away from the gates is computable from the local presence alone. Gates are driven by the full coupled state.

**Inputs and task.** Each of the $2n^3$ independent coordinates costs one bit for presence, then one bit per consecutive binary digit of x if present. Both expansions of dyadics are allowed, so every closed cylinder endpoint is attainable. No distribution, promise of uniformity, gate signal, derivative or seed is free. T is fixed (12 in the tests). Report **both** first gate ticks, with $T+1$ for no event, and an interval of full width at most $\epsilon>0$ for every cumulative B deposit. This implies the last-route time. A successful transcript must be correct on every completion, including ties under the stated convention. A universal strategy can run indefinitely on undecidable ties. Arithmetic, oracle calls and stored words are different costs.

## Why two extreme geometries can lie

Fast law, $n=1$, thresholds $(39/64,31/32)$. A one means present with $x=1$. The independent [full solver](examples/network_reference.rs) checks the four schedules with rational arithmetic. Values below are rounded.

| Shape | Gate 1 | Gate 2 | Last route | B deposit through tick 12 |
|---|---:|---:|---:|---:|
| 00 | 1 | 2 | 2 | 1.442695 |
| 01 | 1 | 3 | 3 | 1.475980 |
| 10 | 2 | 2 | 2 | 1.396754 |
| 11 | 2 | 2 | 2 | 1.363122 |

The two uniform worlds agree on cut time, and their range misses the mixed high dose by over 0.033. At $n\ge2$, replacing the second threshold by 63/64 gives the same four gate schedules when each arm follows its own bit inside a radius-eight diamond, with **any** outside geometry. The interval test checks n from 2 through 9. Every larger n has the same public local rows including omitted degrees, also checked at $2^{20}$. The schedule statement extends to those cases. The numerical B values in the table are only for n equal to one.

There is a stronger *valid* corner rule for the two physical laws. Among completions with common past gate decisions, increasing r at any site weakly reduces concentrations on common live sites, until the next decision. At tick one use inverse positivity. Subsequently, deleting more sites takes principal submatrices, with smaller loads on remaining sites, and larger surviving diagonal losses can only decrease the solution. This follows directly by restricting the less absorbing solution as a supersolution. The same comparison holds for gate doses up to the next test and B through that prefix. If the least and most absorbing completions have identical **individual** gate schedules, a first disagreement in an intermediate world is impossible. The B extrema are then attained at these endpoints. If those two schedules differ they already witness ambiguity. This characterizes a transcript in the full rectangular model exactly. Solving the two full endpoint worlds may still be far too expensive.

## A general information theorem

The following proof uses more than spatial decay. It must also recover a sensitivity on the unknown actual history from a calculation on an observed subdomain. It works for time-dependent chemistry on any graph family meeting these conditions.

1. There are a fixed number of monitored terminals, a uniformly bounded total number of tests and outputs, and a fixed horizon. Balls of radius R around them have at most $C\min(n^D,(1+R)^D)$ rows and coordinates for some fixed D. Use the same presence and binary names with $r_i=1/(2-x_i)$ when present. Each coordinate changes a single local diagonal by $r_i$ at a distinct site $v_i$ while it participates. One may include a known binary participation mask at each tick. Public linear operators have nonpositive off-diagonals, are symmetric, and on live rows $I\le A_t$ in quadratic form, $A_t{\bf1}\ge{\bf1}$ and $(A_t)_{ii}\le a$ for fixed $a>1$. Edges are local in a common known bounded-step metric through all ticks. Retain omitted diagonals at artificial cuts. The bounded extra layers needed to learn row data count as part of the ball. Saturate the ball when the whole finite instance fits.
2. After local presences and earlier **reported** gate decisions are fixed, local active rows, links, source and participation are known apart from the diagonal terms above. Embedding deleted rows and columns as zeros in inverses, the state is $c_t=K_t(c_{t-1}+f_t)$ with $K_t=A_t^{-1}$ on survivors. Sources and initial loads are nonnegative, known locally and independent of length digits on that branch. Every exterior neighbor uses a known uniform upper ceiling, even when it never participates in a tip loss. The previous state is restricted to living sites. All participating concentrations in full histories are between constants $0<c_*\le c^*$ uniform in n and inputs. The same upper bound can be chosen for truncated forward solves with admissible exterior loads. For the corner-feeder example $a=4$, $c^*=5/4$ and successive positive releases divided by four give a lower bound at fixed T. Exterior upper boundary values can use the time-specific bound $1+1/4-p_t$.
3. Each reported gate has a first-hit threshold on a nonnegative linear dose with locally known weights, offsets and threshold on the current prefix. Include all active gate tests up to and including capture or horizon, and every continuously bounded output. Denote them by s, with $Y_s=\sum_{a'=1}^{t_s} b_{s,a'}^\top c_{a'}$ plus a known constant. Weights are supported near the terminals, nonnegative and uniformly bounded in total. These hypotheses exclude sign-changing responses and arbitrary unreported, digit-driven remote switches. Different unresolved presence patterns can produce different internal histories throughout. Monotonicity in presence is unnecessary for the theorem.

For gate tests let $\eta_s$ be the true absolute distance from threshold, for continuous outputs the required full width. Put
$$
 \eta=\min(1,\min_s\eta_s)>0,\qquad
 L=1+\log_2(1/\eta),\qquad M=\min(n^D,L^D).
$$
Use the actual branch only in stating the cost. Define causal adjoints and normalized weights
$$
 W_{s,t}=\sum_{j=t}^{t_s}b_{s,j}^{\top}K_j\cdots K_t,\quad
 H_{s,i}=\sum_{t:\ i\ {\rm participates}}(W_{s,t})_{v_i},\quad
 F_i=\max_s H_{s,i}/\eta_s.
$$
Let $S=\sum_{i\ {\rm present}}[\log_2(M F_i)]_+$, taking zero at $F_i=0$. Write C for the shortest sound transcript on that input, Q for the cost of the **same adaptive algorithm for all inputs** described below. Count presence bits as well as length digits.

$$
 \boxed{\quad S-O_{T,\mu}(M)\ \le\ C\ \le\ Q\ \le\ S+O_T(M).\quad}
$$

Constants also depend on the fixed structural bounds. Only the lower bound uses $\mu$. At every potential stopping prefix including zero digits the actual x must have at least a fraction $\mu>0$ of the remaining interval toward the adverse end for a gate test that enters the bound. That is the upper x end at capture, lower x end before capture. No balance assumption is needed for the continuous outputs. More generally take the maximum defining F for the lower bound over just those outputs with applicable adverse alternatives. Binary tails 0101… have $\mu=1/3$. For arbitrary names the upper bound still holds.

### Necessity from physical alternatives

Keep actual presences, even for unread sites. With $d_i$ digits read (zero if unread), simultaneous endpoint completions are possible. If any such completion changes an event the transcript was already unsound. Otherwise the branch is fixed, including all hidden masks determined by presences. Subtract the two dynamics, using the actual inverses and primed concentrations on the alternative. Iterating the difference gives the **exact** identity
$$
 Y_s-Y_s'=\sum_t W_{s,t}\,\operatorname{diag}_t(r'-r)c'_t .
$$
Only participating entries occur. Taking the two ends against the actual point and adding, positivity and $dr/dx\ge1/4$ imply $\sum_i H_{s,i}2^{-d_i}\le4\epsilon_s/c_*$ for an interval output. For a gate, move to the adverse end. If the dose changes by more than its margin, a reported event changes. Consequently $\sum_i H_{s,i}2^{-d_i}\le4\eta_s/(c_*\mu)$. Equality can be harmless on the capturing side. Summing the normalized bounds gives $\sum_i F_i 2^{-d_i}\le C_0/\mu$. On the q indices with $MF_i>1$, AM–GM now gives
$$
 \sum_i d_i\ \ge\ S-q\log_2(C_0 M/(\mu q)).
$$
Take the subtracted term as zero if q is zero. It is bounded above by a constant times M. Below we also show $q=O_T(M)$, giving the sharper loss $O_T(M(1+\log(1/\mu)))$ for variable balance. This argument uses complete solutions on feasible inputs. A box of unrelated row extrema would not justify necessity.

### Locality and a computable exterior bound

On the active rows $P_t=I-A_t/a$ is nonnegative and has row sums at most $\rho=1-1/a<1$. The Neumann expansion $K_t=a^{-1}\sum_{j\ge0}P_t^j$ gives nonnegative inverses with both row and column sums at most one. Restriction to any ball can only reduce inverse entries on that ball, since all internal walks remain available to the larger problem. This also holds for products of different inverses, with zeros for deleted sites. A product of k inverses connecting sets at graph distance at least r has row mass between those sets bounded by
$$
 D_k(r)=a^{-k}\sum_{\ell\ge r}{\ell+k-1\choose k-1}\rho^\ell.
$$
Count all choices of the k walk lengths. Each term with total length below r vanishes. For fixed k the tail is at most $C_k(1+r)^{k-1}\rho^r$. These estimates imply $MF_i>1$ only within $O_T(L)$ of a terminal. In particular $q=O_T(M)$.

Take all local presences inside a ball of radius R, including any fixed halo needed for masks. Keep couplings to omitted neighbors in the diagonal, replacing external values at each tick by zero and by a known concentration ceiling. For one output use the same certified prefix in both local solves. If the shell is at distance at least r from its support, a valid exterior contribution is
$$
 E_{R,s}=c^* a\sum_{j\le t_s}\|b_{s,j}\|_1\sum_{k=1}^j D_k(r).
$$
It is zero if there are no missing links. A tighter choice is the actual upper-minus-zero response to that exterior forcing with the **lower** allowed rates on the known prefix. It is bounded by the displayed expression. These choices account for every return from the unobserved region, with no promise about its topology or internal concentrations beyond the ceiling. Use a monotone bound for progress, or recompute it at the current lower rates.

### Constructive strategy and the cost of learning the weights

Use doubling radii. Read presences once and retain all earlier bits. Write $\Delta_i$ for the present width of the rate interval. No pilot precision is required. Process decisions chronologically, withholding any uncertain decision. With the known branch, lower and upper rates and the two exterior choices give forward bounds. For a failed test s compute the adjoints U on the ball at the lower rates, just as in the formula for W. Write
$$
 U_i=\sum_{t:\ i\ {\rm participates}} (U_{s,t})_{v_i},\quad
 w_i=U_i\Delta_i,\qquad w=\max_i w_i.
$$
Use $N_R$ at least one, the number of local candidate coordinates or a public upper bound of the same order. If $N_R w<E_{R,s}$, enlarge the ball. One may instead compare $\sum_i w_i$ to the exterior in this step, with the same inequalities for the costs. Otherwise read one more digit at every site with $w_i\ge3w/4$ and repeat. Use the maximum over an empty list as zero. In exact arithmetic a failed test with zero exterior and zero w is impossible. The controlling inequality is
$$
 \eta_s\le c^* \sum_i w_i+E_{R,s} \le c^*N_R w+E_{R,s}.
$$
Indeed the true value is enclosed, and the same difference identity bounds the interval width by comparing the two local rate endpoints with a common exterior and accounting for the boundary difference separately. Before enlarging, $\eta_s\le(1+c^*)E_{R,s}$. Therefore the final radius is $O_T(L)$, since the exponential bound holds with $r\ge R-O(1)$. Presence cost is $O_T(M)$.

To charge a marked bit to actual information, denote actual-rate local adjoints by V. The adjoint recurrence is $U_{s,t}=(b_{s,t}^\top+U_{s,t+1})J_t$ for the lower-rate inverse $J_t$. Subtraction yields
$$
 U_{s,t}-V_{s,t} =
 (U_{s,t+1}-V_{s,t+1})K_t^{\rm loc}
 +U_{s,t}\operatorname{diag}_t(r-r^-)\,K_t^{\rm loc}.
$$
The new source in each component before multiplication is at most w. Column sums at most one give $0\le U_i-V_i\le T^2w$. Actual full adjoints dominate V by the internal-walk argument. At a marked site $w\le4U_i\Delta_i/3$, so once **that site alone** has $\Delta_i\le1/(8T^2)$, one has $H_{s,i}\ge U_i/2$. This does not require a similar resolution elsewhere. Charge the first $\lceil\log_2(8T^2)\rceil$ digits at any site to the additive term. For a single participation tick common to all tips the bound is $U_i-V_i\le w$ and $\Delta_i\le1/2$ already yields $H_{s,i}\ge U_i/3$. Thus at any subsequent marked read
$$
 \eta_s\le(1+c^*) N_R w\le C_T M H_{s,i}2^{-d_i}.
$$
Charge the last such digit at each site. Taking the maximum over s and adding one per visited site gives $Q\le S+O_T(M)$. No actual margin, environment, history or Green function is supplied to the strategy.

At a fixed ball the maximum w for each pending test decreases by at least a factor 3/4 per marked batch for that test. The largest child conductance width is at most 2/3 of its parent and U cannot increase. With the displayed exponential shell bound (or a positive comparable floor when a shell exists) there are $O_T(R+1)$ batches per scale before expanding or certifying, and $O_T(L)$ at the final ball. Alternatively a failed test that actually marks must have $w\ge\eta/((1+c^*)N_R)$, giving $O_T(L)$ batches per scale even with the tighter exterior bound. With the analytic shell bound this totals $O_T(L)$ forward and backward batches, each taking a bounded number of solves on at most $O_T(M)$ rows. For example dense exact elimination gives a conservative $O_T(L M^3)$ arithmetic and $O_T(M^2)$ storage bound. This assumes direct enumeration and local row access. Bit complexity of arithmetic is separate. On a finite ball simpler sparse enclosures are practical. Exact equality can defeat any finite precision claim.

### Reading the asymptotics

In the two-bank family put $k_i=(K_1)_{B,v_i}$. A shortest path gives $k_i\ge 4^{-5}32^{-|i|_1}$ where the norm measures lattice distance to the feeder. For any active gate or B test, the first contribution is at least $k_i/4$ by the adjacent gate row. For the upper bound all later inverses are dominated by $K_1$ on the full space. Expand $K_1^j$ in powers of $P_1$ as above. Below $40(1+|i|_1)$ steps the binomial factor is $O_T((1+|i|_1)^{T-1})$. The remaining exponential tail is smaller than a constant times the shortest-path bound. The B row bounds each gate entry above by $4k_i$. Hence $F_i$ lies between $k_i/(4\eta)$ and $C_T(1+|i|_1)^{T-1}k_i/\eta$ when $\eta<1$. Equivalently
$$
 Q=\sum_{i\ {\rm present}}[\log_2(k_i/\eta)]_++O_T(M\log(2L))
$$
for fixed or inverse-polynomial balance in L. If $\epsilon$ is the smallest tolerance, using only B at tick one for the lower bound gives this last formula for **all** names. Positive density in a sufficiently small constant times L ball gives $\Theta(M L)$, so the leading relative gap vanishes. In particular the worst-case order at dimension three is $L^4$ for large banks and $n^3 L$ after the boundary is reached. A fixed positive gate margin is available, for example with the two-gate schedule certified above for uniform present patterns, or with public thresholds above all doses. An all-absent input at fixed positive margin instead costs $\Theta(M)$ as $\epsilon\to0$. Every unread presence with $k_i/2>\epsilon$ can individually alter the first B value by more than the tolerance by switching to a unit sink. The algorithm needs only presence queries in this case. See [SHAPE](SHAPE.md) for leading constants.

**Limits.** The exact gate report matters. A change of one gate need not alter the joint cut. A dyadic input already at the harmful end of its prefix can certify a near-tied inequality one-sidedly at bounded precision. For example take one present tip at x equal to one, the rest absent and known by query in a fixed small bank. Set its adjacent gate threshold just below that tick-one dose, with a second threshold above all doses and a loose B tolerance. The worst possible remaining length at that tip is already represented. Presences alone fix the event as the margin tends to zero. A universal two-sided formula using the margin without the attainable-tail condition would diverge. The theorem assumes a bounded number of reported tests, strictly positive storage or screening, positive participating concentrations, independent input cylinders, and a fixed horizon. It gives an additive guarantee. Sparse instances need not have a small relative gap.
