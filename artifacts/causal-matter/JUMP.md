# Bound the consequences of reactions that were never computed

The [implementation](examples/skip/jump.rs) can skip time even when the original law deposits or releases mineral during the skipped interval. In plain terms, we bound how much the unseen chemistry can move the readings twice over. It takes material out of solution or puts it back. It also changes the paths available for later transport. The second effect is why a bound on mineral mass alone is insufficient.

This is a sufficient condition in real arithmetic, with separate double-precision tests. It covers the [finite-bath law](MINERAL.md) on its actual mesh. The input to the test is a clean specimen or an exactly computed prefix with the baths still connected. It uses the planned future bath replacements. The [score](SKIP_PROTOCOL.md) requires all 76 readings on each exposure, including earlier ones.

## A certificate with no future field samples

Use $m_0$ for the deposit at the proposed start of the jump. As a predictor, hold it fixed, omit all later reaction and keep the remaining durations and bath replacements. First compare the reacting law with this passive predictor run for the exact original step counts. We accelerate the passive predictor separately.

**Chemistry.** Initialize $A,B$ to maximum concentrations over cells and connected baths, $M$ to maximum solid and $U=V=0$. At a replacement include the new bath maxima. For every remaining time step of length $\delta$, compute two scalar increments and update the bounds simultaneously.

$$
g=32\delta(AB-0.0225)_+,\qquad d=2.88\delta M,\qquad
(U,V)\gets(U+g,V+d),
$$
$$
(A,B,M)\gets
(\min(1.023,A+d),\min(1.023,B+d),\min(0.25,M+g)).
$$

Transport averages. A reaction can deposit at most $g$ and dissolve at most $d$ in any cell. Thus $-V\le m-m_0\le U$ throughout. Put $S=\max(U,V)$. In each liquid field the sum of all *direct* sources, propagated by the true sequence of stochastic transports and error-deleting bath resets, is in $[-U,V]$ componentwise. This follows from nonnegative substochastic products even if the actual matrices depend on the true evolving state. There is no direct source for the tracer. The normalized solid error is at most $4S$.

**Mobility.** Immediately before step $j$, let $\ell_j$ bound $|\partial_m\log D|$ on $[0,M_j]$. With $u=1-4M_j$ the code uses $11.88u^2/(0.01+0.99u^3)$ when $u>0.273$ and 30 otherwise. Differentiating gives the maximum at $u=(0.02/0.99)^{1/3}$ if that point is included. Series resistance preserves multiplicative bounds, including at a fixed exterior film. For the true and fixed conductances $G_j,G_0$ on each face,

$$
 \frac{|G_j-G_0|}{\sqrt{G_jG_0}}\le
 \chi_j=2\sinh(\ell_j S_j/2).
$$

This also controls fluxes across lateral loops. The right side grows monotonically. In each remaining exposure $p$ of $k_p$ steps form the root mean square of $\chi_j$ on that exposure. Let $H$ be the largest of these numbers.

**Energy including discarded baths.** For one scalar use the weighted squared norm $\|x\|^2=\sum_i\mu_i x_i^2$ with cell volume $n^{-3}$ and bath volume $0.05$. The geometry and clocks may change between applications of the argument. Within one exposure the frozen operator $P_0=I-\delta L_0$ is constant. Each realized true transport is $P_j=I-\delta L_j$. All Laplacians are self-adjoint, positive semidefinite and have spectrum at most $12n^2$. Each cell face contributes at most $n^2$ to the outgoing rate, including the film since $8n^2/(n+4)\le n^2$ at $n\ge4$. The total bath rate is at most 40. Apply the row disk bound. For either transport $P$,

$$
 \|x\|^2-\|Px\|^2\ge0.8\delta\langle x,Lx\rangle,\qquad
 \langle x,Lx\rangle=\sum_{\text{faces }e}G_e(\Delta_e x)^2 .
$$

For each species $s$ compute $\sigma_s$ as the norm of the concatenation of the initial cell concentrations and **all** attached bath inputs, counting each fresh bath once. Subtract one common volume-weighted mean across this concatenation. In a partial first pulse use its current baths. The code takes a weighted running variance to avoid subtracting large nearly equal moments. The passive field along the full exact trajectory can be centered at that constant. Every discarded bath takes nonnegative squared energy away. Across all pulses the forward sum of $\delta\langle x_j,L_0x_j\rangle$ is at most $\sigma_s^2/0.8$. For a unit endpoint test propagated backward by the actual transports, reversing a replacement drops the bath coordinates. Its corresponding sum is at most $1/0.8$.

**Coupling the two energies.** Subtract the passive recursion from the true one and propagate each difference by the subsequent true transports. Apart from the chemical sources already counted, each step contributes a pairing of the form

$$
 \langle y_{j+1},(P_j-P_0)x_j\rangle
 = \delta\sum_e (G_0-G_j)\Delta_e y_{j+1}\Delta_e x_j .
$$

By Cauchy–Schwarz over all faces and times, the sum in magnitude is at most the square root of the backward energy times the square root of the forward energy weighted by $\chi_j^2$. Within one exposure the passive energy $\langle x_j,L_0x_j\rangle$ decreases since every eigenvalue of $P_0$ has magnitude at most one. Pairing decreasing energy with increasing $\chi_j^2$ bounds that weighted sum by the product of the average weight and the unweighted sum. This follows by summing $(a_i-a_j)(b_i-b_j)\le0$ over all pairs. A prefix of an exposure has no larger average weight than the complete exposure. Consequently the transport discrepancy has norm at most $H\sigma_s/0.8$ at **every** required endpoint. The bound counts all preceding exposures and resets. It never queries a skipped field.

## Actually avoiding the time loop

Apply the [Chebyshev power identity](HEAT_SKIP.md) to each remaining frozen exposure. Replace the entire omitted probability by degree zero. Write $t_p$ for the upper bound on omitted probability and $d_p$ for the polynomial degree. This implementation uses the backward Clenshaw recurrence. The operator is a contraction, it preserves constants and total weighted mass, and its error is at most $2t_p$ in operator norm. Bath resets delete error. The exact passive input norm after centering at the common scalar above is at most $\sigma_s$ on each exposure. Thus the extra error from all polynomial steps is at most $2\sigma_s\sum_p t_p$.

A bath reading has dual norm $1/\sqrt{0.05}$ and a mean has dual norm one. Initial minus final bath concentration equals normalized inward transfer. Put $C=(H/0.8+2\sum_p t_p)/\sqrt{0.05}$. The implemented gate requires

$$
 \max(4S,\ S+C\max(\sigma_a,\sigma_b),\ C\sigma_t)\le0.00999 .
$$

The result preserves the three total inventories in real arithmetic. Polynomial approximations can violate pointwise positivity. They are used to read the specified observables only. They do not supply a restart or a field of locally valid crystals. Binary64 guards and the small numerical margin do not constitute an interval proof.

The planner first tries the entire program, starting from clean. If it declines, it may pay for a prefix of the first exposure and retry after roughly one quarter, five twelfths and five eighths. It carries spent baths and retains all paid work. If a spent concentration exceeds the fresh-input API range, it pays for a clean replay. Short first exposures or strong feeds can go directly to the reference on decline. All ratios that determine the proposed checkpoints are heuristics. The bound alone permits a jump.

For fixed pulse count and tolerance, the fully accepted clean-start route costs $O(n^3(1+\sum_p d_p)+\sum_p k_p)$ with $d_p=O(\sqrt{k_p})$ by the binomial tail estimate. For fixed physical durations this is $O(n^4)$ versus $O(n^5)$ ordinary work. An exact prefix can still cost $O(n^5)$. The method still needs $O(n^3)$ space. The [uniform theorem](FIRST_PASS_THEOREM.md) has different constants and no small-chemistry hypothesis.

## What can break it

* If active chemistry grows a large deposit, the bound on $4S$ alone rejects the frozen prediction. A small specimen-average deposit also need not pass. This proof uses a bound on each cell.
* The budget permits very small real deposits to be predicted as zero. A test asking whether **any** mineral formed would distinguish those worlds immediately.
* Raw elapsed times include planning and allocation. An update count includes one stencil per polynomial degree and one assembly. The separate charged count includes the recurrence buffer passes, scalar plan and coefficient generation, scans, geometry and unsuccessful probes. Replaying the original result still needs the frozen input and clock. See [the results](SKIP.md).
