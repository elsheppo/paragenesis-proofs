# What survives when the passage itself stores liquid?

Revision 1. A point of contact in [EXCHANGE](EXCHANGE.md) now has an entire dissolved profile. At low storage the earlier geometry price survives with different spatial weights. At a threshold even the zero-storage limit can give the wrong history. At higher storage, [FOLD](FOLD.md) shows how retaining just part of a passage can change the leading price. [HISTORY](HISTORY.md) asks the separate question of how much of a passage's past its future flux can reveal.

## Conventions and reduction

Use the two reflecting cubic banks, separate satellite per bank site, gate clocks, contact rate $2(1-h)$ at each end, cross-link, initial loads, precursor and moving planar front of [EXCHANGE](EXCHANGE.md). Deposits at B include its replacement contacts. Captures occur **after** the current solve at cumulative dose greater than or equal to threshold. Overshoot stays deposited. Unused gate solute and precursor become inert. All surviving stores keep reacting. Only the bank-to-satellite links change.

Each is a unit interval in the longitudinal coordinate y, of current area $h_t$, with unit diffusivity coefficient in the flux and storage density $\sigma$. Take independent identical streamlines or an insulated rectangular duct with transversely uniform end data and history. Unit backward Euler steps are part of the model. At each solve use
$$
 -u_t''+\sigma u_t=\sigma u_{t-1},\qquad
 (u_t(0),u_t(1))=e_t=(c_t,c'_t),\qquad u_0=0 .
$$
Pay the two fluxes $h_t(-u_t'(0),u_t'(1))$ from the respective store balances, with either sign permitted. Let $m_t=\sigma\int_0^1 u_t\,dy$. Integrated input is exactly $h_t(m_t-m_{t-1})$. The proposed planar advance consumes height $v\le\min(h_t,c_t+c'_t)$ out of this tick's intrinsic wall deposit at unit density. Split that deposit into v and the remaining $c_t+c'_t-v$. Trap **another** $v m_t$ of solute in immobile inclusions. Carry $(h_t-v)m_t$ forward with the same profile on the remaining area. Losing contact with B does not stop this accounting. Summing these identities and all mixed-store equations conserves initial inventory in eight accounts in the [reader](src/network/exchange/residence.rs). No rebirth, lateral ejection, spontaneous release from inclusions or transfer of precursor into tubes is assumed.

On surviving streamlines take a formal generating variable z in tick index. With $q=\sigma(1-z)$ the Dirichlet-to-flux matrix per unit area is
$$
 \begin{pmatrix}a(q)&-b(q)\\-b(q)&a(q)\end{pmatrix},
 \qquad a(q)=\sqrt q\coth\sqrt q,\qquad b(q)=\sqrt q/\sinh\sqrt q .
$$
This follows by solving the transformed constant-coefficient equation. The removable limits at zero are both one. Write $a,b$ without arguments for the current terms at $q=\sigma$. The coefficient of $z^l$, $l>0$, is $-L_l$ with diagonal $A_l$ and off-diagonal $B_l$ of $L_l$ nonnegative. After a single nonnegative endpoint pulse every subsequent interior profile is nonnegative with zero boundary, hence both delayed outward derivatives are nonpositive. Analyticity through $z=1$ or a monotone series limit gives
$$
 \sum_{l\ge1}(A_l+B_l)=a-b,\quad
 m_t=\sum_{l=0}^{t-1}
 \left(a-b-\sum_{s=1}^l(A_s+B_s)\right)(c_{t-l}+c'_{t-l}).
$$
The second formula telescopes the integrated inputs **per area**. For a changing aperture multiply the entire lag sum by today's height. Using the old heights for the lag terms would let trapped solute come back. One can continue the per-area recursion on a fictitious zero-area column after complete closure, since its contributions are always zero.

Thus replace the paired two-row block, before fixed edges, by
$$
 4I-h_t H,\qquad H=\begin{pmatrix}2-a&b\\b&2-a\end{pmatrix},
 \qquad \text{extra right side }h_t\sum_{l=1}^{t-1}L_l e_{t-l}.
$$
The satellite Schur elimination uses $d=4-(2-a)h$ and positive load multiplier $bh/d$. The bank mass shift is $D_\sigma(h)=d-(bh)^2/d$. No spatial mesh appears. The lag-one entries are $A_1=(a-b^2)/2$, $B_1=b(a-1)/2$ by differentiation. Dropping lags past p with bounded concentrations U misses at most $U\,h_t(a-b-\sum_{l=1}^p(A_l+B_l))$ on either row at that solve. Such an error must be propagated through later choices. The 12-tick reader keeps every lag.

For $0\le\sigma\le9$ the reader encloses the first 12 coefficients by series division. Use $F=\cosh\sqrt q$ and $S=\sinh\sqrt q/\sqrt q$, so the two series are $F/S$ and $1/S$. Before division, absolute terms in coefficient k are $\binom{j}{k}\sigma^j/(2j)!$ and the analogous odd factorial, of sign $(-1)^k$. Beyond $j=40$ the tail is at most $2\cdot18^{41}/82!<10^{-65}$. Integer factors through 40 are exact. Signed sums are separated and clipped only at proven signs. Every arithmetic enclosure rounds outward. The current row sum including all tube terms on the left is at least $2+h_t(a-b)$. The constant initial solute ceiling plus total precursor release bounds concentrations, since the past contributes at most $h_t(a-b)$ times that ceiling. This justifies intersecting each positive row update with previous enclosures from $[0,9/4]$ in feedback mode, including unknown exterior data. A finite sweep cap can widen the answer. Unresolved comparisons or excessive requested precision give refusals. No error estimate here concerns time discretization relative to a different evolution.

## A uniform geometry theorem

Use any fixed horizon T and the feedback proposals, unknown binary geometry, exact two gates and full-width $\epsilon$ cumulative B curve of EXCHANGE. Include the first-drop and uniform Lipschitz hypotheses there. Let $K$ be the **uneliminated store** inverse on tick one after reducing only the tubes, $k_i=K_{B,i}$ for bank i, $\tau$ the last participating tick capped at T, $r_i$ the distance in lattice steps, $L=\log_2(1/\epsilon)\ge1$, $m=\min(n,L)$ and $M=m^3$. For every actual history with live-test margins at least $\epsilon$, uniformly in $0\le\sigma\le1$, n and $0\le\delta\le1$,
$$
 \boxed{ C,Q=\sum_i\left[\log_2\frac{M k_i\min(1+r_i,1/\delta)^{\tau-1}}{\epsilon}\right]_+ +O_T(M). }
$$
Here C is the shortest sound prefix transcript and Q is attained up to the same error by one adaptive observer. Neither is given the margins or the future. The theorem charges geometry queries and allows exact public computations. Transcendental constants can alternatively be enclosed arbitrarily tightly with slack in the stopping tests.

**Proof of the transfer.** To specify exactly which ingredients of [EXCHANGE](EXCHANGE.md) survive, write E for pair duplication and $P=EE^\top$. For small storage $1\le a\le1+\sigma/3$, $1-\sigma/6\le b\le1$ and $0\le a-b\le\sigma/2$. For the first upper bound use the linear interpolation trial in the Dirichlet energy for data $(1,0)$. For b use $\sinh r/r\le(1-r^2/6)^{-1}$ coefficientwise. The last follows from $r\tanh(r/2)\le r^2/2$. Thus in entrywise order $2P/3\le\mathcal H\le P$ for block H extended by zeros to the core. Each diagonal stays at most six. Each inverse is positive on connected components, has sums at most one half, and has the same geometric walk tail as before. A bank's degree in fixed conductance is at most $3/2$. Its first diagonal is at most $4-1/3+3/2$. Satellite weight divided by bank weight is at most $1/3$. A shortest walk to the bank uses fixed edges. These facts give (1) of EXCHANGE, including the bound for an omitted shell, without any extra distance power.

For upper initial heights and the first guaranteed reduction $\lambda\delta$, the inverse difference becomes $K-J=\lambda\delta J\mathcal H K$. The paired identity comparison and at most two extra unit steps at a core row still give $JK\le C K/\delta$. Later masks only remove walks. For two histories on a common branch, the lag contribution to the absolute load difference on each pair is bounded by
$$
 (9/4)(a-b)|\Delta h_t|\,{\bf1}
   + \sum_{l<t} L_l|\Delta e_{t-l}|
$$
where l starts at one. The first term joins the current geometry forcing. The second is dominated by the earlier paired differences already present in the majorant of EXCHANGE. The initial link is at least $5/12$, so $Pq\le16q$ on every positive inverse column q of the upper initial K. Both inductions giving (3) there apply after changing constants. In particular take the minimum of the distance and the speed estimates **column by column**. A single worst radius factor would not suffice. The grounded column argument for the adaptive algorithm only uses the upper perturbation $\mathcal H\le P$, the weight ratio $1/3$ and the walk bound. Its $19/51$ estimate and last-read charge therefore still apply. In full, for each successive test use a grounded representative on a ball of radius $O_T(L)$, bound the omitted exterior and the known widths by (3), and mark all terms at least three quarters of the maximum with the padded distance $20T+r_i$. Recompute the upper column after every batch. Resolve a test only when the entire enclosure decides it. Freeze the distance exponent when no gates remain. This gives the Q bound with $O_T(L)$ batches, also charging at most $O_T(LM^3)$ arithmetic operations by dense elimination at fixed T.

For necessity compare each ordered endpoint with the actual geometry. If the gates differ the transcript already fails. Otherwise subtract with the actual inverse $K_t$, using the other history (tilde) for the geometry forcing. In pair notation the right side for the higher-minus-lower store difference is
$$
 d_{t-1}+
 \Delta h_t\left(H\tilde e_t+\sum_{l<t}L_l\tilde e_{t-l}\right)
 +h_t\sum_{l<t}L_l d_{t-l}.
$$
The core gets just the first term, with deleted rows projected away. The current-first injection is at least $(37/648)E\Delta x$ by the direct load and $\mathcal H\ge2P/3$. For speed bounded below, tick one suffices. For $\delta\le1/(4T)$ the paired link stays at least $5/24$ and clipping is inactive. Set $q_t=K_t\cdots K_1 E\Delta x$. Replace $\Delta h_t$ by $\Delta x/2$ in the recursion, keeping the positive lag feedback on the comparison differences. Its solution dominates $(37/648)q_t$. Here $Pq_j\le30q_j$ and diagonal stays give $q_j\le6^{t-j}q_t$ on survivors. Inductively each $|d_t|\le C_T q_t$ since all older paired terms are thus bounded by a constant times $q_{t-1}$ before multiplication. The omitted height difference is bounded by $\delta\,\mathrm{Lip}\sum_{j<t}P|d_j|$. The same induction on the error from the comparison, including its positive lag convolution, yields $\delta C_T q_t$. Choose a fixed smaller speed cutoff to retain half the signal.

In the retained-gate walk proof the paired links decrease by at most a $2T\delta$ fraction. The first diagonal stays have numerator $6-A_{ii}\ge5/6$ on the pairs, so their relative loss also fits $2T\delta$. Allocation of at most $\lfloor1/\delta\rfloor$ total steps to the later factors gives the same lower factor $\min(1+r_i,1/\delta)^{\tau-1}$. The feeder cross-link remains fixed. Differencing consecutive doses bounds a compatible concentration change by $2\epsilon$. Summing the two endpoint comparisons and applying AM–GM on the positive part of the displayed sum gives C. This proves the transfer without assuming that concentrations stay ordered after a fast advance.

## A limit with three different answers

**Concentrations.** For the same initial shape and decisions so far, the difference from zero storage on any fixed horizon is $O_T(\sigma)$ uniformly in bank size. At a given height the current matrix difference has row norm at most $\sigma/2$ and the delayed forcing is at most $(9/8)\sigma$. Add the Lipschitz bound on accumulated height changes, use inverse norm at most $1/2$, and induct. This also gives a uniform bound on each local ledger difference and on the B curve while decisions agree. A fixed margin preserves the branch at small enough storage. Summing the whole ledger requires the number of sites.

**Bits away from switches.** At homogeneous actual h with $n/L\to\infty$, the two-term estimate in EXCHANGE becomes
$$
 C,Q=A(D_\sigma)L^4+
 A(D_\sigma)L^3\big(8\log_2 L+4(\tau-1)\log_2\min(L,1/\delta)\big)+O_T(L^3),
$$
where $A$ is the integral in [SHAPE](SHAPE.md). The Schur masses lie in a compact positive interval, so the $1/(1+r)$ prefactor of [MEMORY](MEMORY.md) is uniform. At zero,
$$
 D'_0=\tfrac13(h+h^2/(4-h)+h^3/(4-h)^2)>0
$$
for differentiation in storage. The supporting vector defining $\phi_D$ solves $\sinh q_i=\alpha y_i$ with $\sum 2\cosh q_i=8D+6$. Implicit differentiation on unit directions gives a smooth, strictly positive derivative of $\phi_D$, hence $A'<0$. On a common branch, $\sigma\asymp\log L/L$ competes with the second term, whereas $\sigma=O(1/L)$ fits inside the displayed remainder. In between $1/L\ll\sigma\ll1$ the leading **difference** is $A'(D_0)D'_0\,\sigma L^4(1+o(1))$. Thus uniform concentration convergence alone gives no additive bit convergence.

**At a gate.** Set $n=1$, both x equal to one, $\theta=0,\delta=1$, thresholds $(389/792,1/2)$. At zero storage, first mean gate and B both equal $37/72$. The gate half-difference is $1/44$ by subtracting the two feeder and gate equations after eliminating the satellites. Gate one is exactly at threshold. Both close at one. At every sufficiently small positive storage the first diagonal increases and the coupling b decreases strictly, lowering the first gate value. Gate two still closes at one. Gate one closes at two by the positive release and its retained concentration. Hence the right-hand limit follows the other mask.

| Quantity | Zero | Limit from above |
|---|---:|---:|
| B dose through 1 | 0.513889 | 0.513889 |
| B dose through 2 | 0.917824 | 0.889935 |
| B dose through 12 | 1.186526 | 1.212015 |

The sign reverses between the short and long cumulative comparisons. These values follow by forcing each mask at zero. The [switch data](evidence/residence_switch.tsv) use a threshold $10^{-10}$ below the rational at zero only to select the proven mask in binary64. [Tests](tests/residence.rs) check refusal at an unresolved equality and the other mask using the threshold above it. At zero **no finite transcript** certifies first capture. Lowering even one opening by arbitrarily little strictly lowers that test. At small positive storage, at the very same input, the first test is below threshold on the **entire** cube by initial monotonicity. Fixed neighborhoods certify the other decisions with slack. Thus for any fixed positive dose width there are uniformly finite transcript lengths for the positive-storage tail, even as the margin of the first comparison tends to zero. This last statement uses a one-sided extremum and exact public comparison. It is stronger here than substituting a vanishing margin into a generic Lipschitz test.

## Independent numerical audit

The [separate solver](examples/residence_reference.rs) keeps both stores and a mass-lumped line mesh, including initial empty half-cells at both ends. It checks the signed residuals before elimination and compensates the sums in the ledger. A manufactured quadratic has fluxes of opposite sign. The [mesh table](evidence/residence_mesh.tsv) crosses 108 feedback cases and 36 prescribed cases plus a bypass. The eight-segment mesh gets seven local closure schedules wrong. Every tested doubling from 16 agrees on both gate and local schedules. At 512 segments the largest absolute discrepancy over three dose curves and all 12 ticks was $5.74\cdot10^{-8}$ for feedback and $3.08\cdot10^{-7}$ or less for prescribed cases. Spatial errors in swept inventory are larger. The bypass alone reaches 4096, with dose error below $7.5\cdot10^{-10}$. Numerical agreement cannot certify a tie.

The [cost table](evidence/residence_prices.tsv) uses a practical adaptive proposal and interval acceptance with 52 bits per site and a maximum radius of 26. It charges every binary read. The feedback rows carry zero in the lower-bound column because the executable does not compute their necessity. In the feedback case at $\sigma=1$, $L=36$, it reads 6,308 digits at radius 18 for side $2^{20}$, with 2,197,438 row updates including proposals. This is an implicit exterior. No trillion-site ground truth is claimed. The finite reader can refuse. Its measured counts are distinct from the existence proof for Q.
