# The information cost of a passage with liquid on both sides

Revision 1. An initially wider aperture can admit more solute, grow faster, close earlier and leave less downstream deposit. Even the four corners of a rectangular set of possible inputs can agree on every requested gate event and all be wrong about an interior point. This chapter derives a query law that survives that failure. The price includes a term for **how long supply can get through** and **how fast the internal surfaces advance**. Both boxed estimates have remainders uniform in the speed, including zero.

## A physical family with competing feedback

Keep the two cubic banks of side n, the reflecting boundaries, nearest-neighbor conductance $1/8$, the cross-link $1/8$ at the feeders, and the unit edges to $G_1,B,G_2$ from [NETWORK](NETWORK.md). Replace every two-store chain by one satellite $i'$ paired with bank site i. All volumes are one, all live sites have unit intrinsic uptake and every live pair has

* a fluid passage of conductance $h_i$,
* contact uptake at **each** end of coefficient $2(1-h_i)$.

In unit length, unit span and unit diffusivity, a rectangular passage of height h with insulating lateral walls and constant end data has linear steady concentration and integrated flux $h(c_i-c_{i'})$. Contact uptake acts on the newly exposed faces at the two stores. These interfaces have zero transit storage. The two well-mixed fluids retain their **separate** inventories even when the aperture reaches zero. This is a spatially continuous connector between discrete stores. Pressure, advection, transit times and the physical calibration of the contact coefficient are outside this model.

Initially $h_i=(1+x_i)/2$ where $x_i\in[0,1]$. Start with solute one except in the satellites, where it is two on odd arm-plus-coordinate parity and zero otherwise. All start with precursor $1/4$. On every tick solve $p_t=8p_{t-1}/9$, then
$$
 A_t c_t=c_{t-1}+p_t/8,\qquad A_t=I+L_{\rm live}+\operatorname{diag}(\mathrm{uptake}).
$$
Use the gate rule of NETWORK, including simultaneous capture at or above threshold, absorbing replacement faces, overshoot and trapped inventories. At a pair put $s_i=c_i+c_{i'}$ and advance after the solve by
$$
 u_i=\min(h_i,\delta\,p(s_i)),\qquad
 p(s)=\min(1,s,1/8+20[s-\theta]_+),\qquad 0\le\delta\le1.
$$
Here $p(s)$ denotes a proposed advance and $p_t$ the precursor. The public activation level $\theta$ is nonnegative. At unit solid density assign $u_i$ of the intrinsic uptake to a planar sweep of the passage, $s_i-u_i$ to the adjoining banks and $2(1-h_i)s_i$ to the two contact surfaces. Then set $h_i\gets h_i-u_i$. This counts swept solid exactly once. Summing the balances cancels every fluid exchange. The fall of live solute plus precursor equals deposited plus newly trapped mass. The [independent reference](examples/exchange_reference.rs) follows even the disconnected satellites through every tick.

The proof permits different public functions of the two local concentrations at every site and time. Require a public common Lipschitz constant, a proposal in $[0,\min(1,s)]$, and a public uniform lower bound $\lambda\in(0,1/8]$ on the first proposal in both full and truncated solves with admissible exterior loads. Take these local proposals as exactly evaluable in constant arithmetic cost or charge one evaluation per pair per simulated tick separately. For the stated law $s_1\ge37/216>1/8$, so $\lambda=1/8$ suffices. Later increments can have either sign of response to an input perturbation. The opening itself never increases.

### An actual failure of corner sampling

At $n=1$, $\theta=23/16$, $\delta=1$ and thresholds $(9/16,101/128)$, use the dyadic cylinder $[0,1/1024]\times[0,1]$. These [outward checks](evidence/exchange_histories.txt) give the following values. Only the displayed decimals are rounded.

| First x | Second x | Gates | Last connection lost | Deposit at B through tick 2 |
|---:|---:|:---:|---:|---:|
| 0 | 0 | 2, 3 | 3 | 0.733300380 |
| 0 | 1 | 2, 3 | 3 | 0.757938176 |
| 1/1024 | 0 | 2, 3 | 3 | 0.733308925 |
| 1/1024 | 1 | 2, 3 | 3 | 0.757946563 |
| 1/2048 | 15/16 | 2, 2 | 2 | 0.762526408 |

Every corner misses the earlier cut, and the interior B value exceeds the whole corner range by over 0.0045. At $n=2$ a change at just **one neighbor** of a feeder from x zero to one increases the first B value but decreases the second cumulative one. The first gate is delayed from four to five. The full solver also records a reversal in the direction of fluid exchange. See [the controls](tests/exchange.rs) for thresholds. For this law any proof requiring an ordering of all later concentrations would be invalid.

## An information theorem uniform in speed

Use a fixed positive integer horizon T. There is one consecutive binary prefix per x, with both names at dyadics, no free geometry, timestamps or responses. Return both first gate ticks exactly, including $T+1$ for no capture, and every cumulative B deposit in an interval of **full** width at most $\epsilon$. The latter includes the absorbing contacts. All completions of a transcript must be covered. Let C be the shortest sound transcript on an input and Q the cost there of a single adaptive observer. Evaluate the bound at inputs where every live gate test has distance at least $\epsilon$ from its threshold. This is **not** a restriction on possible counterfactual completions. No binary tail condition is needed.

Let $K=A_1^{-1}$ be the actual first inverse, $k_i=K_{B,i}$, $r_i$ the lattice one-norm from the feeder in its own bank, and $\tau$ the last tick with at least one gate participating, clipped at T. Thus a gate captured at the end of tick t participates on t. Define
$$
 L=\log_2(1/\epsilon),\quad m=\min(n,L),\quad M=m^3,\qquad
 a_i(t)=\min(1+r_i,1/\delta)^{t-1}
$$
with $1/0=\infty$. For $L\ge1$ put $S_\tau=\sum_i[\log_2(M k_i a_i(\tau)/\epsilon)]_+$. Then
$$
 \boxed{ S_\tau-O_T(M)\le C\le Q\le S_\tau+O_T(M). }
$$
Constants may depend on the uniform kinetic bounds. No observer is given K or $\tau$. The bound allows every $\delta$ to depend on n and $\epsilon$. For positive speed, pricing the **range of just the first B measurement** determines the answer to within $O_T(M[1+\log_2(1/\delta)])$ bits. This is $O_{T,\delta}(M)$ at fixed speed. The constant in this simplification deteriorates as speed approaches zero. One known numerical B value would not identify all subsequent events. At slow speeds, a first-measurement-only price can miss an unbounded number of bits per relevant coordinate.

### Positivity and the walk estimates

Let E duplicate a coordinate onto its two rows, with zeros on the core gates and B. Write $D=EE^\top$. With gate masks fixed,
$$
 A(h)=A(0)-E\,\operatorname{diag}(h)E^\top .
$$
The sign follows from the contact law. Losing one unit of opening removes one unit of diffusive coupling and adds two units of wall reaction on each side. Arbitrary internal edge conductances do not have this property. Each diagonal is at most six. Row sums are at least two. The series $K=6^{-1}\sum_{\ell\ge0}(I-A/6)^\ell$ has nonnegative terms with row and column mass at most $(2/3)^\ell$ before the factor $1/6$. Hence each inverse has sums at most $1/2$, diagonal entries at least $1/6$ and exponential tails. Concentrations stay in $[0,9/4]$ by the precursor balance and comparison. Deleted rows are embedded by zeros. Deleting a gate takes a principal submatrix before inversion. Removing walks can only reduce entries.

Use these facts also for an initial inverse K on a ball with both gates, upper initial h endpoints, and omitted neighbors grounded while retaining diagonals. A bounded upper exterior forcing is supplied separately. For $1\le t\le T$ and either terminal B or a gate, denoted o,
$$
 (K^t E)_{o,i}\le C_T(1+r_i)^{t-1}K_{B,i}.
 \tag{1}
$$
Indeed the multiplicity at length $\ell$ is $\binom{\ell+t-1}{t-1}$. Below $40(1+r_i)$ steps bound this by $C_T(1+r_i)^{t-1}$. The remaining geometric tail times the polynomial is bounded by a constant times the direct walk $6^{-3}48^{-r_i}$. Gates have columns at most four times the B row at first order by the B equation. The satellite weight is $h_i/(4-h_i)$ times the bank weight. The same expansion from the terminal to any omitted boundary at distance R costs at most $C_T(1+R)^{T-1}(2/3)^R$ in total, up to a fixed shift of distance.

### An upper bound for two histories with equal decisions so far

Let $J$ be the inverse in the same region and gate configuration as the upper initial K, with every opening reduced from its initial upper endpoint by $\lambda\delta$. Every inverse on the second and later ticks is bounded by J, including those with different side closures. The key estimate for positive speed is
$$
 K-J=\lambda\delta JDK,\qquad JK\le (C/\delta)K.
 \tag{2}
$$
The first statement is the resolvent identity. For the second, rows of D at every bank site and satellite include the identity. To cover a gate or B in the sum over intermediate rows, assign it to an adjacent feeder or one reached through a gate. Prepend or append at most two unit steps in J and K. Each costs at most a factor six per step. The multiplicity per assigned row is at most four. Thus $JK\le4\cdot6^4 JDK$ entrywise. This is a bound through a strictly more absorbing **first update**, independent of later ordering.

Let z consist of the remaining coordinate widths, and b a bound on differences of incoming exterior loads on the omitted shell, summed over a bounded number of ticks. Put $l=Ez+b$. Subtraction on a common gate branch gives absolute concentration widths bounded by the following **one positive linear majorant** in l,
$$
 R_1=C_0 K l,\qquad
 R_t=C_0J(l+R_{t-1}+\sum_{j<t}D R_j),\quad t>1.
$$
For example $C_0=100(1+\mathrm{Lip}(p))$ suffices for the given proposal in the sum norm. This uses the positive-part update, the concentration ceiling and the fact that current aperture uncertainty is at most initial uncertainty plus Lipschitz times summed earlier pair uncertainties. Exterior data can be chosen independently at each tick for sufficiency. Validity needs only the first-drop bound, which also holds on the truncated domain. Use actual bounded concentrations in comparisons or nonnegative exterior loads bounded by the same ceiling.

Each nonnegative column q of K, or of K times a nonnegative matrix, obeys $Dq\le13q$ by the direct paired link of strength at least $1/2$. Also $Kq\ge q/6$. Induction thus bounds the **matrix** taking l to $R_t$ by $C_T K^t$. A second induction using (2) bounds that same matrix by $C_T\delta^{1-t}K$. For explicit constants one can start at $C_0$ and increase a common bound H at each tick to $C_0(6^T+4\cdot6^4/\lambda)(1+13T)(1+H)$. Take the smaller bound on each source column **before** summing. Equation (1) gives a width at each live test and cumulative output through tick t of at most
$$
 C_T\left(\sum_i U_i a_i(t) z_i+(1+R)^{T-1}(2/3)^R\right),\quad U_i=K_{B,i}.
 \tag{3}
$$
Set the tail to zero on the full graph. Once both gates close, only $c_{B,t}=(c_{B,t-1}+p_t/8)/4$ is needed. Freeze the power index at $\tau$ and absorb the remaining cumulative sum in $C_T$. Equation (3) is conditional only on decisions preceding the test. It gives an inductive certificate by enclosing one test at a time.

### Why a comparable signal must exist

Consider simultaneous ordered changes $\Delta x\ge0$ from the actual x to the upper endpoint or from the lower endpoint to the actual x. If any gate differs the transcript already fails. Otherwise the same gate masks apply. Use K and $K_j$ for the actual full inverses now. Let d be the higher-input concentration minus the lower-input concentration. In either direction subtraction gives exactly
$$
 d_t=K_t(d_{t-1}+E\,\operatorname{diag}(s'_t)\Delta h_t),\qquad d_0=0,
$$
where $s'_t$ is the pair sum in the other history and $\Delta h$ is higher-input minus lower-input height. The first injection is at least $(37/432)E\Delta x$. For speed bounded below by any fixed positive constant, $a_i(\tau)$ is uniformly bounded and the first B measurement suffices for necessity.

For small speed $\delta\le1/(4T)$ every aperture remains at least $1/4$, so clipping is inactive. Write $q_t=K_t\cdots K_1 E\Delta x$. We show for a sufficiently small positive $\delta_0(T)$ and all $\delta\le\delta_0$ that
$$
 d_t\ge c q_t\quad\text{on every survivor.} \tag{4}
$$
To see why an adverse change at a later tick cannot erase the first signal, replace $\Delta h_j$ by $\Delta x/2$ in the difference recurrence while keeping the actual matrices and the other concentrations. This comparison solution is at least $(37/432)q_t$. At any earlier tick j, $Dq_j\le25q_j$ by the link of strength $1/4$. Coordinates on rows surviving to t satisfy $q_j\le6^{t-j}q_t$ by inserting diagonal stays. For $t>1$ on the pairs,
$$
 |E(\Delta h_t-\Delta x/2)|\le\delta\,\mathrm{Lip}(p)\sum_{j<t} D|d_j|.
$$
Inductively $|d_t|\le H_t q_t$ with constants depending only on the fixed bounds. Indeed $E\Delta x\le6^{t-1}q_{t-1}$ on pairs, the history term is at most $25\delta\,\mathrm{Lip}(p)\sum_{j<t}H_j6^{t-1-j}q_{t-1}$, and the pair concentration is at most $9/2$. Multiplication by $K_t$ completes the induction. Subtracting the comparison recurrence now bounds its error by $\delta C_T q_t$ by the same stays, starting with zero error. Choose $\delta_0$ to make this at most $(37/864)q_t$. This proves (4) with constants independent of n, x and speed. It also recovers the endpoint rule at sufficiently low speed on common gate branches. The example above shows why this conclusion cannot simply be continued to speed one.

Fix a gate live in the solve at $\tau$ and retain only that gate for all earlier walks. Let $\bar K$ be the initial inverse on that subgraph. Differences of heights from their first values are at most $T\delta$. On the retained rows each $P_j=I-A_j/6$ dominates $(1-2T\delta)\bar P_1$ entrywise. This follows on paired links from $h_1\ge1/2$ and on diagonal stays from the initial diagonal bound of five. All fixed links agree. The first restricted walk has its full initial weight. In a path of total length $\ell$ from B to i, allocate up to $N=\min(\ell,\lfloor1/\delta\rfloor)$ steps **in total** to the $\tau-1$ later factors. Use $N=\ell$ at zero. The remaining steps belong to the first factor. Every assignment costs at most a factor $e^{4T}$, and there are $\binom{N+\tau-1}{\tau-1}$ such assignments, including one when $\tau=1$. All paths have $\ell\ge r_i$. The extra $6^{1-\tau}$ is constant. Thus
$$
 (K_\tau\cdots K_1)_{B,i}\ge c_T a_i(\tau)\bar K_{B,i}
 \ge c'_T a_i(\tau)k_i.
$$
The final comparison follows because the B column on each bank away from its feeder solves an identical homogeneous Dirichlet problem in both graphs. The two feeder values are bounded above by one and below by fixed positive walks through the surviving gate and the cross-link. This works also for disordered heights. Dropping that cross-link could invalidate the bound on the opposite bank.

By (4), the B signal at $\tau$ therefore controls the weighted sum of the input changes. The difference of two consecutive cumulative B measurements bounds any compatible variation of $c_{B,\tau}$ by $2\epsilon$, since the known loss multiplier is at least one. Apply the two comparisons with the actual input and add. For larger speeds use the tick-one argument with the fixed threshold $\delta_0$. In either case, on every sound transcript with $d_i$ digits,
$$
 \sum_i k_i a_i(\tau)2^{-d_i}\le C_T\epsilon .
$$
The active set $M k_i a_i(\tau)>\epsilon$ has $O_T(M)$ elements by exponential decay. AM–GM on these elements gives $C\ge S_\tau-O_T(M)$ as in NETWORK. This uses feasible histories, including endpoint names, and gives no event information to the observer.

### How to learn the weights before knowing the last live tick

Take a grounded radius $R=O_T(L)$ large enough for the exterior bound in (3) to be below $\epsilon/12$ including constants. Use the full bank if smaller. The walking bounds in (1) can also be computed directly by summing the polynomial geometric tail beyond $40(1+r_i)$ and dividing by the shortest-path lower bound. Process the ticks chronologically. Use a representative local solve with exterior zero and a certified error from (3). Resolve a gate only when the whole interval decides it. A representative error below $\epsilon/3$ suffices for a width-$\epsilon$ answer and decides every test at the stated actual margin. Continue tightening or expanding if ever needed on other inputs. In particular a tie can lead to indefinite refinement, never an unsupported gate decision.

At the current participating tick t recompute U on the remaining upper initial endpoints. To avoid a preliminary batch of uniform digits use
$$
 \tilde a_i=\min(20T+r_i,1/\delta)^{t-1},\quad
 w_i=\tilde a_i U_i 2^{-d_i},\quad w=\max_i w_i.
$$
These weights dominate $a_i(t)$ within a fixed factor. When the error budget is too large, read one more digit at every site with $w_i\ge3w/4$. At a marking step $\epsilon\le C_T M w$ since the sum of the widths and the controlled tail did not meet the budget. Tightening decreases U. The maximum drops by a factor at most $3/4$ per batch at fixed t.

For the actual local inverse V, the resolvent identity on the paired perturbation gives
$$
 \tilde a_i(U_i-V_{B,i})
 \le(2/3)w\sum_j(\tilde a_i/\tilde a_j)(V_{j,i}+V_{j',i})\le (19/51)w .
$$
Indeed the satellite weight is at most a third of U and each height discrepancy is at most $2^{-d_j}/2$. Along any walk of length $\ell$ the weight ratio is at most $e^{\ell/20}\le(20/19)^\ell$. The weighted column sum is bounded by $1/(6(1-(2/3)(20/19)))=19/34$. On a marked site this gives $V_{B,i}\ge U_i/2$ even for the first read. The full true k dominates V by the grounded-walk comparison. Charge each site's last digit using $t\le\tau$ and $\epsilon\le C_T M k_i a_i(\tau)2^{-d_i}$ immediately before it. The sum is at most $S_\tau+O_T(M)$. There are $O_T(L)$ batches, with $O_T(M)$ rows each, for example $O_T(L M^3)$ arithmetic by dense elimination and $O_T(M^2)$ storage. These are conservative exact-arithmetic costs.

## The crossover in three dimensions

Suppose all actual initial heights equal h. The observer has no such promise. Eliminate each satellite at tick one. The screened lattice mass becomes
$$
 b=4-h-h^2/(4-h)=4-4h/(4-h).
$$
Use $f(y)=\phi_b(y)/\ln2$ and A from [SHAPE](SHAPE.md). The prefactor in [MEMORY](MEMORY.md) gives $k_i\asymp2^{-f(y_i)}/(1+r_i)$. Put
$$
 X=L+2\log_2 m+(\tau-1)\log_2\min(m,1/\delta).
$$
For both costs, uniformly as $L\to\infty$,
$$
 C,Q=2\sum_{y\in\{0,\ldots,n-1\}^3}[X-f(y)]_+ +O_T(m^3).
$$
Indeed both supports have radius $O_T(m)$, and replacing $\log_2(1+r)$ by $\log_2 m$ costs $O(m^3)$ by dyadic annuli. The clipped logarithm costs at most as much. For $n/L\to\infty$ the Lipschitz Riemann estimate of MEMORY yields
$$
 \boxed{
 C,Q=A(b)L^4+8A(b)L^3\log_2 L+
 4(\tau-1)A(b)L^3\log_2\min(L,1/\delta)+O_T(L^3).
 }
$$
In particular if $\delta=L^{-\gamma}$ for fixed $\gamma\ge0$ the second coefficient is $[8+4(\tau-1)\min(1,\gamma)]A(b)$. At zero advance the coefficient is $4(\tau+1)A(b)$. At fixed positive advance it is $8A(b)$. This concerns the cost of obtaining information to a specified precision. Timing and finite-precision crossover distances require separate measurements.

### Closed form and a separate spatial test

For uniform initial height one, two live gates, and $\theta=3$ the first advance is exactly $\delta/8$ everywhere. The row sums and loads give $s_1<3$. Use the symmetric B source to examine a *single part* of the signal at the next tick,
$$
 R_i=\frac{(K_2K_1 E_i)_B}{(K_1 E_i)_B}.
$$
This measures how an initial pair injection is transported. Direct second-tick perturbations of geometry are excluded. The [3D calculation](src/network/exchange/profile.rs) uses the adjoint order $K_1K_2 e_B$, preserves the full reflecting cube and reduces only by arm exchange and coordinate permutations. The two [gate arms](tests/exchange.rs) are retained explicitly in a separate dense forward check.

Here is a second calculation on the whole finite bank. For $h_1=1,h_2=1-\delta/8$, put $f_j=h_j/(4-h_j)$ and $d_j=4-4f_j$. Let $v_j,w_j,g_j,b_j$ denote the bank, satellite, gate and B entries of $K_j e_B$. Eliminating the satellite gives $w_j=f_j v_j$. The gate equation gives $g_j=1/14+2v_j(0)/7$, $b_j=(1+2g_j)/4$. With $L_{\rm cube}$ the unweighted reflecting Laplacian, put
$$
 H=L_{\rm cube}/8+(5/7)e_0e_0^\top,\qquad
 v_j=(H+d_j I)^{-1} e_0/14.
$$
The bank part of $K_1K_2 e_B$ is $(b_2+4g_2)v_1+(1+f_1 f_2)(H+d_1 I)^{-1}v_2$. Its satellite part is $f_1$ times that bank part plus $f_2 v_2/(4-h_1)$. The two shifted inverses commute **after this particular elimination**. The resolvent identity yields for $\delta>0$
$$
 R_i=b_2+4g_2+A_*-(A_*-f_2/4)\frac{v_2(i)}{v_1(i)},\qquad
 A_*=\frac{1+f_1f_2}{d_2-d_1}=\frac{5}{\delta}+\frac18.
$$
At zero speed take the derivative limit of the divided difference, replacing $(v_1-v_2)/(d_2-d_1)$ by $(H+d_1 I)^{-1}v_1$.

For an explicit error to the constant put $\Delta=d_2-d_1$ and $D_*=d_1+3/4+5/7$. Expand the inverse in nearest-neighbor walks with reciprocal row diagonals as vertex factors. Normalizing the positive first walk sum, $v_2(i)/v_1(i)$ is the expectation of $\prod_j D_j/(D_j+\Delta)$ over visited vertices with multiplicity, where $d_1\le D_j\le D_*$. The product is at most $(1+\Delta/D_*)^{-(1+r_i)}$. Thus the finite-bank distance to the plateau $b_2+4g_2+A_*$ is at most $(A_*-f_2/4)(1+\Delta/D_*)^{-(1+r_i)}$. Conversely one minus the product has mean at most $\min(1,\Delta\,\mathbb E[\ell+1]/d_1)$. The expected walk length is $O(1+r_i)$. Before normalization and omitting the source factor $1/14$, one shortest path weighs at least $D_*^{-1}(8D_*)^{-r_i}$, while the tail starting at k is at most a constant times $(9/41)^k$ by the Jacobi row bound. Split at $3(1+r_i)$, using $(8D_*)(9/41)^3<1$. These bounds independently give $R_i\asymp\min(1+r_i,1/\delta)$ including the zero-speed limit.

| Speed | Axis distance 16 | 32 | 64 | Finite-bank plateau |
|---:|---:|---:|---:|---:|
| 0 | 6.852 | 12.907 | 25.131 | Unbounded as distance grows |
| 1/64 | 6.786 | 12.663 | 24.194 | 320.721 |
| 1/4 | 5.910 | 9.713 | 14.675 | 20.721 |
| 1 | 4.110 | 5.195 | 5.665 | 5.720 |

The [260 intervals](evidence/exchange_profile.tsv) at $n=65$ enclose the transported ratios. The last column is a separate estimate from the identity. At slow advance the distances in the experiment are far short of that plateau. A reviewer checked 24 small cases with independent rational elimination and 604 cases by a 72-digit spectral calculation. Only the Rust forward and reverse checks are part of the scripted replay.

For the information expansion the [outward quadrature](evidence/exchange_shape.tsv) gives $0.00195303306<A(8/3)<0.00195304100$ at initial height one. At height one half the mass is $24/7$ and $0.00152072179<A(24/7)<0.00152072820$. These are coefficients for this topology, spatial scaling and observation interface.

## Evidence and limits

The [interval implementation](src/network/exchange.rs) uses the exact per-tick Schur diagonal $4-4h/(4-h)$ plus fixed contacts, load $b_i+h b_{i'}/(4-h)$ and satellite recovery $(b_{i'}+h c_i)/(4-h)$. It carries the pair inventory into the next tick. It tests the full output with outward enclosures. Its level-based proposals and bounded precision differ from the ideal algorithm in the theorem. See [validation](VALIDATION.md) for acquisition rules, failures and cost accounting.

The proof depends on uniformly positive storage and uptake, a first solve that sees every latent input, independent prefix alternatives, the contact law, a uniform first advance relative to speed, a fixed horizon and terminal accessibility via either surviving branch. In particular an arbitrary newly exposed wall does not necessarily dominate lost conductance in the positive order used here. A spatial coordinate with no hydraulic route can influence a later kinetic response in other models. [FRONT](FRONT.md) gives a two-store counterexample. No comparison here covers arbitrary unknown edge weights, hidden unmeasured changes of the entire hydraulic graph, arbitrary advection, or homogenization through loss of storage. [HIDDEN](HIDDEN.md) explains the obstruction for near-tied gate margins. The [claim audit](PRIOR_ART.md) distinguishes the inherited linear tools from the speed-dependent information result.
