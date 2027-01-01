# Nearly invisible reservoir changes can move the cost of proof

Revision 1. [The first pair](PAIR.md) places the same threshold at every entrance. Here the entrance sizes fill an interval. Both reservoirs start at the **same concentration**. Transfer an exponentially small fraction of liquid, along with its solute, from one reservoir to the other. Keep every private input, every site, every outlet and the total inventory identical.

**The probability that the entire list of surviving passages agrees in the two rocks tends to one. At the same reading budget, the chance of having no proof in hindsight changes by 36.79 percentage points.** The best live observer still fails about 60.57% of the time in both. These figures use the balanced family defined below. No claim is made that every partial obstruction or concentration agrees.

This is a counterexample to inferring the stability of exact proof cost from agreement of outcomes. The relevant threshold is set by how little solute the still-unseen parts **could** contain. For a negative certificate near the transition, almost all passages admit the same particularly cold completion. The demand for certainty makes that completion decisive even though it is exceedingly unrepresentative of a random sample.

## 1. Statement

Use the fluid law and prefix access of [BRANCHING](BRANCHING.md), with no uncertain common supply. Modify only these public data.

* On the first site of row j use capture height $9/8+U_j$, where $w=1/512$ and $U_j=w((2j-1)/m-1)$ for $1\le j\le m$. The numbering of the public marks can be shuffled. All X and Y remain private independent uniforms.
* The reservoir volumes are $\alpha mk,\beta mk$ with $1\le\alpha,\beta\le2$. At A and B use public initial Y values y and $1-y$. The coefficient calculation below works throughout $[0.495,0.505]$ for y. A variation tending to zero about any fixed loading in this interval is also allowed.
* For the tracer use $\Delta=6(1+\alpha+\beta)mk(3k+1)$. If connected, B gets at least $\beta/(1+\alpha+\beta)-\sqrt{\beta/\alpha}/13\ge1/4-\sqrt2/13>1/8$ by the same variance proof. Disconnection gives zero.

Fix $\lambda>0$ and $y_0\in[0.495,0.505]$. Allow deterministic $y_k\to y_0$ and $\alpha_k,\beta_k\in[1,2]$. Use m nearest to $\lambda/p_k(0)$ at the fixed central loading with **unmarked** nominal thresholds. If the actual loading $y=y_k$ varies, evaluate every $a_t,D_k,f,c_k$ at that actual loading. Use the fixed central value only in the balancing pressure, the common nominal comparison and the limiting first-site mean. Write $\mu=m2^{-k}$, $R=m(7/16)^k$. For the main pair set $y=1/2$ and
$$
 \eta_k=2^{-\lceil k/256\rceil},\qquad
 \alpha_\pm=3/2\pm\eta_k,\qquad \beta_\pm=3-\alpha_\pm .
$$
The total fluid volume is $4mk$. The perturbation transfers a fraction $\eta_k/2$ of this total between the two terminals. Each starts with concentration one. Volume and dissolved mass agree in total. Equivalently normalize the total fluid volume to four by the common scaling in PAIR. The amount transferred in those units is $2\eta_k$. All geometry and kinetics at the sites are unchanged.

Let $\rho=2-\sqrt3$, $r=2\sqrt3$, $v=\alpha k$, $h=1-\rho$, $M=(B+B^2)/8$ with B the **finite** chain inverse. Define
$$
 a_1=\frac{v y/8}{2v+h},\qquad
 a_2=\frac{(v+\rho/r)a_1}{2v+h},\qquad
 D_k(y,\alpha)=\rho\big[(1+1/r)a_1+a_2\big].
$$
This is the cumulative excess deposit at the first site of the cold semi-infinite passage, above $45/64$. Write
$$
 a=1/64,\quad b_k=3/64-3M_{11}/4,\quad
 f(t)=\frac{w+D_k(y,\alpha)-t}{2w},\qquad
 c_k(y,\alpha)=1+\frac{27}{28}\left(1-\frac{2f(b_k)+3f(a)}{56}\right).
$$
Here a denotes a local binary corner, distinct from the pressure slope. Both f values are interior for sufficiently large k.

**Window theorem.** For every fixed real z, the hindsight refusal probability at
$$
 q_z=\lfloor m+3\mu+c_k(y,\alpha)R+3z\sqrt\mu\rfloor
$$
tends to $e^{-\lambda}\Phi(-z)$. For $q/m\to x\in(0,2)$, let $s=x/2$ and $\theta$ be the limiting first-site mean under the product tilt excluding that site, calculated at the central y. Then
$$
 A_q\longrightarrow \exp\left[-\lambda\left(s+\frac{w}{\theta}s(1-s)\right)\right],\qquad F_q\longrightarrow1 .
$$

**Common deadline.** Choose the coefficient in the budget to be the average of $c_k(1/2,\alpha_+)$ and $c_k(1/2,\alpha_-)$, with z zero. The plus coefficient is smaller. Both distances from the midpoint in units of $\sqrt\mu$ diverge. At $\lambda=1$ the results are

| Reservoir A | Hindsight failure | Best live failure | Fixed failure | Hindsight / live |
|---|---:|---:|---:|---:|
| Slightly larger | $\to0$ | ≈0.60574 | $\to1$ | $\to0$ |
| Slightly smaller | $\to e^{-1}$ | ≈0.60574 | $\to1$ | ≈0.60732 |

The disagreement probability of the two **hindsight failure indicators** on common samples tends to $e^{-1}$. The change in the budget threshold is a vanishing fraction of total reads. This does not imply a similarly large relative change in average running time.

## 2. Survival and the cold bound

The actual and nominal survival comparisons of BRANCHING continue to hold with $T_1+U_j$ and the old error radii, since both terminal volumes are at least $mk$. The new positive floor is $\ell-w$. At the reference loading the nominal row probabilities are exactly
$$
 p_j=p_k(0)(1+U_j/\theta_k),\qquad
 \theta_k=\frac{\mathbb E\prod_i T_i}{\mathbb E\prod_{i\ne1}T_i}.
$$
This follows by expanding just the first factor. Hence $\sum p_j=m p_k(0)\to\lambda$, $\max p_j=O(1/m)$ and nominal independence gives no survivor with probability tending to $e^{-\lambda}$. The common band in PAIR encloses both dynamics using the unchanged geometry and replacing the floor by $\ell-w$. If the loadings also change by $o(1)$, add their absolute change times $|d_i-d'_i|$. The sum of radii is still $o(1)$. Thus with high probability the full vector of surviving rows agrees. The elementary rate bounds (5) of PAIR apply directly to the unmarked balancing pressure.

The $O(1/k)$ bound alone cannot locate a deadline at the precision above. For that we need the following directional estimate. Measure excess fluid concentration above $15/(16\cdot2^t)$ at tick t. Denote the excess at A by $v_{A,t}$. At B use $v_{B,t}$. These are nonnegative. The cold half-line profiles at the two steps are
$$
 H_1(i)=\rho^i a_1,\qquad H_2(i)=\rho^i(a_2+i a_1/r).
$$
Substitution gives $4H_t(i)-H_t(i-1)-H_t(i+1)=H_{t-1}(i)$ with zero initial site excess. At index zero the A balance gives the displayed formulas for $a_t$. Both profiles decrease strictly for large k.

For **arbitrary** captures, $v_{A,t}\ge a_t$ at both steps. To prove it, use B as given boundary data. Its excess is at least $((1-y)/8)(k/(2k+1))^t$ by retaining just its own previous mass in the end equation. This exceeds $H_t(k+1)$ for large k. At the first tick compare the full chains with $H_1$ by the maximum principle. At the second tick compare only the pieces still attached to A with $H_2$. Truncation drops a nonnegative outward concentration difference at the last remaining site. Losing an entire A edge drops one at A as well. Thus each restricted profile is a subsolution, including at the terminal. The first-step comparison bounds the right hand side. Positivity of the inverse proves the claim.

Set $\Delta_t=v_{A,t}-a_t$ and $E_t=v_{B,t}-H_t(k+1)$. For a row intact after the first step its first site's cumulative excess after two solves is exactly
$$
 D_k+(MY)_1+P_{11}\Delta_1+B_{11}\Delta_2+
                    P_{1k}E_1+B_{1k}E_2,\qquad P=B+B^2. \tag{6}
$$
Every correction is nonnegative. For a proof of failure, a first-step blockage already suffices. Otherwise (6) gives a lower bound uniform in everything left unread.

## 3. Why every short negative proof admits a nearly cold completion

Take a purported negative certificate at $q\le m+6\mu$, which includes the entire window above. Every row needs at least one X read. Otherwise set all X there to zero. Among rows with exactly one read, that bit must be high. At the simultaneous lower endpoints their X values are at most $1/2$ and all their Y values are zero. They all remain intact after tick one, since even the largest first deposit plus $1/2$ lies below the smallest marked height. The fraction of other rows is $f_0\le6\cdot2^{-k}$.

At these lower endpoints the first-site excess of any ordinary row at the first tick is $H_1(1)+B_{11}\Delta_1+B_{1k}E_1$. At the second tick it is $H_2(1)+(B^2)_{11}\Delta_1+B_{11}\Delta_2+(B^2)_{1k}E_1+B_{1k}E_2$. Each exceptional neighbor is bounded by $1/(8\cdot2^t)$. In the normalized end equation fill a missing edge by a neighbor with the terminal's own value, which obeys the same bound. Subtract the half-line balances, using $B_{1k}\le\rho^k$, $(B^2)_{1k}\le(k/r)\rho^k$, $(B^2)_{11}\le1/4$ by domination by the half-line inverse and its square. This gives
$$
 \begin{aligned}
 2v\Delta_1&\le(\rho^k+f_0)/16,\\
 2v\Delta_2&\le(v+1/4)\Delta_1+(1+k/r)\rho^k/16+f_0/32 .
 \end{aligned}
$$
For large k, $\Delta_1\le2^{-k}/(4v)$ and $\Delta_2\le2^{-k}/(2v)$. The four correction terms in (6) sum to less than $2^{-k}$. The bound applies even to an exceptional candidate if it remains intact at tick one. Any candidate with no X first bit high is intact at those endpoints.

This direction uses the total budget. Treating the other rows as freely selectable typical histories would lose precisely the term that locates the transition.

## 4. Counting the short proofs

The one- and four-bit X-only tests still work, since $27/64+w<7/16$. Apart from these, only two kinds of additional five-bit witnesses matter. At the front either $X_1\ge13/32$ with $D_k-U_j\ge a$, or $X_1\ge3/8$ and $Y_1\ge3/4$ with $D_k-U_j\ge b_k$. At the rear only the joint test works. Throughout, inequalities describe almost sure input bins. Exact corner comparisons use the observed prefixes.

For completeness, $D_k\to y d_*$ with $d_*$ as in PAIR. Across the specified y interval, the limiting rear decrease $(1-y)d_*$ is strictly between $b_\infty$ and a, by margins above 0.00032 and 0.00049. At either end two different single Y probes cannot replace the two digits at that same site. Even at the front their largest possible decrease including the mark is bounded in the limit by
$$
 0.505d_*+w+(0.043163+0.015683)/2<3/64.
$$
Thus one Y bit also fails at $3/8$. The interior and all smaller lower corners are covered by the strict bounds in PAIR. At most one site can have at least three X bits under a five-bit budget. At that site (6) proves sufficiency of the two front tests. The lower completion in section 3 proves necessity up to a strip of width $2^{-k}$ at each of the two boundaries. Among rows with all X below $7/16$, the expected count in those strips is at most
$$
 2\left(\frac{m2^{-k}}{2w}+1\right)(7/16)^k=o(1).
$$
Thus with high probability no such row exists, simultaneously for every candidate certificate within budget. This argument is why the cost can be pinned down far more finely than the global terminal error.

Conditional on all X below $7/16$, there is no four-bit proof. At the rear the joint test misses with probability $27/28$. At the front the joint test covers two of 56 cells when active. The X-only test adds three more cells when active, accounting for overlap. Since marks are equispaced, the corresponding active fractions are $f(b_k)$ and $f(a)$ within $1/m$. This gives the displayed $c_k$.

The independent truncated prices in PAIR now have sum with mean $m+3\mu+c_k R+O(R/m)$ and variance asymptotic to $9\mu$. A six-bit proof is still available whenever any of the other $k-1$ sites has $X_i\ge27/64$. The remaining expected fallback allowance is $O(m k^2(27/64)^{k-1})=o(\sqrt\mu)$. Outside the negligible common ambiguity band one full winning row suffices to prove open. On all nominal failures, redrawing just the tight number of nominal winners gives the same conditional Gaussian limit as in PAIR. The necessity argument applies on any event where a proof fits the specified budget. This proves the window theorem.

## 5. The size of the displacement

For fixed k, $D_k$ is linear in y with slope tending to $d_*>0$. Thus the two loading perturbations $y\pm2/k$ at fixed storage shift the centers by order $R/k$ in opposite directions. The same separation persists for $y\pm\eta_k$, since $R\eta_k/\sqrt\mu\to\infty$.

The storage-only pair has identical y. Put $b=\rho/r$. Direct differentiation gives
$$
 \partial_\alpha D_k=\frac{\rho y k}{8}
 \left[
 \frac{(1+1/r)h}{(2v+h)^2}
 +\frac{2v(h-b)+bh}{(2v+h)^3}
 \right].
$$
This is bounded above and below by positive constants times $1/k$ uniformly on the parameter rectangle. Since $c_k$ decreases linearly in $D_k$ with slope $-(27/28)5/(112w)$, the distance between the two centers is of order $R\eta_k/k$. By (5) of PAIR,
$$
 \frac{R^2\eta_k^2}{k^2\mu}
 \ \gtrsim\ \frac1{k^2}
 \left(\frac{0.3828125}{0.378}\,2^{-1/128}\right)^k\to\infty .
$$
Hence the common deadline lies a diverging number of standard deviations from each center. Monotonicity in q and the fixed-z theorem prove the two limiting hindsight probabilities.

**A failed reduction.** Replacing the actual terminal history by no-exchange end concentrations uses $D_\infty=y d_*$, which exceeds $D_k$ by order $1/k$. The frozen model has the same short-proof count with $D_\infty$ up to exponentially small end tails, since the two end values are prescribed and all rows are independent there. This predicts a center too low by order $R/k$. At a budget halfway between the two predictions even their hindsight probabilities disagree by $e^{-\lambda}$ in the limit. The nominal model still predicts the entire survivor vector with high probability. Agreement on sampled outcomes alone would approve a physically consequential error in the cost estimate.

## 6. The price of a live search with visible heterogeneity

The public marks make some rows slightly more promising. Use the central nominal success event of probability $p_j$. The common band absorbs the $o(1)$ probability of any difference involving a real success at the actual sample. On a positive leaf, set an unread X to one in every row with fewer than k reads and retain the actual local variables elsewhere. By the uniform upper envelope and the same band, some row that got at least k reads must be nominally successful, except on an event of probability $o(1)$.

Apply the proof-only revelation argument of [SEARCH §4](SEARCH.md) to the central nominal success indicator of each row. The common physical ambiguity band has already been charged separately. Freeze each posterior $\pi_j$ at the Lth local read with $L=\lfloor\log_2 k\rfloor$. Keep the unweighted deficit $\sum_{\rm light}(1-\pi_j/p_j)_+$. Its drift bound is still $1/2$ per bit. The total of frozen and unfrozen probabilities is a martingale, now with increments at most $2^L\max p_j$. With high probability the light rows have
$$
 \sum_{\rm light}\min(1,\pi_j/p_j)\ge m-q/2-q/L-o_P(m).
$$
For a given sum, their weighted probability is smallest by assigning these unit capacities to the smallest $p_j$ first. Thus the total paid at revelations is at most the sum of the largest fraction $s+o_P(1)$ of the $p_j$ plus $o_P(1)$, with $s=x/2$. The largest n marks sum exactly to $wn(1-n/m)$. The no-hit likelihood bound of SEARCH therefore gives live refusal at least $\exp[-\lambda(s+(w/\theta)s(1-s))]$ in the limit. A live negative decision remains negligible at $x<2$ by the fair-bit count.

Scan by decreasing public mark. The same geometric screen and fallback cost give the matching bound by independent nominal products in the first fraction s. A fixed allocation can give k reads to only $o(m)$ rows and thus has vanishing positive success probability. A positive fraction of the rows get boundedly many reads, making simultaneous negative success improbable by independence of the necessary eligible one bits. This proves the live and fixed claims.

## 7. The first-site mean converges

Here is an explicit estimate avoiding an assumption of a limiting entrance law. Compare two unmarked nominal chains of lengths n and $k<n$ at the same y. Extend the shorter tilted law by independent uniform sites. Tilt each by every threshold except the first. Let $h_j=2^{j-k}$. The full-line positive kernel has exponential sum
$$
 G=\sum_{j\in\mathbb Z}M_\infty(j)2^j=5/36
$$
by substituting 2 into $B(z)=1/(4-z-z^{-1})$ and using $M=(B+B^2)/8$.

For $i\le k$ the left coefficient d increases by some $D\ge0$, and the right coefficient $d'$ decreases by E. The kernel increases entrywise by the walk expansion, so its row change sums to $E-D\ge0$. In particular $|T_i^n-T_i^k|\le E\le d_i^{\prime k}\le h_i/32$ by the half-line bound. The absolute difference of the conditional log-density derivatives in coordinate j for the two lengths, at identical other inputs, is bounded for $j\le k$ by
$$
 \frac{h_j}{32\ell}(1+G/\ell)< h_j/7.
$$
Indeed differentiate the log product and use the column change, then the threshold change with the full-line kernel. For $j>k$ use $s_0/\ell\le h_j/7$, $s_0=3/32$. A log ratio of oscillation at most b bounds total variation by $1-e^{-b}\le b$. Changing another coordinate l within the longer chain costs at most $C_{jl}=\sum_i M^n_{ij}M^n_{il}/\ell^2$ in the same metric by differentiating again. Moreover $\sum_l C_{jl}h_l\le(G/\ell)^2h_j<h_j/4$.

Start with any coupling of the two tilted laws. At each step choose a common uniformly random coordinate and maximally couple its conditional redraws. Each marginal stays stationary. If $D_t$ is the maximum over j of disagreement probability divided by $h_j$, then
$$
 D_{t+1}\le(1-3/(4n))D_t+1/(7n).
$$
Its upper limit is at most $4/21$. Comparing the two first-site thresholds gives
$$
 |\theta_n-\theta_k|\le h_1(1/32+4G/21)<2^{-k}/8 .
$$
This proves existence with a uniform tail bound. The [quadratic enclosure](evidence/branch_population.tsv) at 32 sites for $y=1/2$ gives $0.37554<\theta<0.37555$ including that tail.

## 8. Scope and checks

The equispaced public offsets can also be replaced by iid public uniform offsets independent of X,Y, identical between the two samples. Conditional on the marks the same row arguments apply. The empirical mean and the two threshold fractions have errors $O_P(m^{-1/2})$ by bounded variance. The cost error $O_P(R/\sqrt m)$ is $o_P(\sqrt\mu)$. The expected number of marks in the exceptional strips with all X low is still negligible. The sum of the top fraction divided by m tends to $ws(1-s)$ by the law of large numbers for a fixed quantile and the bounded marks. In fact the conditional limits hold for almost every sequence of public arrays at the given deterministic parameters. For each fixed tolerance the scaled price error has exceptional probability $O(R^2/(m\mu))=O((49/128)^k)$ by Chebyshev. The expectation of the conditional probability of a problematic strip is $O(m(7/32)^k)=O((7/12)^k)$. The empirical mean and fixed-quantile estimates have exceptional probabilities $O(1/m)$. These bounds are summable, so Borel–Cantelli, applied at a countable sequence of tolerances, supplies the conditional version. This assertion concerns the public marks. A privately unknown mark would introduce an additional query problem.

[The executable witness](examples/branch_population.rs) uses 4,096 heterogeneous passages and five lengths through k = 512. At the chosen low completion, changing storage multipliers from $(1,2)$ to $(2,1)$ moves the label received at B from 0.49508 to zero at k = 512. Both cases start at identical concentrations with identical total mass. These are **large** direct storage swaps and deliberate boundary cases. The exponentially small transfer is established by the analysis above. No floating-point experiment purports to resolve the entire balanced ensemble.

This construction uses zero-error decisions, many competing paths, a narrow budget window and public geometry with positive density at the relevant binary corners. The width of that window is large compared with statistical fluctuations while small relative to total observations. The result gives a reason to check the cost of proving a decision separately from the accuracy of the simulated decision.
