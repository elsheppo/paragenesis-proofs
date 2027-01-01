# The cost of predicting a disordered pair of banks

Revision 1. Suppose one unknown opening is locally invisible in the chosen measurement, while its neighbor has a large effect. Or suppose that increasing two openings separately has opposite effects. One can still decide how many digits of each opening to read without knowing in advance which of those situations applies. This chapter removes the zero-input assumption from [FOLD](FOLD.md) and the common geometry requirement from the second solve. It also gives a sufficient criterion for other physical systems.

## The price at each input

Use the exact calibration in FOLD. Every first height is independently unknown in $[1/2,1]$, with $h_i=(1+x_i)/2$. Each site has its own **public** residual height $\rho_i\in[0,1/4]$ and any one of the three public interventions. They can vary arbitrarily in space. As before, the first uptake pays for the entire prescribed sweep and the intervention budget is booked separately. The two gates both close at one or both at two, according to the public thresholds. Take one of the following requests.

* **Early** asks for the downstream B concentration $F_1$ at one.
* **Late** asks for the B concentration $F_2$ at two on the later schedule.
* **Joint** asks for both on the later schedule.

Full width $\epsilon$ is required on each scalar. The complete cumulative downstream history and both gate labels cost the same to the stated additive order as Early or Joint on the respective schedules. A late concentration can be recovered by differencing two cumulative readings, losing at most a factor two in width. Going forward, the isolated B recurrence gives a cumulative coefficient bounded by two on the last live concentration for any later time. The result for one post-seal increment follows by the exact tolerance change in FOLD.

Use the bank and three core rows after elimination of satellites as in FOLD. Write $P=A(h)^{-1}$ for the first inverse and $K=A(\rho)^{-1}$ for the second, with both gates present. For each bank i define
$$
 k_i=\begin{cases}P_{Bi}&\text{Early}\\K_{Bi}&\text{Late or Joint},\end{cases}
 \qquad \gamma_i=\max_{F\ \mathrm{requested}}|\partial_{x_i} F(x)|.
$$
With $L=\log_2(1/\epsilon)\ge1$, $M=\min(n,L)^3$, the shortest sound transcript C and the cost Q of **one adaptive observer** satisfy, uniformly over all inputs and public dispositions,
$$
 \boxed{\displaystyle C,Q=
 \sum_i\max\left\{0,\quad \frac12\log_2\frac{M k_i}{\epsilon},\quad
 \log_2\frac{M\gamma_i}{\epsilon}\right\}
 + O(M).}
$$
A vanishing gradient has log minus infinity. The observer receives neither gradients nor first geometry nor flags indicating a cancellation. The unknowns are consecutive binary prefixes with both endpoint names allowed. One bit is one geometry query. Arithmetic on public data is separate. The theorem is instance-specific on every such name. The displayed maximum is the price of the **harder** of a slope and a curvature requirement. A cancellation removes only the slope requirement.

## A general argument for signed measurements

Here are the conditions under which the argument works on a product of intervals. They isolate which parts of the proof depend on diffusion.

1. Use a fixed finite number of scalar observables. Each has an affine tangent at every anchor. Suppose the absolute remainder to **any** other admissible point is at most $C_1\sum k_i(x)(y_i-x_i)^2$. At least one requested scalar, possibly after a sign change, has remainder at least $c_1\sum k_i(x)(y_i-x_i)^2$ with $c_1>0$. The same weights at the **anchor** apply across the whole displacement.
2. Relevant sites number $O(M)$ after a truncation with uniformly negligible output tail. The true slopes are bounded by a constant times k. There must be a way to obtain a first round of widths $w_i$ with a uniform tangent error $O(\epsilon)$ on that whole prefix box, at each site costing at most its quadratic allowance plus $O(1)$. If k is hidden this last condition needs proof.
3. The algorithm can form an affine surrogate valid to that accuracy throughout the box. For example use the tangent at a representative input and prove the quadratic budget there. A truncated surrogate suffices if the omitted output is uniformly small.

**Lower bound.** Fix any purported sound box containing the actual x, with side lengths $w_i=2^{-d_i}$. Take a far endpoint simultaneously in every coordinate, giving displacement z with $|z_i|\ge w_i/2$. Take a second possible history at $x+\eta z$ for a fixed $0<\eta<c_1/(2C_1)$, also less than one. Then
$$
 F(x+z)-\eta^{-1}F(x+\eta z)+(\eta^{-1}-1)F(x)
 \ge (c_1-\eta C_1)\sum k_i z_i^2 .
$$
Every linear change cancels exactly. The left side is at most $\epsilon/\eta$ by soundness. Hence $\sum k_i w_i^2=O(\epsilon)$. Every affine tangent now has oscillation $O(\epsilon)$ over the box. Its exact oscillation is the sum of absolute slopes times widths. Summing over the fixed number of targets gives $\sum\gamma_i w_i=O(\epsilon)$. Apply AM–GM separately on the sites where the positive quadratic or linear term in the formula wins. For a winning set of size N the loss relative to M is at most $O(N+N|\log(M/N)|)=O(M)$. The lower bound needs neither a margin in the private binary tails nor monotone outputs.

**Upper bound.** Use the first round in the hypotheses with sufficiently small constant slack. Let $\hat\gamma_i$ come from the resulting affine surrogate. Allocate further digits up to total depth $\lceil[\log_2(C M\hat\gamma_i/\epsilon)]_+\rceil$ where needed, with C a sufficiently large fixed constant. Enclose the affine ranges and the certified approximation errors. The sum of the linear spreads is small enough, so the observer can stop. To charge it, the actual tangent and the surrogate are each uniformly accurate on the first box. Their difference has oscillation $O(\epsilon)$ there, giving
$$
 \sum_i w_i|\hat\gamma_i-\gamma_i|=O(\epsilon)
$$
by the exact affine oscillation, applied separately to each target. The excess beyond the larger of the first depth and the ideal linear depth is at most a constant plus
$\log_2(1+C M w_i|\hat\gamma_i-\gamma_i|/\epsilon)$ per site. Sum using $\log(1+s)\le s$. This proves an additive $O(M)$ bound without resolving the sign of any near-zero derivative. The argument also works when omitted coordinates of the surrogate have zero slopes.

## Why the necessary curvature is present here

Use the first reduced solution $1+v$, $g(h)=J(h-1/2)^2/d(h)$, mass shift D and satellite ratio $\alpha(h)=bh/d(h)$ from FOLD. Primes below are **height** derivatives. On $[1/2,1]$,
$$
 0\le v_i<.004,\quad .105<g''<.113,\quad -.125<D''<0,
 \quad 0<D'<.123,\quad |g'-D'v_i|<.058 .
$$
In particular $g''=2Jd(1/2)^2/d(h)^3$. Fix an anchor h and let $\xi=\tilde h-h$, $u=\tilde v-v$. For any nonnegative source W put $R=PW$ and $\|u\|_R^2=\sum_{\rm bank} R_i u_i^2$. Take W giving positive bank weights. The exact square identity in FOLD, multiplied by R and summed, gives
$$
 4\|u\|_R^2\le2\sum_{\rm bank}R_i u_i(Au)_i ,
$$
since $Au$ vanishes on the core, $R^\top A=W^\top\ge0$ and the remaining squared differences are nonnegative. This estimate does not grow with the distance across the lattice. Now
$$
 Au=\Delta g-\Delta D\,v-\Delta D\,u,\qquad
 \|u\|_R\le\tfrac12(.058\|\xi\|_R+.0615\|u\|_R)
 \le .030\|\xi\|_R
$$
where the last bound follows by solving the preceding inequality. The estimate on $\Delta D$ uses the full possible height change $1/2$. The exact tangent remainder for $W^\top v$ is
$$
 \sum_{\rm bank}R_i\big(\Delta g_i-g'_i\xi_i-
    (\Delta D_i-D'_i\xi_i)v_i-\Delta D_i u_i\big).
$$
The last term costs at most $.123(.030)\|\xi\|_R^2$. The whole expression therefore lies between $.048$ and $.061$ times $\|\xi\|_R^2$. Early takes $W=e_B$, so this proves both inequalities in the first condition with k at the actual anchor.

For the late scalar write $k=Ke_B$ on all rows for now. The local coefficients $V_i,U_i$ are those of FOLD with each site's own $\rho_i$ and flags. In particular $1\le V_i$, $0\le U_i<.116$. At fixed v write
$$
 y(h,v)=(w+bh(1+v))/d(h),\quad
 W_i=k_i(V_i+U_i\alpha(h_i))\ \text{on banks},\quad
 W_i=k_i\ \text{on the core}.
$$
Freeze this W at the anchor. With $R=PW$ we have $k_i/6\le R_i\le39.1 k_i$. The first inequality keeps only the diagonal. For the second use
$$
 K-P=K\operatorname{diag}_{\rm bank}(D(h_i)-D(\rho_i))P .
$$
Each displayed mass gap exceeds .0345 and $V_i+U_i\alpha(h_i)<1.26$. The core contribution is bounded by $2.5 k_i$ by the B equation as in FOLD. In particular $P_{Bi}\le k_i$, so the early scalar still has the requisite upper estimate on the joint request.

The two derivatives in the height convention are
$$
 (F_1)'_i=P_{Bi}(g'_i-D'_i v_i),\qquad
 (F_2)'_i=R_i(g'_i-D'_i v_i)+k_i U_i\,\partial_h y(h_i,v_i).
$$
Divide by two for the charged variables x. The two extra remainder terms in $F_2$ beyond the frozen $W^\top v$ expression are
$$
 \sum_{\rm bank} k_i U_i\Big(
 y(\tilde h_i,v_i)-y(h_i,v_i)-\partial_h y(h_i,v_i)\xi_i+
 (\alpha(\tilde h_i)-\alpha(h_i)) u_i\Big).
$$
Use $|\partial_h^2 y|<.0104$ and $|\alpha'|<.123$ to bound their absolute value by
$6(.116)(.0104/2+.123(.030))\|\xi\|_R^2<.0062\|\xi\|_R^2$. Thus $.041$ and $.070$ are valid lower and upper factors for the entire late remainder in this R norm. One can use $\eta=1/4$ in the lower-bound test by retaining R in both comparisons before converting to k. The analytic experiment now covers arbitrary spatial disorder, including sites with negative slopes, and every segment inside a compatible box.

## Finding the unknown first weights

All reduced matrices have diagonals at most six, row sums at least two and nonpositive off-diagonals. Their nonnegative walk series gives exponential spatial tails. Restrict to a radius $O(L)$, grounding the missing neighbors while preserving their diagonal terms. Use the centered first variable v with boundary zero, then ground the second concentration. The first tail is bounded by a constant times $(2/3)^{\rm radius}$ up to a fixed distance shift. The second may pass through two inverses, giving at most a linear distance factor by walk counting, with bounded local multipliers. The truncated output is therefore uniformly accurate at a sufficiently large fixed radius multiple. All the comparison and energy estimates apply on the truncated graph, and grounded actual weights are bounded by full actual weights. It contains $O(M)$ sites. For Late and Joint the second k is public, so allocating by its quadratic term with constant slack is immediate.

For Early let U be the grounded B column at the lower height endpoints of the current prefixes, k now the actual grounded column and P the actual grounded inverse. Mark all sites with $U_i w_i^2\ge3Z/4$, $Z=\max_i U_iw_i^2$, and read one new digit at each until $Z$ is sufficiently small compared with $\epsilon/M$. As lower endpoints increase, U decreases. Thus Z drops by a factor at most $3/4$ per batch. To control overpayment we need a comparison at marked sites only.

Eliminate the three core rows. The bank Schur complement has row sums at least four. The correction to a feeder row is bounded by its one link to the core by the maximum principle on that core with boundary data one. Only the existing feeder-to-feeder link can receive an additional off-diagonal. The bank diagonals stay below six. Consequently the inverse walk tail starting at distance l has total weight at most $3^{-l}/4$. A shell contains at most $8(l+1)^2$ sites in the two octants. Cauchy–Schwarz shell by shell gives
$$
 \sum_j\sqrt{P_{ji}}\le \sqrt2/(1-1/\sqrt3)^2<8 .
$$
For the inverse at lower endpoints, factor walks through j at first visit. The weight of walks through j cannot exceed the full entry. Inverse order and the bank diagonal bound then give $U_jP_{ji}\le U_i/4$. With $\Delta D_j\le .0615 w_j$, the resolvent identity yields
$$
 U_i-k_i\le .0615\sum_j U_j w_j P_{ji}
   \le .246\sqrt{U_i Z}.
$$
At any marked site $k_i>.71 U_i$, since $w_i\le1$. Its last first-round read therefore charges to its actual quadratic allowance within a constant. The quadratic budget holds throughout the final first-round box since U dominates every compatible column. This proves the missing constructive condition with $O(L)$ batches of public linear solves. A subsequent affine surrogate uses one fixed number of forward and adjoint solves. The weighted errors argument above lets its derivatives differ from the full derivatives.

## A consequence for shrinking signals

Suppose the actual x values all equal $\alpha\in[0,1]$ with no such promise given to the reader. The first maximum principle gives $v_i\le .058(\alpha/2)^2/4$. Then $g'_i-D'_i v_i\asymp \alpha$ uniformly, including zero, by $g'(1/2)=0$ and the second derivative bounds. Thus the late slope is comparable to $k_i(\alpha+r_i)$, with $r_i=\rho_i$ if the profile is retained and zero otherwise. Replacing r in FOLD by $\min(1,\alpha+r_i)$ gives the pointwise late law. With any fixed positive $\alpha$, even an emptied passage costs the full linear price here. The worst late price over all inputs equals $\sum[\log_2(M k_i/\epsilon)]_++O(M)$ because the upper slopes are uniformly bounded and the all-one input attains this scale. The all-zero and quarter-height special cases in FOLD remain useful because they isolate the physical source of the linear term.

## Evidence

The [Rust reader](src/network/exchange/residence/curvature.rs) computes interval derivatives as differences of positive terms. Its practical first batch uses one provisional upper column, followed by midpoint sensitivities and a new enclosure after acquisition. It can repeat or refuse. The terminal error includes unrestricted exterior data on both solves. For fixed exterior values the same remainder proof works, since differences see no exterior forcing. Bounding the whole range over those values covers correlated exterior histories too. The algorithm charges only digits, counts all acquisition passes and limits the radius to 26 and depth to 48. It requests Early or Joint directly. These finite policies share the proof's enclosure principle but have no asserted asymptotic optimality guarantee.

[Tests](tests/curvature.rs) use a separate pointwise solve retaining both mixed stores, direct hyperbolic coefficients and Jacobi iteration. They check 1,280 partial derivatives, including negative ones, and 80 whole-displacement remainders on 40 irregular banks. Ninety acquisitions are checked against the true input and four compatible completions each. A deliberately unattainable binary64 precision exercises refusal. In the [work table](evidence/curvature.tsv), Joint at $L=36$, $n=2^{20}$ on the disordered fixture visits 910 sites at radius 13. It reads 1,530 pilot digits and 651 more, returning maximum width $7.281\cdot10^{-12}$ after 265,683 linear row updates. These numerical checks supplement the proof. They do not validate unrestricted free-boundary kinetics.
