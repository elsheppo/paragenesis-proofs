# What it costs to find a proof before you know the answer

Revision 1. A short certificate can exist for the true seal time even though no observer knows where to look for it. We can quantify that distinction under an explicit law of inputs.

Give a reader q binary questions about an initially unknown history. It must decide the event with certainty or say it needs more. For long histories the chance that **no certificate of that length exists** is about **41.61%** of the chance that **the best live reader still needs more questions**. Equivalently, in the limit, about 58.39% of the best reader's remaining cases already admit a short certificate somewhere. A review after the fact would underestimate the cost of finding the answer.

This is a ratio of **probabilities of missing the same budget**. It is neither a ratio of mean work nor a probability of making a wrong prediction. All the answers issued must be sound for *every* compatible completion. The distribution is a mathematical experiment, independent uniform inputs, with no claim about real mineral populations.

The result applies to [the age of a dissolved profile](OLDEST.md) and to [uncertain physical areas](BUNDLE.md). The common number comes from the binary observation rule. The two physical models have different decay rates for the probabilities themselves.

**Scope update.** [Aligned physical sensitivities](RESONANCE.md) can destroy the single limiting ratio. [Competing growing passages](BRANCHING.md) have different search laws, with a [matched pair](PAIR.md) that separates the cost of certifying nearly identical outcomes. Both tests change hypotheses used below.

## 1. Statement and access model

For each finite problem draw $x_i$ independently uniformly on $[0,1]$. One query gets the next binary digit of a chosen coordinate, as in OLDEST. The event is $F(x)\ge0$. Real comparisons and evaluation of public data are free. The only access to private inputs is through those digits. Dyadic ambiguities and the threshold itself have probability zero. They still count as possible completions when certifying a box. Write

* $C_q$ for the probability that **no** certifying prefix box of total depth at most q contains the sample with its supplied names. This grants knowledge of the sample when choosing a box, but the box must prove the answer on its entire extent.
* $A_q$ for the infimum probability of remaining unresolved after q questions over sound adaptive decision trees. The tree may depend on the budget. Randomization cannot improve the infimum, since each fixed seed must be sound.
* $G_q$ for the unresolved probability of the single schedule which always reads a coordinate with largest $w_i2^{-d_i}$, stopping on successful comparison of both corners. The weights are public and $d_i$ is the number of digits already read there. Ties use index order.

For the history experiment $F=S-64$ and $w_i=r^i$, $r=1/(1+\pi^2)$. For the aperture experiment $F=S-64H$ and $w_i=20^{-j}$ on shell j. Set
$$
 W=W(q)=\min_{\sum d_i=q}\sum_i w_i2^{-d_i},\qquad
 M=\max_i w_i2^{-d_i^*},\quad m=\#\{i:d_i^*>0\}
$$
with $d^*$ the greedy schedule continued regardless of answers. It attains the minimum because each marginal width saving halves. Set $m=1$ by convention at zero. For either family with at least two inputs,
$$
 C_q\le A_q\le G_q,\qquad C_q\asymp A_q\asymp G_q\asymp W
$$
with fixed comparison constants independent of dimension and budget.

For the sharper statement let the **number of active inputs m tend to infinity**. We allow budgets well beyond activation of the final coordinate. Define the graph $x_0=\tau(x_{1:})$ by $F=0$, and the common limiting slope $\kappa$ below. Put
$$
 D=\int_{[0,1]^{N-1}} \frac{\kappa(\tau(z),z)}{\partial_0 F(\tau(z),z)}\,dz.
$$
D can depend on the finite dimension. It stays bounded above and away from zero. Then
$$
 \boxed{\displaystyle G_q\sim A_q\sim D W,\qquad
 C_q\sim \eta D W,\qquad
 0.416105938607 < \eta < 0.416105938608 .}
$$
Greedy achieves the first equivalence. Any sound adaptive reader has the corresponding lower bound. A wasteful strategy can of course have larger tails.

## 2. Conditions separating the physics from the observations

The proof works for a family with the following properties. These are sufficient conditions. For instance, the earlier signed-curvature example does not meet the first one.

1. The weights decrease weakly from $w_0=1$, have uniformly bounded sum and $w_1$ is bounded away from zero. For constants $0<b<B$, $b w_i\le\partial_i F\le B w_i$. For every fixed choice of the other inputs the unique root in $x_0$ lies a uniform positive distance from both ends.
2. In distance $\sum w_i|x_i-x_i'|$, $\partial_0 F$ and a positive bounded function $\kappa$ are uniformly continuous, with uniform moduli over dimensions. Uniformly as index i tends to infinity, $\partial_i F/w_i-\kappa\to0$. A finite set of exceptional recent variables is allowed.
3. The inactive weights sum to $O(mM)$ for all budgets and to $o(mM)$ when m diverges. Then $W\asymp mM$ since active widths are in $[M/2,M]$. For the sharp statement require $m^kW\to0$ for every fixed k, only $o(m)$ active depths below any fixed integer, and equidistribution on $[0,1]$ of the phases
$$
 \theta_i=-\log_2(w_i2^{-d_i^*}/M)
$$
over active indices. Endpoints of the phase convention do not matter.

For the history model use (1) of OLDEST with $b=.29$, $B=.54$. The newest input zero gives $y_1\le\lambda-m_0<.035$ even with all older inputs one. The newest input one gives $y_1\ge m_0>.42$. The strict margins in RECEIVER establish the root assertion. Derivatives are smooth functions of the first four y values, uniformly Lipschitz in the indicated metric. The slowest odd sine mode gives
$$
 \kappa(x)=4r(1-r)\sum_{t=1}^4 r^{t-1}\partial_{y_t} S(x),
$$
with error in the normalized slope $O((r_1/r)^i)$. The geometric widths give condition 3 by the irrational rotation argument of OLDEST. The aperture verification is in BUNDLE.

## 3. Finite comparison, including a lower bound with hindsight

A mixed greedy box implies $|F|\le BW$. Integrating on $x_0$ gives $G_q\le 2BW/b$. Conversely take a small constant c and the strip $-g<F<0$ with $g=c m M$. Choose c below the uniform endpoint margins divided by an upper bound on $mM$. The strip probability is between $g/B$ and $g/b$. On it each individual coordinate has density at most $B/(b w_1)$ relative to uniform. Integrate out $x_0$ for any other coordinate, and $x_1$ for $x_0$. Moreover the joint distribution of **all except the first** has density at most $B/b$ relative to product uniform. The same bounds hold for either side or a centered strip of fixed small width. No conditional independence of the inputs is being assumed.

At depth d the upward room in coordinate i is $2^{-d}U_i(d)$ with $U_i(d)=1-\{2^d x_i\}$ uniform before strip conditioning. A successful box in the negative strip requires
$$
 \sum_i w_i2^{-d_i}U_i(d_i)\le g/b .
$$
To include all depth choices simultaneously, fix $P>1$, $\alpha=P/M$, $L_i=\log_2(\alpha w_i)$, and put
$$
 Z_i=\left[\sup_{d\ge0}\{L_i-d-2^{L_i-d}U_i(d)\}\right]_+ .
$$
For $z>0$ a union bound over $d<L_i-z$ gives a conditional tail at most $4B2^{-z}/(b w_1)$ by summing $(L_i-d-z)2^{d-L_i}$. Thus conditional expectations are bounded by a constant independent of P, m and q. With probability at least half on this strip the sum over active indices is at most $K m$ for a fixed K, by Markov's inequality. Sum the defining inequalities for $Z_i$ over these indices, using $w_i2^{-d_i^*}\ge M/2$. A successful certificate would need at least
$$
 q+m(\log_2 P-1-K)-\alpha g/b
$$
digits. Choose P sufficiently large, then c sufficiently small. This exceeds q. At zero budget the root condition directly implies all three probabilities are one. This proves the uniform comparison.

## 4. The optimal live probability

Write $v_i=w_i2^{-d_i^*}$. Phase averaging gives $W/(mM)\to1/(2\ln 2)$. On a strip $|F|\le K W$ with any sufficiently large fixed K, the upward weighted room for the greedy schedule is $(1/2+o_p(1))W$. So is the downward room. To prove it, drop the first coordinate at cost at most M. For the others use the variance bound $\sum v_i^2\le MW$ under product uniform, then the bounded joint density from §3. Replacing normalized slopes by $\kappa(x)$ changes the response by $o(W)$ uniformly, by dropping a growing but negligible number of early coordinates and using continuity along the box. Thus the undecided region differs in measure by $o(W)$ from
$$
 |F(x)|<\tfrac12\kappa(x) W .
$$
Indeed one may first enlarge and contract the right side by a fixed $\delta W$, then send $\delta$ to zero. Along each line in $x_0$, uniform continuity and the derivative floor give width $\kappa(\tau,z) W/\partial_0F(\tau,z)+o(W)$ uniformly. The integral is $D W+o(W)$.

**Why an adaptive tree cannot improve that leading term.** This is the part where conditioning directly on the last box could otherwise give a false argument. A tree can select highly unequal widths using the digits it has seen. Continue any already answered leaf to total depth q. For a point of the fixed strip that has received a sound answer, the weighted room in the relevant direction is at most $K W/b$.

* Apart from a subset of measure $o(W)$, **any** successful box there must have $d_i\ge d_i^*-s$ at each active coordinate, with $s=\lceil5\log_2 m\rceil$. A shorter depth needs a fractional room below $K W 2^d/(bw_i)$. Sum over such depths by a geometric series, then over m indices and both signs using the conditional marginal bound. The conditional exceptional probability is $O(m^2 2^{-s})$. This also applies when the box is chosen with complete hindsight.
* Consider all actual terminal leaves meeting this restriction and the strip. Their **whole union** has measure $O(m^5W)$. Indeed the weighted diameter of each is at most $2^s W$, so all are in a strip enlarged by the derivative ceiling. This argument uses no bound on the number of leaves.
* In each entire leaf the unread remainders are independent uniforms under the original input law. For active coordinates truncate the actual widths to $v_i'=\min(w_i2^{-d_i},M(2+s))$. They satisfy
$$
 v_i'\ge v_i-(M/2)(d_i-d_i^*) .
$$
Each extra read saves at most $M/2$ from the optimum allocation. Reversing one read costs at least $M/2$. The cap keeps this inequality since no more than s reads were undone. The sum over active indices is therefore at least $W-o(W)$, even if the tree spent reads on inactive variables. Remove the first $\lceil\log_2 m\rceil$ coordinates at a further cost $O(M\log^2 m)=o(W)$.
* By [Hoeffding's bounded-sum inequality](https://doi.org/10.1080/01621459.1963.10500830), the upward and downward sums with these truncated weights both exceed $(1/2-o(1))W$ except on a fraction at most $2\exp(-c'\sqrt m/\log^2 m)$ of each leaf. Use deviation $m^{-1/4}W$. The estimate holds **before** restricting to points near the switch. Summing over disjoint whole leaves of total measure $O(m^5 W)$ costs $o(W)$. On those late indices the actual slopes along the leaf differ from $\kappa(x)$, after normalization, by $o(1)$ since $m^5W\to0$.

Consequently even an adaptive tree cannot resolve the inner strip $|F|<(\kappa/2-\delta)W$ except on measure $o(W)$ for any fixed $\delta>0$. Integrate and let $\delta$ decrease. This proves the matching leading lower bound uniformly in the tree.

## 5. The price with hindsight

For the negative side minimize the upward room. For the positive side minimize the downward room. Consider a typical active index with greedy depth $d_i^*$ and normalized width $t=2^{-\theta_i}$. Relative to that depth let k be the integer change in digits. In units of M, upward cost at this coordinate is
$$
 t R_k,\qquad R_k=\sum_{l>k} B_l 2^{-l},
$$
where $B_l$ is one for a **zero** binary digit at position $d_i^*+l$. For downward room complement the bits. Under product uniform, use independent fair bits for all integer l, extending beyond the first physical bit for a lower bound. Real choices require $k\ge-d_i^*$. A budget q amounts to $\sum k\le0$ on active coordinates, with any spending on inactive ones further reducing the available budget.

Define for a positive price p
$$
 f_p(\theta)=\mathbb E\min_{k\in\mathbb Z}
       \{2^{-\theta} R_k+p k\},\qquad
 J(p)=\int_0^1 f_p(\theta)\,d\theta,\qquad C=J(1).
$$
Every choice with $\sum k\le0$ costs at least the sum of these pointwise minima before expectation. The minimum is integrable. A positive minimizing k is at most $1/p$, and a negative minimizer $-j$ requires $R_{-j}\le 2(1+pj)$ on $[0,1]$. Its probability is $O_p((1+j)2^{-j})$ since $R_{-j}$ is uniform on $[0,2^j]$. These estimates hold uniformly on compact positive price ranges.

The random shift $R_{k+1}\overset{\rm law}=R_k/2$ holds jointly in k by shifting the independent bits. Therefore $f_1(\theta+1)=f_1(\theta)-1$. The shifted integrals of $f_1(\theta)+\theta$ are constant and
$$
 J(p)=p(C-\log_2 p),\qquad
 p_*=\arg\max J=2^C/e,\qquad J(p_*)=p_*/\ln 2 .
$$

Here are details connecting this dual calculation to feasible integer boxes and to the shrinking strip.

1. **Lower bound.** Work on the strip of §4. For any successful box its relevant weighted room is $O(W)$. Ignore the first $\lceil\log_2 m\rceil$ active variables where limiting slopes need not hold. By the short-depth exclusion their total negative k is at most $O(\log^2 m)$ in magnitude, outside measure $o(W)$. The remaining sum of k is at most that amount. Sum the pointwise minima at $p_*$ there and subtract $O(\log^2 m)$. Their mean converges in probability to $J(p_*)$ by bounded second moments, independence under product uniform and phase averaging. The mean functions are Riemann integrable by finite truncation and the uniform tail bound. This concentration transfers to the strip using the joint density of all coordinates except zero. The fictitious earlier bits used for the lower bound can be independent auxiliaries. The actual cost always exceeds that lower bound, so integrating out the auxiliaries preserves the probability statement. Along the relevant segment use distance $O(W)$ and nonnegative slopes. The minimum possible response change for a successful box is bounded below by $(\kappa J(p_*)-o_p(1))mM$.
2. **Upper bound.** Choose a fixed $p>p_*$ and truncate offsets to $[-J_0,J_0]$. Freeze the first $\lceil\log_2 m\rceil$ variables and all coordinates with $d_i^*<J_0$ at their greedy depths. Their contribution plus that of inactive coordinates is $o(mM)$ for fixed $J_0$. On the others choose the minimizer with complete knowledge of the bits. The limiting mean offset as $J_0\to\infty$ is $J'(p)<0$. Indeed except for a countable set of phases, ties between any two offsets are impossible because their cost difference uses a finite binary sum. Differentiate under the expectation and integral using the uniform tail bounds. The truncated means converge by the same bounds. Hence for sufficiently large fixed $J_0$ the sample allocation meets budget with probability tending to one on the strip. The mean cost tends, in the successive limits, to $J(p)-pJ'(p)$. A bounded truncation keeps the whole displacement $O_{J_0}(W)$, so replacement of the normalized slopes is valid. Let p decrease to $p_*$. This proves attainability in probability for each relevant direction, allowing unused digits.

The greedy one-sided room is asymptotic in probability to $mM/(4\ln2)$. Thus the hindsight strip has relative width $\eta=4p_*=4\exp(C\ln2-1)$. The same inner and outer strip argument as in §4 converts room to probability. It suffices to work on $|F|\le KW$ since the greedy box already succeeds elsewhere. This completes the proof.

## 6. Computing the constant without sampling

At $p=1$ a positive offset cannot improve on zero. Moving backward j positions increases $R$ by $V_j$, a uniform integer from zero to $2^j-1$, with $V_k=V_j\bmod2^k$ for $k<j$. Put
$$
 I=\int_{1/2}^1 \mathbb E\max_{j\ge0}(j-tV_j)\,\frac{dt}{t}.
$$
Since the mean baseline is $1/(4\ln2)$, $C\ln2=1/4-I$ and $\eta=4\exp(-3/4-I)$.

The [integer program](examples/constant.rs) sums only **new gains** when j is appended. Only $v<2j$ can help. For each such v integrate the positive part of the minimum of the lines
$$
 j-k-t(v-(v\bmod 2^k)),\quad 0\le k<j
$$
with weight $2^{-j}dt/t$. Split at the exact rational crossings, including zero. The integrated tail beyond J is at most $2(J^2+4J+6)2^{-J}$ by bounding the gain by j and counting at most $2j$ words. Directed arithmetic uses units $2^{-57}$. Evaluate each log ratio by 20 odd atanh terms at argument at most $1/3$, whose tail is bounded by $2(1/3)^{41}/(41(1-1/9))<2^{-57}$. For $0\le z\le4$ the exponential after degree 47 misses at most $2\cdot4^{48}/48!<2^{-57}$. Reciprocal endpoints are reversed. At $J=56$ the [enclosure](evidence/constant.tsv) in units of $2^{-57}$ is $[59967185601846727,59967185601852409]$. A separate test enumerates every word through 11 and compares numerical midpoint integrals.

## 7. Finite experiments and crossover

For the history model with N equal to two there is a direct reason for exact equality of the greedy and best adaptive probabilities at **every** budget. Positivity in OLDEST and positive moment ratios give $1/16<m_1/m_0\le\partial_1 S/\partial_0 S\le r<1/8$. The ratios $m_{i+1}/m_i$ are increasing by Cauchy–Schwarz. Hence the ranking of any two next dyadic moves agrees everywhere with the public weights. In a mixed rectangle, if bisecting the weaker coordinate certifies one half, bisecting the stronger certifies at least that same fraction of volume. Compare the two corresponding corners by integrating the difference of the scaled derivatives on the connecting diagonal. Both halves cannot certify opposite answers because they share a face. Induct on the remaining budget. After either first split the induction gives the same subsequent greedy list on both children, extended through already decided boxes. The two candidate lists either agree as multisets or differ by one final weaker versus stronger move after common splits. The half-volume comparison on the common partition proves optimality. This argument relates directly to earlier results on ordered Boolean tests in [PRIOR_ART](PRIOR_ART.md).

The [two-input computation](examples/risk.rs) independently minimizes unresolved area by Bellman recursion on mixed rectangles. For hindsight, intersect the unresolved intervals from every split of q between the two coordinates, row by row. At dyadic vertices the exact clock cannot tie by RECEIVER. Areas are integer counts on the grid of side $2^q$ because every prefix cut through depth q lies on that grid. The [table](evidence/risk.tsv) goes through q of 18. At that budget the denominator is 68,719,476,736. Hindsight leaves 52,124,256 units unresolved, the best live tree 73,662,464, and the fixed greedy order also 73,662,464. This finite ratio is outside the many-active-coordinate limit.

For the time model, let $a=\log_2(1+\pi^2)$. At $q_*=\sum_{j=1}^{N-1}\lceil aj\rceil$ the maximum first reaches the last age's initial weight. Thereafter $W(q+N)=W(q)/2$ since one cycle halves each coordinate, and $W\asymp N2^{-q/N-a(N-1)/2}$ by the geometric mean. Before crossover, writing $M=2^{-u}$ and summing $[\lceil u-ai\rceil]_+$ gives $q=u^2/(2a)+(a+1)u/(2a)+o(u)$. The rounding contribution is $u/(2a)+o(u)$ by equidistribution. Consequently
$$
 W\sim\frac{2^{(a+1)/2}}{2\ln2}\sqrt{2q/a}\,2^{-\sqrt{2aq}} .
$$
[BUNDLE](BUNDLE.md) obtains a fourth root for the spatial area family. In both models even the unbounded-dimension budget tail is summable. Rare decisions can require every input while the average number of reads stays bounded.

The [finite allocation challenge](examples/foresight.rs) uses separate pseudorandom bits with a fixed seed, actual greedy phases and offsets from $-\min(48,d_i^*)$ through 10. It merges the marginal slopes of lower convex hulls and pays the actual integer price on the last partial segment. It also evaluates a lower dual at the crossing price and checks small cases against full dynamic programming. At 32,768 active coordinates the [ratios of summed costs](evidence/foresight.tsv) span 0.416371 to 0.416378 for ages and 0.418150 to 0.418159 for 32 shells. These are empirical checks of finite allocation with 53 fractional bits, not rigorous probability bounds or direct simulation of exponentially rare switches. The integer proof in §6 is independent of them.

~~~sh
cargo +1.95.0 run --release --locked --offline --example risk
cargo +1.95.0 run --release --locked --offline --example constant
cargo +1.95.0 run --release --locked --offline --example foresight
~~~
