# A short message can take a long time to earn

Revision 1. The [moving receiver](RECEIVER.md) admits a 92-bit message, including its exact seal tick. On a particular 256-tick input **115,956 binary digits have to be inspected to certify that tick alone**. A reader attains this count. The strongest effect is around a decision boundary. It matters whether the solver can see the completed past, can ask for entire values, or has to ask for each successive digit.

## Two information models and a sharp price

The only requested output here is the exact seal tick of RECEIVER. The horizon N is known. In the first model read any one whole past concentration at cost one. In the second model choose any coordinate and read its next binary digit at cost one. Each prefix denotes its closed interval, with both names of a dyadic point allowed. A transcript must give the right answer for every completion. Refusal is allowed but cannot count as an answer. We use terminating binary names at our examples.

The following holds for a nested sequence of explicit N-control histories, newest first, **each actual control a multiple of 1/128**.

* Every whole value is necessary, even under a public promise of that finite grid.
* When alternatives can be any real numbers in $[0,1]$, let $C_N$ be the fewest digits in a certifying transcript at this history. One observer, given no history-specific advice, has cost $Q_N$ there with
$$
 C_N,Q_N=\frac a2 N(N-1)+N\log_2 N+O(N),\qquad a=\log_2(1+\pi^2)=3.442227529\ldots
$$
* A sharper characterization gives both counts to **additive constant** below. For nine finite examples the two integer bounds coincide exactly. These are instance costs. Exact ties preclude a finite uniform worst-case bound even at one control.

A known seven-bit grid would make the second cost at most $7N$ plus any convention for one. The large numbers below pay to rule out unseen tails, including long strings of zeros. The available 92 bits price subsequent communication with a decoder, after access to a past and exact comparison by the sender. No 115,956-bit storage lower bound is implied.

## The switch has a strictly positive derivative in every past value

Let $S=q_1+q_2+q_3+q_4$, $r=(1+\pi^2)^{-1}$, $r_1=(1+9\pi^2)^{-1}$. With the notation of RECEIVER, for $t\le4$ differentiation gives
$$
 (129+\lambda h_t)dq_t=128h_t\,dy_t+
 \sum_{j<t}\left({\bf1}_{j=t-1}+h_t m_{t-j-1}
                   +(\lambda q_t-R_t)/64\right)dq_j .
$$
This is a triangular smooth dependence before the only ambiguous clip. In fact each coefficient of $dq_j$ is nonnegative. On two and three the predecessor term has room since $R_2<6.65$, $R_3<.89$. For $t=3,j=1$, $h_3m_1>.029>R_3/64$. On four $\lambda q_4>R_4$. After division the diagonal input coefficients are between $125/129.5$ and one. Strict lower entries have absolute value at most $1.5/129+.76/64<.024$ using the bounds on y and q in RECEIVER, including $R_4<.314$. Their column sums are at most .072. The inverse triangular correction to the identity has column sums at most $.072/.928$. In particular
$$
 .88\le\partial_{y_t}S\le1.08,\qquad
 .29r^i\le\partial_{x_i}S\le.54r^i . \tag{1}
$$
For the latter bounds retain $4r(1-r)r^i>.33r^i$ in $m_i$ and use $\sum_{j\ge i}m_j\le\lambda r^i$. They hold on the **entire input cube**. The upper and lower corners thus suffice for this particular clock. Several other clocks in this study do not have that property.

## The witness family

Initially all controls are zero. For $i=0,1,\ldots$ take k to be the smallest integer for which setting $x_i=k/128$ makes $S\ge64$, keeping previous assignments and all older controls zero. Commit $x_i=(k-2)/128$. For the first coordinate the empty gap exceeds .35 and $k\le112$ since $(112/128)m_0>.373$. By (1) the remaining gap after each assignment satisfies
$$
 .29 r^i/128 \le 64-S \le 1.08 r^i/128 .
$$
Indeed the crossing is between grid positions $k-1$ and k. At the next age the gap exceeds one step's maximum change and the crossing occurs by $\lceil1.08/(.29r)\rceil\le42$. The construction continues indefinitely. Prefixes in this construction are finite histories extended further **into the past**.

For the first N assignments write $g_N=64-S$ and $b_N=g_N/r^{N-1}$. Raising any one input to one flips the clock from five to four. Even the newest value has at least $18/128$ headroom, and (1) gives an increase exceeding $g_N$. An unread value therefore defeats any purported sound whole-word answer. For N greater than 18 the oldest flip leaves the open-end code identical. Thus numerical return accuracy makes a poor substitute for an exact event.

## Pricing the acquisition

Write $w_i=2^{-d_i}$ for widths after $d_i$ digits. At a witnessed coordinate there is at least $w_i/128$ room to its upper endpoint. For $d_i\ge7$ there is the full width. By (1) a necessary condition for the entire box to remain late is
$$
 W=\sum_{i<N} r^i w_i\le (1.08/.29)r^{N-1}.
$$
Arithmetic-geometric means give the stated leading lower bound. Conversely read in order of largest current $r^i w_i$, checking both corners. The rule minimizes W at every budget by taking successive largest savings, each half the previous one at that coordinate. It succeeds once $.54W<g_N$. For example equalizing to $r^{N-1}/(256N)$ suffices. All corners have algebraic coordinates and admit terminating comparisons by RECEIVER. A tie at the input itself may require infinitely many digits.

**Additive constant refinement.** Define
$$
 c_N=4r(1-r)\sum_{t=1}^4r^{t-1}\partial_{y_t}S(x),
 \qquad D_N(B)=\min\left\{\sum d_i:W\le B,\ d_i\in\mathbb Z_{\ge0}\right\}.
$$
Then
$$
 C_N,\ Q_N=D_N(g_N/c_N)+O(1).
$$
No one needs to know $c_N$ or $g_N$ to run the greedy observer. Here is why the precision of this statement exceeds that of a uniform derivative bound.

Every digit depth except possibly the oldest must reach seven, since even $1/128$ of upward room at age $N-2$ would flip the clock. Grant the last up to seven extra reads. At the resulting box the upper displacement is w. Taylor expansion in the four y variables has remainder $O(W^2)$ by compactness, with uniform constants independent of N. Separate the slowest mode in the linear part. Its contribution is exactly $c_N W$. The remaining contribution is nonnegative and at most $C\sum r_1^i w_i$ by the other modes. Thus necessity implies $c_N W\le g_N+O(g_N^2)$.

At the greedy crossing of $g_N/c_N$ every term is within a factor two of the largest one for large N. Indeed the largest unhalved weight cannot survive at this small a target, and the most recent halving of each weight left at least half the current maximum. Then $\sum r_1^i w_i=O(W/N)$ by a geometric sum. Each further greedy read there saves at least $W/(2N)$. A bounded number pays both for the other modes and the Taylor error, since $Ng_N\to0$. The same savings absorb the $O(g_N^2)$ allowance on the necessary side. This proves the additive claim.

**The term of order N.** In fact
$$
 C_N,\ Q_N=\tfrac a2N(N-1)+N\log_2 N+
 N\left(\log_2(c_N/b_N)+\tfrac12-\log_2(2\ln2)\right)+o(N).
$$
At the greedy crossing depths are $\lceil u-ai\rceil$ for a common level u up to at most one tied coordinate. Since $\pi$ is transcendental, a is irrational. Fractional parts of $ai$ are equidistributed. The error is uniform over shifts u, by approximating every interval by a fixed finite partition and then refining the partition. Hence mean rounding excess tends to $1/2$ and mean two to the negative excess tends to $1/(2\ln 2)$. Overshoot is relatively $O(1/N)$. Substitute $W=N2^{-u}(1/(2\ln2)+o(1))$ and sum the depths. The coefficient uses the actual normalized gap. No convergence of $b_N$ is assumed.

## Finite certificates with no asymptotic remainder

The [Rust implementation](src/network/exchange/residence/codec/receiver/exact.rs) uses a stronger, location-specific relaxation. It produces an explicit lower price and tests a proposed allocation in the original nonlinear equations. The test only claims an optimum when **both succeed at the same integer**.

1. At the proposed seven-bit anchor compute an upper bound G on the gap using outward dyadic arithmetic with p fractional bits. Any successful upward endpoint has $0\le\Delta y_t\le G/.88$ on the entire segment by (1). Evaluate the differentiated equations over this box. The actual segment is physical, so intersecting the lower triangular coefficients with the nonnegative half-line is valid. Obtain lower weights $z_i/2^p\le\partial_{x_i}S$ along every such segment.
2. For each coordinate except the oldest verify $\lfloor z_i/128\rfloor>2^p G$. Thus each requires at least seven digits. Given depth d from seven on, charge $\lfloor z_i 2^{-d}\rfloor$ toward the remaining gap in units $2^{-p}$. The sum must fit $2^p G$. Each extra digit saves the ceiling of half the current integer charge. These savings are nonincreasing. Taking the largest charge first solves this relaxation exactly.
3. Enumerate oldest depths from p down to zero. Beyond p the integer charge is already zero. Below seven, for anchor word v use the exact room $(s-(v\bmod s))/128$ where $s=128/2^d$ and floor its cost. The remaining budget only decreases as that digit count falls. Reuse the heap for every such budget. The minimum total is a lower bound against **every** adaptive strategy on this input.
4. The charged reader sees seven digits of each value except the oldest. After each oldest digit, including depth zero, it tries a provisional seven-bit anchor just below that prefix's upper endpoint. It has no promise about subsequent digits. If the plan needs more oldest digits it continues the pilot to at most seven. It then buys the remaining planned digits. Only outward evaluation at the actual prefix corners can decide the clock. Other inputs can return unresolved and continue with the greedy rule. In the table the test also verifies that the provisional anchor used for the lower proof equals the witness, independently of the upper certificate.

| N | Simpler scheduled reader | Necessary digits | Digits read | Deepest prefix | Oldest depth |
|---:|---:|---:|---:|---:|---:|
| 1 | 8 | 7 | 7 | 7 | 7 |
| 2 | 22 | 16 | 16 | 13 | 3 |
| 4 | 62 | 56 | 56 | 19 | 10 |
| 8 | 188 | 176 | 176 | 34 | 11 |
| 16 | 613 | 574 | 574 | 62 | 10 |
| 32 | 2,142 | 2,066 | 2,066 | 118 | 11 |
| 64 | 7,881 | 7,751 | 7,751 | 230 | 14 |
| 128 | 30,022 | 29,652 | 29,652 | 451 | 14 |
| 256 | 116,825 | 115,956 | 115,956 | 892 | 14 |

The historical schedule uses $3.45$ in place of a and extra fixed slack. It is a finite comparison. The asymptotic greedy result uses the actual a. [Raw evidence](evidence/oldest.tsv) includes full allocations, input words in hexadecimal, flips, arithmetic precision and timings. The code limits these experiments to 512 controls. The proof has no such limit. For N of one and two, literal counterexamples at every shorter frontier allocation independently verify necessity. Separate tests compare the integer relaxation with exhaustive small searches on 1,920 combinations.

~~~sh
cargo +1.95.0 run --release --locked --offline --example oldest
cargo +1.95.0 test --release --locked --offline --lib codec
~~~
