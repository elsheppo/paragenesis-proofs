# Finite randomness, finite arithmetic and a bounded investigator

A reproducible 64-bit seed alone cannot support a statistical guarantee for an arbitrarily long adaptive transcript. The [tape](src/create/tape.rs) is a finite array. A user can save it, recreate the world in a different process and visit regions in any order. Tests also use a deliberately weaker repeatable generator for stress experiments. Only independent input bytes receive the theorem below. Random bits remain private. The investigator sees only physical payloads and policy coins. Project out birth_trials, capped, both cost fields, other algorithm diagnostics and memory layout before **any** observer decision. This is a mathematical guarantee on the distribution of answers, with no claim about timing side channels.

## 1. One count draw

The [implementation](src/create/counts.rs) covers binomial counts with a rational parameter and hypergeometric draws. Counts are at most $2^{40}$ and a binomial denominator is at most $2^{60}$. Degenerate distributions take no coins. For either law write f for its mass divided by its modal mass. The chosen modes are $\lfloor(n+1)p\rfloor$ and $\lfloor(K+1)(s+1)/(n+2)\rfloor$ for s draws from n with K marked. The support is clipped as in the code. Adjacent outward ratios $r_i$ on either side of the mode are nonincreasing in $[0,1]$ by direct substitution. A binary search on each side finds the largest supported distance d with $d(1-r_d)\le1$. Take R the larger distance. Unless degenerate, $R\ge1$.

Put $W=2R+1$. Propose a block $g\ge0$ with probability $2^{-g-1}$, a side with probability half, and a uniform offset $j=0,\ldots,W-1$. On the right use distance $gW+j$, on the left distance $gW+j+1$. Reject outside support. Otherwise accept with probability $2^g f$. This is valid because any existing ratio at $R+1$ is at most $1-1/(R+1)$. At distance $gW$ with $g\ge1$, $gW-R\ge g(R+1)$, hence $f\le e^{-g}\le 2^{-g}$. Successful mass per point is $f/(4W)$. For $R\ge1$ the side attaining R including the mode has sum at least $1+\sum_{i=1}^R(1-1/R)^i=R-(R-1)(1-1/R)^R\ge (5R+3)/8$. Acceptance is at least $5/64$.

### Error in the log comparison

The implementation uses no floating-point special functions. The scaled log of an integer is computed with 116 fractional bits. Reduce to $[1,2]$, set $z=(x-1)/(x+1)$, and sum $2\sum_{j=0}^{39} z^{2j+1}/(2j+1)$. The omitted tail is at most $2\cdot3^{-81}/[81(1-1/9)]$, less than one last-place unit. Division and multiplication use two limbs with 58 bits each. Each fixed-point operation truncates toward zero. The z error is at most one unit, its square error below two, and the power error stays below four by induction (contraction at most $1/9$). The absolute error per reduced log, including division, is below 410 units. Reusing the same log of two through at most 61 shifts keeps each full log error below $2^{15}$ units.

Log factorials have a common additive shift $-\log(2\pi)/2$. At $n\ge64$ use
$$
 (n+1/2)\log n-n+1/(12n)-1/(360n^3)+1/(1260n^5)
 -1/(1680n^7)+1/(1188n^9).
$$
The [Stirling remainder bound](https://dlmf.nist.gov/5.11#ii) is $691/(360360n^{11})$ or smaller. The scaled product is formed before rounding to 68 fractional bits, using both pieces of the multiplicand. The integer correction terms telescope through nested integer divisions. The early exit after the scaled inverse power drops below 360 skips only zeros. At smaller n subtract logs back from 64. In units of $2^{-68}$ the large product error is below 140, corrections and remainder below 7 and stepping back through 64 adds less than 65. A generous 256 units covers each factorial. The same scaled product error bound applies to each binomial odds term. Log comparison uses at most eight factorials, two odds products, sixty shifted log-two units and two further logs. Total error is below $2^{-54}$. The largest factorial magnitude fits in 114 signed bits including sign. Products in the search compare at most $2^{20}$ (by the radius proof in §4) times denominators bounded by $2^{100}$ and use unsigned 128-bit arithmetic.

### Random discretization

Each trial consumes three independent uniform words modulo $P=2^{61}-1$. Count trailing zeros of the first, rejecting zero. Compare to an infinite string of fair bits read from the low end. If the first 61 bits are all ones resample the first word uniformly modulo P, and if all are zero reject. These two events together cost at most $2\cdot2^{-61}$ per trial, including the possible loss of supported blocks beyond index 60. In both the reference and implementation reject the second word above or at the largest multiple of $2W$ in range. Conditional on passing this test the side and offset are exactly uniform and the test cancels upon conditioning on success. Before arithmetic error the trial success probability remains above $1/13$ even including the second-word rejection. Compare the log of $(w+1)/P$ on the last word. Its CDF error is at most $1/P$. The capped exponential on nonpositive log probabilities, continued by one above zero, is 1-Lipschitz. The error per trial is therefore below $2^{-54}+1/P+2\cdot2^{-61}$. Coupling trials until the first acceptance bounds the TV of one unlimited draw by **$4\cdot10^{-15}$**, with slack. The finite trial success probability is still at least $1/13$.

These conservative bounds cover all supported parameters. The decimal-vector, whole-support, skew and large-count tests are separate cross-checks.

## 2. Adaptive randomness without a random oracle

Use a binary refinement tree with public heap labels $1,2,3,\ldots<P$. Count **paths**. A point consumes one path, and a multi-cell request consumes all paths used. Formation has an independent array of triples. For refinement, each trial column stores three independent polynomials over the prime field, with B coefficients each for a budget of B paths. A node evaluates at its label. Its children start immediately after the last column **actually consumed** by the node. They use the same starting column and different labels.

Each path uses a column at most once. At a given column at most B distinct labels are therefore evaluated, even across revisits and overlapping paths. Values at up to B distinct points are jointly uniform by Vandermonde interpolation. For an adaptive or variable-length algorithm, expose the full internal transcript one triple at a time. Conditional on each realized prefix and any independent policy coins, fresh evaluations remain uniform. Recomputed ones are identical. This argument also permits choosing a path by descending counts. It never exposes the seed or the unused polynomial coefficients. The seed construction uses the same physical tree for observers exceeding B. Only the statistical guarantee expires.

The code reads exactly eight bytes per coefficient and reduces modulo P. Since $2^{64}=8P+8$, for W total words this costs at most $8W/2^{64}$ in TV by coupling the whole seed. Exact rejection at seed creation would remove that term. Horner evaluation uses a Mersenne fold after each product. The maximal argument is below $P^2$, so one final subtraction suffices.

## 3. Caps and a quantitative budget

For a deterministic bound N on scalar draws in formation or along one path, reserve $32(N+40)$ trials, or zero when $N=0$. Dominate demand by a sum of N independent geometric waiting times with success $1/13$. For a **fixed path**, the probability of running out is bounded by
$$
 \Pr(\mathrm{Bin}(32(N+40),1/13)<N)
 \le\exp\{N\log4-24(N+40)/13\}<e^{-73}.
$$
An adaptive visitor can select a particularly expensive shared prefix. We therefore union bound over **all potential paths** in the tree, including the unvisited ones, in the comparison experiment with independent per-node coins. This adds at most $(m+1)e^{-73}$ for m leaves plus formation. When a cap is reached, the implementation issues feasible modal counts for further draws. Conservation and order invariance still hold. The cap cost may be reduced using bounds specific to the tree.

With $N_0,N_1$ the two draw bounds and W the seed words, the transcript TV is bounded by
$$
 \varepsilon_{\rm num}=8W/2^{64}+(m+1)e^{-73}
                  +4\cdot10^{-15}(N_0+B N_1).
$$
This couples first to exact coefficients, then to independent per-node trial streams for the visited paths, removes caps, then couples the individual finite draws to the ideal conditional splits. Multiple occurrences of the same request use the same underlying randomness. There is no dependence on the size of the investigator's reasoning space.

The constants above are for the implemented machine domain. For arbitrary m and tolerance use field size larger than the number of tree labels and the largest offset range, and enough additional bits to budget each rounding. One may use finite binary extension fields for exact input words. Increasing fixed-point precision by $O(\log m+\log((N_0+B N_1)/\varepsilon))$ bits suffices, using the same series with linearly more terms, Stirling cutover and terms increasing linearly with precision, and sufficiently many low-argument recurrence steps. Alternatively sum log factors by binary splitting with certified log-factorial access as in [Bodini and Durand, Proposition B.1](https://arxiv.org/pdf/2612.02661#page=52). Set the additive cap allowance to $O(\log(m/\varepsilon))$. These are polynomial bit costs in the logarithms. No asymptotic extrapolation of the fixed-width source is required.

## 4. Packed refinement

Pass the result of spec.packed_plan(B) to Tape::read and apply with_packing before World::create. The same inverse and adaptive argument applies to **columns**. Each independent field word gives its low 60 bits, with TV at most $1/P$ per word compared with 60 independent bits. A stream concatenates its columns and discards any unused fragment at the end of a node. Repeated nodes start at exactly the same column.

Use ideal bits for the following cap and arithmetic analysis. Count the first one up to 61 bits, rejecting if absent. This costs at most $2^{-61}$ TV per proposal versus the unlimited geometric. From the adjacent-ratio formulas, one numerator factor drops by $d-1$ from its initial value at most n while all the other factors move against acceptance, on either side. Thus $r_d\le1-(d-1)/n$, so $R(R-1)\le n$. The side and offset use $\lceil\log_2(2W)\rceil+5\le28$ bits. Rejection of the incomplete residue costs less than $1/32$ in success probability fraction and leaves uniform proposals. Read the uniform acceptance variate in groups of three bits up to 60. Compare the endpoints of its current dyadic interval with the threshold in log space. At the final unresolved interval reject. Even for early decisions, disagreement with the exact test requires the uniform variate to be within $2^{-54}+2^{-60}$ of the exact threshold, using the same arithmetic bound. Here there can be 120 log-two multiples from the block and the prefix together. Even $8\cdot256+2\cdot140+120\cdot2+2<2^{14}$ error units suffice. This costs at most twice that distance per trial, with no factor for the number of prefixes. In particular $p_{\rm success}\ge (5/64)(31/32)-2^{-51}>0.075$ and TV per unlimited count is still below $4\cdot10^{-15}$.

Let $K=16N+4608$. The chance of needing over K trials is at most
$\exp\{N/4-0.075(1-e^{-1/4})K\}<e^{-76}$ by the conditional exponential moment bound. Separately cap total bits. For $\lambda=1/8$ the first-one demand has exponential moment at most $e^\lambda/(2-e^\lambda)$. Conditional on all earlier bits including proposal, acceptance demand C has $\Pr(C>3j)\le 2^{-3j}+2^{-52}$ for $0\le j<20$, since an unresolved dyadic interval must contain the threshold up to that rounding width. In fact scaled integer logs increase strictly through $2^{60}$ (adjacent gaps at least 256 units before errors smaller than 2), so at most one prefix can be unresolved. Its exponential moment is at most
$$
 e^{3\lambda}\frac{7/8}{1-e^{3\lambda}/8}+20e^{60\lambda}2^{-52}.
$$
The log of the product of these two bounds is below 0.711. The chance of exceeding $35K$ actual bits in K trials is at most $\exp((0.711-7/8)K)$ by conditioning successively, padding unused trials with zero demand. Reserving $\lceil35K/180\rceil$ columns plus one per stream covers discards. The combined cap probability remains below $e^{-73}$ per fixed path. This analysis caps consumed columns, with K used only to bound the tail.

For birth and descent column caps $c_0,c_1$ add $3(c_0+B c_1)/P$ to the formula in §3 for the extraction error. The argument couples to an independent pool *after* replacing the adaptive polynomial evaluations by independent per-node streams. The API estimates assume the exact advertised tape plan and independent input bytes. Test keys, operating-system pseudorandom streams and timings serve engineering checks. No statistical theorem assumes a deterministic expander creates information.
