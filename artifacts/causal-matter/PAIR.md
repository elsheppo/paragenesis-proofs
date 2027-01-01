# A stable outcome can have an unstable cost of proof

Revision 1. This pair uses the actual capture process of [BRANCHING](BRANCHING.md), with no uncertain common supply. There are two different notions of proximity. The entire final vector of surviving routes agrees with high probability under identical private inputs. A short proof must also cover every unobserved completion, even one extremely unlikely corner. **Changing the concentration split by a vanishing amount changes which corners can be ignored.** The cost of covering them can move by many standard deviations.

[The stronger storage test](POPULATION.md) spreads the entrance heights over an interval, derives the reservoir correction inside the critical window and allows exponentially small changes at identical initial concentrations.

## 1. The two rocks

Put $\rho=2-\sqrt3$, $r=2\sqrt3$ and $d_*=\rho(3+2/r)/32$. Let
$$
 y_*=\frac1{64d_*}=0.521622224\ldots,\qquad
 y_\pm=y_*\pm2/k .
$$
At A use the indicated Y loading and at B its complement. All other public parameters and every private input agree. The initial concentration difference at either terminal between the two rocks is $1/(2k)$. The terminal volumes stay fixed across the pair. This transfers $m/2$ units of dissolved mass, a fraction $1/(4k)$ of the two terminals’ initial $2mk$. Total inventory is unchanged. Equivalently scale all conductances, volumes, native masses and effective deposition areas by $1/(mk)$. The growth equations, threshold heights and label mass fractions are identical, the total fluid volume is three and the absolute transfer is $1/(2k)$. The unscaled and normalized versions describe the same information problem. Write $p_*=p_k(0)$ at $y_*$ and choose m nearest to $\lambda/p_*$ for fixed $\lambda>0$. Define
$$
 \mu=m2^{-k},\qquad R=m(7/16)^k,\qquad
 q=\lfloor m+3\mu+(31/16)R\rfloor.
$$

**Theorem.** The probability that even one route differs in its final survival tends to zero. At this common q the three refusal probabilities satisfy

| Loading | $C_q$ | $A_q$ | $F_q$ | $C_q/A_q$ |
|---|---:|---:|---:|---:|
| $y_-$ | $\to e^{-\lambda}$ | $\to e^{-\lambda/2}$ | $\to1$ | $\to e^{-\lambda/2}$ |
| $y_+$ | $\to0$ | $\to e^{-\lambda/2}$ | $\to1$ | $\to0$ |

For $\lambda=1$ almost the entire 36.79% of rocks with no surviving route crosses the hindsight budget. Under the common input coupling the probability of a different hindsight refusal indicator tends to $e^{-\lambda}$, since the plus refusal probability tends to zero. The relative change in cost is small. Resolving it matters for a fixed deadline. The result does not assert that expected observation costs differ by a large factor.

More precisely let $\Phi$ be the standard normal distribution function. At
$$
 q_z=\lfloor m+3\mu+cR+3z\sqrt{\mu}\rfloor
$$
the hindsight refusal probability tends to $e^{-\lambda}\Phi(-z)$ with the correct c. The coefficients are $107/56$ for plus, $110/56$ for minus, and $102/56$ for the standard hot control $y=1$ when m is balanced using its own pressure. The matched budget uses the midpoint of the first two coefficients.

The live and fixed columns follow from [SEARCH](SEARCH.md). Below is an independent proof of the hindsight column, including finite bounds for the distinction from live observation.

## 2. A common reference event

For the pair let $T_i^*$ be the reference thresholds at $y_*$. For the separate hot control reset the reference thresholds, pressure and event E to $y=1$. In that case the loading perturbation term in the following bound can be omitted. Use the common half-width
$$
 b_i=e_i+\frac2k |d_i-d'_i|+2^{1-k},\qquad
 \sum_i b_i\le \frac{21}{64k}+k2^{1-k}.
$$
The last term covers reading X and Y to k digits in a fallback, since $1+s<2$. The rest follows from (1) of BRANCHING. On each row compare $X_i<T_i^*\pm b_i$ simultaneously for all i. Unless the two comparisons differ in success of the entire row, both dynamics agree with the reference on survival. A k-digit fallback on that row can certify the sign in both models. Indeed each adverse endpoint costs at most $(1+s)2^{-k}$ beyond the true sample. This applies also to cells closed at tick one, by the intact-row argument.

Write $u=\sum_i b_i/\ell$ with $\ell=21/64$. By bounding the ratios of the conditional products above by $\exp(u)$ and below by $1-u$, the probability of any ambiguous row is at most
$$
 m p_*\big(\exp(u)-1+u\big)=O(1/k). \tag{4}
$$
In particular all final survival bits agree with high probability. This leaves room for many differences in intermediate chemistry. The reference event E that **no** row survives has probability $(1-p_*)^m\to e^{-\lambda}$.

For later scales,
$$
 0.8(3/8)^k < p_* \le [(3/8)e^{1/128}]^k < 0.378^k. \tag{5}
$$
For the lower bound the product of the unconditional means is a lower bound by (3) of BRANCHING. Their summed absolute departure from $3/8$ is at most $1/16$, with lower floor $\ell$. Use the log mean-value bound. For the upper bound use the tangent to log at $3/8$. The means sum to exactly $3k/8$ since the end loadings are complementary. Each independent centered input in the resulting exponential has coefficient of magnitude at most $s/(3/8)=1/4$. The bounded-variable exponential moment bound gives the stated exponent. Both arguments work also for the hot control. Consequently
$$
 \mu\to\infty,\qquad
 R=o(\mu),\qquad
 \frac{R^2}{\mu}\to\infty,\qquad
 m\,k^2(27/64)^k=o(\sqrt\mu).
$$
The two strict rate comparisons are $2(7/16)^2=0.3828125>0.378$ and $2(27/64)^2<3/8$.

## 3. Which short proofs can rule out one row?

Consider a certificate of a closed rock. Each row must be excluded. If one row can survive at its low X,Y prefix endpoints regardless of all other rows, no combined certificate can prove closure. Conversely any local test forcing its failure regardless of the other rows can be combined with such tests on every other row. This handles the two directions without assuming physical independence.

For large enough k, including k = 4096, the **complete list through five reads** is as follows, up to redundant reads. Values refer to the actual input, excluding the null set of dyadics. At a queried dyadic corner the literal prefix endpoints decide. Subscript 1 means the first site next to A.

| Available digits in this row | Additional sufficient witness | Loading |
|---|---|---|
| 1 | Any $X_i\ge1/2$ | All |
| 2 or 3 | None | All |
| 4 | Any $X_i\ge7/16$ | All |
| 4 | $X_1\ge3/8$ and $Y_1\ge1/2$ | Hot |
| 5 | $X_1\ge13/32$ | Hot or plus |
| 5 | $X_1\ge3/8$ and $Y_1\ge3/4$ | Plus or minus |

A sixth-digit sufficient test is any $X_i\ge27/64$. Under zero common shift, every initial concentration is at least $15/16$. Every intact row deposits at least $45/64$ through the two solves. Equality closes. This also proves the uniform one- and four-digit tests.

**Exhaustion.** At a favorable corner the no-Y threshold is
$$
 H-y d_i-(1-y)d'_i,\qquad H=27/64.
$$
Reading Y lowers it by $\sum_j (A_0)_{ij}Y_{j,\mathrm{low}}$. Allow $\pm e_i$ for all possible other rows. With fewer than three X digits at a site and no first high X bit its lower endpoint is at most $1/4$. Every such site is safe at that corner. Only one site can have three or more X digits in five reads. Below $7/16$, the only new five-digit X-only corner needing a comparison is $13/32$ (the lower $11/32$ without Y is safe). With Y budget left, $3/8$ is the only remaining contender since $5/16<\ell$.

Here are bounds to verify the small margins. On the half-line $B_{i1}=\rho^i$, so $d_i\le\rho^i(3+2i/r)/32$ by walk domination. At the first site $d_1\to d_*=0.0299546286\ldots$ and $(A_0)_{11}\to\rho(1+1/r)/8=0.0431624327\ldots$. The error in each first-entry limit is less than $10 k2^{-k}$ for $k\ge10$. The missing walks have length at least k and total weight at length n at most $2^{-n}/4$ for B and $(n+1)2^{-n}/16$ for its square. The opposite-end contribution satisfies the same loose bound. Elsewhere the convex combination of d and its reflection is at most 0.009322 away from both first sites. The full-line kernel bounds diagonal entries by 0.048113 and all off-diagonal entries by 0.015683.

* At $13/32$ the required decrease is $1/64$. At the front the perturbation changes the decrease from exactly this limiting value by $\pm2d_*/k$ up to exponentially small terms. The front error is below $0.0192/k$ for $k\ge4096$ from $(2B+B^2)e_1/(32k)$ and the opposite-end tail. Thus the test works only for plus and hot. At the rear of the pair the limiting decrease is $d_*-1/64$, strictly smaller than $1/64$.
* At $3/8$ the required decrease is $3/64$. In the interior even two Y digits give at most $0.009322+\max(0.75\cdot0.048113,(0.048113+0.015683)/2)<0.045407$. At the paired front the two leading Y ones at that site give limiting decrease 0.0479968 or more before the vanishing perturbation. The corresponding rear value is below 0.046702. Two distinct single Y probes give at most $1/64+(0.043163+0.015683)/2$ in the limit at either end. Any one probe alone is weaker. The perturbation and endpoint error together cost below $0.080/k$ there for $k\ge4096$.
* For hot loading, one front Y high bit suffices since $d_*+0.5(0.043162)>0.05153$. Without that bit the best extra decrease there is at most $\max(0.25\cdot0.043163,0.015683)$. At the rear even two Y bits are insufficient.

All other X coordinates can be simultaneously set low. The strict margins therefore prove necessity against **any** arrangement of observations in other rows. [Directed enumeration](examples/branch_window.rs) also checks the types at lengths 512, 768 and 1024, including a direct physical flip with a common five-digit corner. The two-row example puts the other row out of service and sets all unobserved local quantities to zero. It is an adversarial completion.

## 4. The small term that determines the limit

For each row start W at one. Add three if every X is below $1/2$, one if it has no proof through four reads, and one if it has none through five. Equivalently its four possible prices are 1, 4, 5 and 6. Count the last two indicators conditional on every X below $7/16$. Only the first site matters now. Its X lies in 14 equally likely bins of width $1/32$, its Y in four bins of width $1/4$.

| Loading | No proof through 4, of 56 | No proof through 5, of 56 | Sum |
|---|---:|---:|---:|
| Plus | 56 | 51 | 107 |
| Minus | 56 | 54 | 110 |
| Hot | 52 | 50 | 102 |

In plus the last X bin is covered by the five X digits irrespective of Y. One more box is covered by the joint test in the preceding X bin. Counting only the final X bin would miss that joint-only box. [The enumerator](evidence/branch_window.tsv) tries all available digit splits directly.

Let $W_\Sigma$ sum these independent truncated costs. Then
$$
 \mathbb E W_\Sigma=m+3\mu+cR,\qquad
 \operatorname{Var} W_\Sigma\sim9\mu,\qquad
 \operatorname{Var} W_\Sigma\le25\mu.
$$
A negative certificate costs at least $W_\Sigma$. Off the band (4), its cost on E is at most this plus $2k^2$ times the number of rows with all X below $27/64$. Indeed use the short witnesses, the six-bit test, then full local k-digit precision on exceptional rows. The expectation of this last allowance is $o(\sqrt\mu)$ by (5). On the complement of E a positive proof costs at most $2k^2$ outside the band.

The independent bounded summands obey the central limit theorem. Conditional on E, obtain the conditional row law by resampling just the nominally successful rows until they fail. This alters $W_\Sigma$ by $O_P(1)$ since the number replaced is tight. Thus the same normal limit holds given E. Dividing band and fallback error probabilities by $\Pr(E)$ also preserves their vanishing. This proves the claimed transition. Since $R/\sqrt\mu\to\infty$, the two centers separate by a diverging number of standard deviations. Omitting the correction would give the wrong law.

## 5. A finite separation without simulating an astronomical bundle

Take $k=4096,\lambda=1$ with the definitions of section 1. The following intentionally loose bounds suffice.

1. By (5) the rounding of m changes $mp_*$ by far less than $10^{-20}$. The probability of E is between 0.36787 and 0.36789, using $-p/(1-p)\le\log(1-p)\le-p$. Bound (4) is smaller than $2.01/k<0.000491$.
2. The distance of each mean from the unrounded budget is $D=3R/112$. Chebyshev at $D/3$ costs at most
$$
 225\mu/D^2\le450(112/3)^2(0.378/0.3828125)^k<2\cdot10^{-17}.
$$
   The probability that exceptional fallback costs over $D/3$ is at most $224k^2(27/28)^k<8\cdot10^{-56}$ by Markov. Here $D/3>1$. Therefore $C_+<0.0005$ and $C_->0.367$ by the preceding proof.
3. A live negative proof needs a one among the first two X digits somewhere in **each** row. Otherwise every X in that row can be chosen at most $1/4$ at its lower endpoint. Any q adaptive fresh bits are independent fair bits before conditioning. For $q<1.01m$ the probability of at least m ones is below $10^{-20}$ by the bounded-sum inequality. On E outside the band the actual answer is negative, giving $A_\pm>0.367$.
4. For an upper bound on both live risks scan the first $\lfloor0.4m\rfloor$ rows for a high first X bit, using k-digit fallback on rows with none. Refuse on budget overflow. Screen cost is a sum of independent truncated geometric counts, with mean at most $0.8m$ and variance at most $2m$ in total. The probability of exceeding $0.9m$ is at most $200/m$. Expected fallback cost is at most $2k^2m2^{-k}$, so spending over $0.1m$ adds at most $20k^2 2^{-k}$. If any scanned row succeeds nominally and the band is avoided, this policy succeeds. The probability of no such row is below 0.67033. Thus $A_\pm<0.672$.

The resulting ratio bounds follow by division. The finite statement concerns the optimal trees defined in BRANCHING. The finite proof requires neither constructing $m$ rows nor a Gaussian approximation at this k. [Rust checks](examples/branch_window.rs) recompute the two small error bounds. They supplement the inequalities and do not formally verify the proof.
