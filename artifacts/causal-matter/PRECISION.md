# The price of a trustworthy seal through uncertain geometry

The [opening model](APERTURE.md) separates mass precision from the exact tick of closure. Here the two predictions depend on the **same** unknown passages. We remove the assumption that arbitrary real heights cost a single probe and show when even one aperture requires unbounded information.

## One public main passage, two attainable fates

Keep the inverse-square auxiliaries of [APERTURE](APERTURE.md). The main height x is now public in $[0.46,0.49]$, its span is 1/2 and its coefficients are $\alpha=1/2,\beta=15/32$. Every auxiliary is shut by tick 4. The main must survive tick 5 and must shut by tick 7. Its raw height at tick t is
$$
 H_t=x-\alpha M_t+(\alpha-\beta)B_t,\qquad \gamma=\alpha-\beta=1/32.
$$
The cut is 6 if $H_6\le0$ and 7 otherwise. A change of B moves this very test.

Set $x=31059/65536$. Fix $x_i=1/8$ for $i\ge2$. Set $x_1=1/16$ in one instance and $3/16$ in the other. This works for **every** finite $N\ge1$. With $G_1\le1/2$ we have $A_1\ge1/6$, so every auxiliary of height at most $1/8$ is closed at tick one. In the low instance only a first-tick extra conductance of at most $1/64+0.65/32$ is possible, by the inverse-square sum. For the high instance retain only an extra $3/64$ at tick one as a lower comparison. Both comparison histories keep the main feedback. Substituting for six ticks gives

| Comparison | B at six | Raw main height at six |
|---|---:|---:|
| Upper bound on low instance | 0.31962977045 | below −0.0000337 |
| Lower bound on high instance | 0.32161291962 | above 0.0000282 |

[Directed bounds](tests/precision.rs) perform the substitution with an extra tube that certainly shuts on the first tick. The contrast comparison is continuous and strictly increasing in B with the first height, by the positive first-tick response and the nonnegative accumulated difference afterward. Hence there is a unique intermediate first height yielding a tie. Nonzero margins of either sign can be arbitrarily small with the same public parameters. Even after the main closes, the sum evolves, the difference decays and the chambers continue releasing and accumulating mineral.

## A one-sided information test

Let $U=\sum_i w_i(x_i^+-x_i^-)$ for the unread height intervals. At the true input put $U^-=\sum_i w_i(x_i-x_i^-)$ and $U^+=U-U^-$. For each of these ordered comparisons the previous proof gives, for every positive tick,
$$
 \ell U\le B_t^+-B_t^-\le C U,\qquad \ell=7/162,\quad C=10.
$$
Use the corresponding one-sided U for comparison to truth. Let m be $|H_6|$. If the cut is at 6 the adverse direction is larger heights, so write $U_a=U^+$. For a cut at 7 use $U_a=U^-$. On every transcript, simultaneous correctness requires
$$
 \ell U\le\epsilon,\qquad \gamma\ell U_a\le m,
$$
with strict inequality for the latter when the true cut is 7. Otherwise the two compatible extreme completions force different continuous reports or the adverse completion reverses the cut. Conversely the same tests with C in place of $\ell$ suffice. They express the cost at the input, without giving the algorithm that input for free. The actual algorithm only tests the extremal histories. The endpoint test is exact with known spans, independent height intervals and exact arithmetic. If only rough outer bounds are attainable, the necessity argument must be redone.

## Two access models

**Full-height reads.** On the subset of true inputs with all $x_i\in[1/16,3/16]$, the adverse share of any wholly unread height is at least 1/4. The public admissible alternatives still cover the full $[0,1/4]$. Put $\eta=\min(\epsilon,m/\gamma)$. Reading the first k heights leaves $U\le(1/k-1/N)/16$ for positive k, and no k reads can leave less than $(1/(k+1)-1/(N+1))/16$. Thus on these instances every correct tree needs $\Omega(\min(N,1/\eta))$ reads for small η. Doubling the prefix and testing the analytic tail uses $O(1+\min(N,1/\eta))$. For $m=0$ every height must be read on that subset. A solver seeing all exact heights may then compare to zero exactly. The assertion concerns query complexity in real arithmetic.

**Digits.** A unit query obtains the next binary digit of $4x_i$. Both names for a dyadic value are allowed. After $b_i$ digits the closed interval of possible heights has length $2^{-b_i}/4$. The two endpoints are feasible by choosing the unread suffixes, so
$$
 U=\frac1{16}\sum_{i=1}^N i^{-2}2^{-b_i}.
$$
Any strategy with B bit queries has $\sum b_i=B$. Require each returned decision to hold on the entire set of compatible expansions, allowing nontermination at exact ties. There is no promise of a positive margin given to the algorithm. For nonzero m define
$$
 K(N,\eta)=\min\{N,1/\eta\}+N[\log_2(1/(N\eta))]_+ .
$$

**Theorem.** A successive approximation algorithm spends $O(1+K(N,\eta))$ bits and certifies all outputs on every input with positive m. For any input on which each remaining expansion suffix after any prefix is between $\mu$ and $1-\mu$ as a fraction of its interval, with fixed $0<\mu\le1/2$, the cost of every universally correct algorithm is $\Omega(K(N,\eta))$ as η decreases. The mass-only lower bound with η replaced by ε holds on all inputs. This general event-margin lower-bound proof uses an adverse share. A specific one-coordinate theorem below removes that assumption. For clarity, optimal here means order of growth, with constants allowed to depend on the physical coefficients and μ.

**Necessity.** Suffix balance makes $U_a\ge\mu U$, hence $U\le\eta/(\mu\ell)$. Write $a=\eta/(\mu\ell)$. At most B indices can have any digits. If $B<N$, the completely untouched tail gives
$$
 16a\ge \frac1{B+1}-\frac1{N+1}.
$$
Also $16a\ge 2^{-B/N}/N$ by bounding every weight below by $1/N^2$ and applying the arithmetic-geometric mean inequality. These give the two stated scales. When $N\eta$ is small but fixed, the untouched-tail estimate provides the order N term even when the logarithmic estimate is vacuous. Without balance use $a=\epsilon/\ell$. All constants are independent of N.

**Construction.** At stage j take $p=2^j$. Read every $1\le i<p$ up to $2(j-\lfloor\log_2 i\rfloor)$ digits, leaving $i\ge p$ unread. Reuse all previously obtained bits. For $p\ge2$ each touched term before the factor 1/16 is at most $1/p^2$. For $p\le N$ the untouched tail is at most $1/(p-1)$, so $U\le3/(16p)$. For $p>N$ use $U\le N/(16p^2)$. The summation over the virgin tail can be replaced by the same upper conductance surrogate as in [APERTURE](APERTURE.md) with this integrated span bound. Its artificial upper height is gone by tick 4 and the contrast proof gives the same error bound. Stop as soon as one cut and diameter at most ε are proved. For $2\le p\le N$ the surrogate replaces the unknown tail in $16U$ by $1/(p-1)-1/N$. Call the resulting enlargement $\widehat U$. It obeys the same bounds above, and for $p>N$ equals U. A stage with $C\widehat U<\eta$ forces success.

For $p\le N$, the digit count is at most $4p$ by summing the lengths of dyadic blocks. For $p>N$ it is $O(N(1+\log(p/N)))$, by summing $\log_2(p/i)$ up to N. Choosing p within a factor two of a sufficiently large constant times $\eta^{-1}$ in the first regime or $\sqrt{N/\eta}$ in the second gives the bound. Near the boundary either estimate gives order N. Refreshing all inspected spans at every stage costs $O(T(1+B))$ real operations including every discarded pass, since each touched site obtains two new digits per stage. Storage is $O(T+\min(N,B))$ reals. This does not bound the bit complexity of exact arithmetic on all accumulated coefficients.

**Non-vacuity and impossibility.** Heights with $4x_i=1/3$ have every suffix in $[1/3,2/3]$. For this fixed balanced input vary the public main height. The universal bounds on its advance give $H_6<0$ at 0.46 and $H_6>0$ at 0.49. Continuity and monotone feedback make $H_6$ strictly increasing in the main height, giving both signs with arbitrarily small margins and balanced worlds even as N varies. At the tie any finite transcript has larger feasible auxiliary heights, so cannot certify an exact cut at 6. Even for the fixed public $31059/65536$ and $N=1$ there is a tie. Choose an expansion of the critical height with an arbitrarily increasable suffix after each finite prefix (trailing zeros if dyadic). There is no exact finite-bit rule on the entire product. The next result rules out even the possibility that the fixed example happens to switch exactly at a dyadic value.

## An irrational seal and the exact leading cost of a single opening

For the **fixed rational** data $N=1,x=31059/65536$, let $y=x_1$ and $y_*$ be the unique switching height. The root is algebraic irrational. On every non-tied input, with either binary name, the optimal number of sequential digit probes satisfies
$$
 b_{\rm opt}=(1+o(1))\log_2(1/\eta)
 \quad\text{as }\eta\downarrow0.
$$
Here optimal means the earliest length of a sound cylinder for that name. One algorithm realizes those lengths simultaneously by checking the two endpoint histories after each digit. The leading coefficient does not require statistical assumptions about the unseen digits.

**Algebraic proof.** The auxiliary is closed by tick two even at maximum height. Indeed $Z_2=(15M_2+11E_2)/32>0.252$ from $E_2\ge(7/32)(4/9+(4/9)^2)$. The main survives through the start of tick 6. Define $r=5/4+x+y/2$, $c_t=5/4+x-31M_t/64$, $\tau=64x-31M_6$. Here $M_t=13/8-(5/8)(4/5)^t-(8/9)^t$. Test rational $r=u/w$ in lowest terms. At tick one represent $(E_1,d_1/4)$ by $(A/h,B/h)$ with $(A,B,h)=(7w/32,7w/32,u)$. The symbols A and B here are temporary polynomial numerators. For $t=1,\ldots,5$ put
$$
 v=c_t h-A/64,\qquad (A,B,h)\gets(Av+Bh,Bh,hv).
$$
Only if the auxiliary remains open after tick one, replace that first update by
$$
 v=u h-w(46M_1 h+12A)/64,\qquad (A,B,h)\gets(Av+Bwh,Bwh,hv).
$$
These equations follow by clearing the denominators of the exact contrast recursion. At the tie $A-\tau h=0$. All fixed coefficient denominators are units modulo 19. The polynomial updates are homogeneous within each branch. The pair $(u,w)$ reduces, up to a common nonzero scale, to one of $(0,1),\dots,(18,1),(1,0)$. Modulo 19, the five c values are $(11,7,2,4,16)$ and $\tau=6$. Evaluating the final polynomial on those twenty pairs gives

~~~text
closed   10 16 13 14  3 13 13 12 12  7  1 14  6 15 12  6  6  6  9 13
open     13  8  5  5  2  9 11 18  1 11  3  2  8  8 15  6  6  8 16 15
~~~

[Executable integer check](tests/precision.rs). Neither polynomial is identically zero, and neither has a rational root. The actual branch has the real root given by continuity. For a basic effective rate take its polynomial in y, clear denominators to get integer P of degree $D\le48$. At any dyadic endpoint $e=k/2^{b+2}$ strictly between or at the input side of $y_*$ we have $2^{-D(b+2)}\le |P(e)|\le\sup |P'|\,|e-y_*|$, where the supremum is on the height range.

**Leading coefficient.** A sound cylinder needs an endpoint e between the true height and the critical height. The first-tick modulus gives $m\ge\gamma\ell |y-y_*|/4$. Thus $|e-y_*|\le4m/(\gamma\ell)$. For any fixed $\xi>0$, [Ridout's theorem](https://doi.org/10.1112/S0025579300001182) in its [finite-prime form](https://cs.uwaterloo.ca/journals/JIS/VOL16/Adamczewski/adam6.pdf#page=12) with prime set $\{2\}$ implies that all but finitely many reduced dyadics $a/q$ satisfy $|a/q-y_*|\ge q^{-1-\xi}$. Indeed the product of the 2-adic factors is $1/q$ when q is a positive power of two. As m tends to zero no fixed finite set of endpoints suffices. Since $q\le2^{b+2}$ this gives $b\ge\log_2(1/m)/(1+\xi)-O_\xi(1)$. Independently the mass lower bound gives $b\ge\log_2(1/\epsilon)-O(1)$. Conversely $U=2^{-b}/16$, so taking $b=\log_2(1/\eta)+O(1)$ suffices. Letting $\xi$ decrease proves the stated asymptotic. The onset of the asymptotic lower bound is ineffective, and its leading coefficient is explicit, while the polynomial-degree bound above is elementary and effective. Thus even deleting all exact ties leaves unbounded **worst-case** digit complexity for this single public specimen family.

## Execution

The [binary reader](src/aperture.rs) permits explicit resource ceilings and returns the final unresolved certificate on refusal. Its 26-stage cap keeps all binary midpoint constructions exact in binary64. Solving the balances still uses outward intervals. The proof of convergence at arbitrary precision concerns the mathematical algorithm. [Measured digits](evidence/precision.tsv) use the binary expansions of the two different witness populations specified above, terminating in zeros. With $2^{40}$ possible auxiliaries at full width $10^{-6}$ both cuts were certified after 131038 digits on 32767 sites. At positive but very small margins the seal can dominate even a loose width requirement. A one-coordinate test explicitly retains both cut ticks after 28 selected digits. Regenerate the table with cargo +1.95.0 run --release --locked --offline --example precision.

## Independent forward enumeration

The CUDA program advances the two original reservoir equations by a 2 by 2 inverse, summing passage areas in reverse index order. It checks at tick 4 that the auxiliary population is closed, tracks inventory drift through tick 16 and records both cut counts and every prefix's 16 mass minima and maxima. The Rust replay uses sum and difference equations, exact-order endpoint bounds and recursive subdivision of ambiguous prefixes. It never calls the C++ forward integrator. The two devices running the same forward code are a portability check. The Rust calculation is the independent algorithm.

Both populations have the public critical main and 30 binary heights. A uses coefficients 3/4+i/128 and i/128 with heights 1/16 or 3/16. B uses the original periodic coefficients with heights 1/32 or 7/32. For each fixed pattern of the first ten bits, the other twenty bits are exhausted. The prefix ID stores the first bit in its least significant position.

| Population | Cut 6 | Cut 7 | Mixed prefixes out of 1024 | Rust interval nodes | Minimum observed absolute raw H6 |
|---|---:|---:|---:|---:|---:|
| A | 393513546 | 680228278 | 65 | 4944178 | 1.18239e−13 |
| B | 515939004 | 557802820 | 43 | 3535078 | 8.04912e−13 |

All 2048 integer histograms matched. Maximum mass deviation from the appropriate Rust corner midpoint was 4.45e−16 or less and observed drift was below 1.78e−15. The number of nodes counts root prefixes and descendants across the whole population. This prices enumeration of a distribution. A single specimen's observation cost is a separate quantity.

An approved Colab Tesla T4 with CUDA 13.0.88 ran A and B in 53.384 s and 56.712 s of kernel time. Device output buffer size was 18874368 bytes. The 10-thread local CPU build ran both in 61.70 s combined. The independent Rust replay ran both in 5.84 s on the audit machine. Compilation, Colab allocation and network transfer are excluded. Hardware and clock timings vary. The slower T4 still supplied an independent floating-point environment. The small and large GPU outputs matched the CPU outputs byte for byte.

Run from this directory, using either native CPU or CUDA for the first executable.

~~~sh
mkdir -p out
c++ -x c++ -std=c++17 -O3 -ffp-contract=off scripts/openings.cu -o out/openings
# CUDA alternative
# nvcc -O3 -arch=native --fmad=false scripts/openings.cu -o out/openings
out/openings 16 7 >out/openings16.tsv
out/openings 30 10 >out/openings30.tsv
cmp out/openings16.tsv evidence/openings16.tsv
cmp out/openings30.tsv evidence/openings30.tsv
cargo +1.95.0 run --release --offline --locked --example openings -- 16 7 evidence/openings16.tsv
cargo +1.95.0 run --release --offline --locked --example openings -- 30 10 evidence/openings30.tsv
~~~

The two archived tables are sufficient for the Rust checks without a remote runtime. These are two billion histories of a small **reservoir model** with continuous-space passage conductances. The finite-volume worlds in [MASKS](MASKS.md) are a different, much more expensive experiment.
