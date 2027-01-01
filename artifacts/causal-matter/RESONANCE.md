# One change to the aperture experiment destroys the single ratio

Revision 1. The 0.416105938607… ratio in [RISK](RISK.md) uses the way physical sensitivities sit between successive powers of two. Change the area reduction between shells from twentyfold to thirty-twofold. Keep the physical rules, distribution and zero-error binary queries. **Two sequences of budgets now give different limits, approximately 0.425246 and 0.400328.** This falsifies the extrapolation across arbitrary shell spacings. The equidistribution condition in the earlier theorem explicitly excludes the changed model.

## A reusable one-sided price

For independent uniform numbers, a reader can spend consecutive binary digits on any of them. Let D tend to infinity and let m grow without any prescribed relation to D. Give a person who knows the answers in advance $\lfloor m(D+c)\rfloor$ digits. Minimize the sum of the upward distances to the chosen upper endpoints, divide by m and multiply by $2^D$. The minimum converges in probability to
$$
 h(c)=\sup_{p>0}\{f(p)-pc\},\qquad
 f(p)=\mathbb E\min_{j\in\mathbb Z}\{R_j+p j\},\qquad
 R_j=\sum_{l>j}B_l2^{-l}.
$$
The bits are independent fair bits indexed relative to D, with one representing a zero digit of the input. Complementing gives the same result downward. The distance is $R_j/2^D$ at depth $D+j$. Both names of a dyadic number are allowed. The prior gives these points probability zero. Shifting the baseline one place shows $h(c+1)=h(c)/2$. In contrast, any reader choosing queries before seeing their answers leaves typical one-sided room at least
$$
 g(c)=2^{-\lfloor c\rfloor}(1-\{c\}/2)/2
$$
in this normalization whenever $m/4^D\to\infty$. Indeed condition on its prefix box, use the smallest possible sum of widths by equalizing depths, then use bounded-sum concentration on the remaining uniform tails. Reading equal depths attains g. The online claim also follows with no growth restriction by clipping as in RISK, but the displayed rate condition suffices for the application to a common reservoir.

**Why h is attainable.** A price p gives a pointwise lower bound after subtracting p times the budget offset. An optimizer has positive part bounded by $1/p$ and chance $O_p((1+j)2^{-j})$ of offset $-j$ for positive j, since $R_{-j}$ is uniform on $[0,2^j]$. The same tail controls the cost and all moments needed for laws of large numbers. In particular the concave f has left and right derivatives equal to the expected largest and smallest minimizing offsets. This follows first for finite offsets by one-sided differences, then by dominated convergence locally in positive p.

At price 1/8 these means bracket $[0,1/2]$ strictly by the integer check below. Halving the price shifts both by one by reindexing the bits. Hence for $0\le c\le1$ some maximizing price lies in $[1/16,1/8]$, with c between its one-sided derivatives. Mix the smallest and largest minimizers on deterministic fractions of the indices to make the mean offset c. For strict budget slack first do this at $c-\epsilon$, using the same argument on a translated interval. Clip negative choices at a large fixed depth, freezing at offset zero on the clipped cases. By the exponential tail the change in cost and mean can be made smaller than the slack. The ordinary law of large numbers now gives a feasible allocation with high probability. Continuity of the finite convex h permits taking slack to zero. This argument also gives convergence uniformly on fixed compact c intervals by monotonicity and a finite grid.

## Integer check including ties

At price 1/8, relative to offset zero, the gain in eighths from positive offset d is the first d digits of a three-bit word, with the remaining positions filled by zeros, minus d. Beyond three it decreases strictly. At offset $-j$ the gain is $j-8V_j$ where $V_j$ is the uniform integer from the j preceding bits, newest as least significant. The gain at zero is zero. Enumerate forward words and recursively append backward digits, stopping when $8V_j>J$. No descendant through J can then match zero. Record the minimum and maximum maximizing **offset**, including all ties. Subtract the expected best gain from the unconditioned baseline of four eighths. The discarded change in f is at most
$$
 \sum_{j>J}(j/8)(1+j/8)2^{-j}
 =2^{-J}(J^2+4J+6+8(J+2))/64.
$$
For mean offsets use the same sum with $j+3$ in place of $j/8$ in the first factor to allow displacement of any shorter winner.

The [enumeration](examples/resonance.rs) agrees with the direct full search through J of 13. At 56 the cost numerator is 980550635589705176 over $2^{62}$ before subtracting the bound. The sums of smallest and largest maximizing offsets are −20629652680054472 and 296852177779457008 over $2^{59}$ respectively. Thus $h(0)=f(1/8)$ lies between 0.21262302586767 and 0.21262302586769, and
$$
 h(c)=h(0)-c/8,\qquad 0\le c\le1/2 .
$$
[Raw integers through 64](evidence/resonance.tsv) are the evidence. Decimal columns are only for reading.

## Apply to physical passages

Use even side L in [BUNDLE](BUNDLE.md), $N=L^3$, $w_i=32^{-j}$ in shell j. The bound on total width improves, the first shell is unchanged and the root still spans every fiber. The slope estimates, including the limit and uniform continuity, still apply. Use baseline depths $d_i=5(L-j)$, at total budget
$$
 Q=5[L(L+1)/2]^2 .
$$
Each weighted width equals $M=2^{-5L}$. At $Q+\alpha N$ with $\alpha=0,1/2$, balanced widths give total $NM(1-\alpha/2)$. The live lower bound of RISK §4 uses no uniform phase assumption once this sum is known. Specifically the supporting inequality uses the maximum width and applies to either of the balanced depths. The entire mass in any fixed number of first coordinates is negligible. So the optimal live failure probability is asymptotic to $D_{\rm graph}NM(1-\alpha/2)$.

For the hindsight lower and upper proofs use the common normalized budget $\alpha$ about Q. The previous per-coordinate argument works with distinct baseline depths since all but $o(N)$ depths exceed each fixed bound. On a thin strip the joint density for all but the first coordinate stays bounded. The first logarithmically many variables can be frozen for the construction, or lose at most $O(\log^2 N)$ in negative offsets for the lower bound by the short-depth exclusion of RISK §4. Hence the hindsight probability is asymptotic to $2D_{\rm graph}NM h(\alpha)$. The ratios are
$$
 2h(0)=0.425246051735\ldots,\qquad
 \tfrac83(h(0)-1/16)=0.400328068980\ldots .
$$

This separation also tolerates independent choices of fixed public multipliers in $[.99,1.01]$ on all widths except the central one. The margin and slope bounds have slack (one can use the original bounds on total area since only the satellite widths are perturbed). Compare displacements in the unperturbed weights, using the new common derivative and root. Along the late coordinates the normalized slope lies between $.99\kappa-o(1)$ and $1.01\kappa+o(1)$. The whole-leaf lower proof and the explicit allocations then sandwich each of the two probabilities between those factors times its formula with the new graph integral. Thus each ratio changes by at most factors $.99/1.01$ and $1.01/.99$. The resulting intervals are disjoint, and neither contains the old constant. No asymptotic claim about the distribution of the perturbations is needed.

~~~sh
cargo +1.95.0 run --release --locked --offline --example resonance
cargo +1.95.0 test --release --locked --offline --example resonance
~~~
