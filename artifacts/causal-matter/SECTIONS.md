# A finite seed for whole intersecting sections

A cut can return millions of measurements. Counting every cut as a single point leads to a false entropy claim. We use a different seed when an observer is allowed B **whole** cuts. The rock physics, sites, directions, reservoir ledger, inverse law and the meaning of a pixel stay the same. The two seed formats are different distributions over implementations. Hold the format and declared budget fixed on replay.

## Observation contract

In the [spatial hierarchy](CREATOR.md), allow up to B adaptively chosen operations in any mix.

* A point with the entire ordered history of its enclosing throats, or an outlet chosen by its rank at any tick.
* An axis-aligned box, an integer half-space, or the slab $l\le n\cdot x\le u$ for **any** signed integer normal with a full histogram and inventory history. The normal has signed 64-bit entries. The extrema and bounds use signed 128-bit integers. Counts refer to lattice sites. The merge event belongs to the lower central site of its block.
* All individual microscopic histories on the integer plane $n\cdot x=v$, streamed in tree order. At least one normal component in the actual spatial axes must be nonzero. In two dimensions this is a line read. Multiple parallel planes exposing individual lineages consume multiple requests.

Public global ledger reads, local processing, replaying the same answer and rewinding those histories are free. Aggregate thick sections do not emit individual histories. The plane callback can inspect each pixel. If it launches a different read that also consumes its own budget. Neither statistical model exposes the seed, diagnostics or costs. A user can make more queries. Physical equality on overlaps and conservation remain exact with no statistical claim beyond the declared budget.

## The surface theorem

Let $D\in\{2,3\}$, $d=\log_2 m$, and let $u$ count unary pulses. A finite seed suffices for the above contract with **area** dependence in its size and linear dependence in B, up to factors polynomial in $d,u,\log(1/\varepsilon)$ and the post-chemistry horizon. Each node evaluation takes $O(D^2B)$ field operations per random word in the simple implementation, independent of the area of the cross section. A point reads at most d internal nodes. A single complete cut reads $O_D(m^{1-1/D})$ internal nodes, plus the reporting cost. No dictionary of previous visits is needed.

### Proof of independence on the actual sets of reads

At depth j the boxes form a rectangular array with side lengths $a_i$ in bins and strides $w_i$ in leaf coordinates. Only **split** boxes require local randomness. Denote projection dropping coordinate i by $\pi_i$. For every subset T of the union of the split addresses of B operations at this depth there exist $c_i\ge0$ such that
$$
 |T|\le\sum_i c_i|\pi_i T|,\qquad \sum_i c_i\le 2DB.
$$
For a box, charge a partial node to a crossing face. Along a given axis line each of the two faces in that direction costs at most one bin. For a slab choose an axis i maximizing $|n_i|w_i$. The variation of the dot product inside one bin is $\sum_j |n_j|(w_j-1)<D|n_i|w_i$ and successive bins along that line shift both extrema by $|n_i|w_i$ in absolute value. Each threshold therefore meets at most D bins per projected line. A constant aggregate normal stops at the root. A detailed plane can also require descent in fully covered bins, but every visited bin then meets the same threshold. Point and rank queries have at most one address per depth. Adding these charges proves the inequality **for every subset**, a property needed below.

Set $k=2DB$. For each depth, local trial column, word, direction and projected line draw independently k coefficients in a field larger than all side lengths. At an address x return the sum over directions i of the polynomial for line $\pi_i x$ evaluated at $x_i$. In small arrays the code uses an independent word per bin whenever cheaper.

Suppose the linear map to observed values lacked full row rank. Take the nonempty support T of a row dependence. Each occupied line must contain at least $k+1$ supported addresses. Otherwise the k columns of that line include a Vandermonde matrix that forces the corresponding coefficients to zero. Then $|\pi_i T|\le |T|/(k+1)$ for every i. The displayed inequality gives $|T|\le k|T|/(k+1)$, impossible. The returned words are jointly uniform. Conditional on a realized internal transcript, all previously chosen addresses and the next one are fixed. The same rank argument applies to each new evaluation. It therefore covers adaptive shapes, survivor searches, overlapping requests and column counts chosen during rejection sampling. Repeated evaluations use the same value. This proof is about independent random **inputs** to deterministic conditional splits. Physical neighbors still share their parent and the full ledger.

At depth j write $n=2^j$, $b_j=\max_i n/a_i$, $E_j=\min(n,k\sum_i n/a_i)$, $M_j=\min(n,k b_j)$. These bound coefficient count and visited nodes per column respectively. Balanced cycling of axes gives $b_j=O_D(2^{j(1-1/D)})$. Their sums over depth are at most $O_D(Bm^{1-1/D})$. The classical ingredients include projection bounds, polynomial interpolation and erasure recovery on a grid. See the [prior-art comparison](PRIOR_ART.md).

### A converse even for a known law

Take a cubic $s^D$ world and the original fair initial hydration. Ask for B disjoint axis slices, for $B\le s$. Their initial extra-packet bits are uniformly distributed on $q=Bs^{D-1}$ bits. An order-independent implementation determined by a private seed of at most r fixed bits has support of size at most $2^r$. Its transcript TV is therefore at least $1-2^{r-q}$. Consequently
$$
 r\ge \min(B,s)s^{D-1}+\log_2(1-\varepsilon).
$$
This gives matching area and observer dependence up to logarithmic factors for a bounded horizon. It also proves linear seed cost when B reaches one side length, or one face already contains a constant fraction of all sites in a thin rectangular world. With fresh random data arriving during the queries, charge those bits as well. The converse concerns the full physical pixels. It does not lower-bound the price of a scalar sum. A short key expanded by a deterministic function lacks this guarantee against unrestricted statistical observers.

## Finite arithmetic and the saved rank

[Sections](src/create/sections.rs) assigns separate columns at each depth. Let $h=d-j$ and $N=2^h$ be the number of leaves under a split. With $c(s,z)=\min(s-1,z)$, the maximum number of random urns here is
$$
 F_j=u\,c(N,6)+\sum_{i=1}^{h-1} c(2^i,30).
$$
For each table the last event of an output color is forced. The top ordered pair is already fixed. A table of s slots has at most $2^s$ left/right assignments and at most $(s+1)^z$ urn outcomes for z nontrivial colors after removing forced ones. Thus the number of complete split outcomes, counting intermediate choices, is at most $2^{H_j}$ where
$$
 H_j=u\min(N,6(h+1))+\sum_{i=1}^{h-1}\min(2^i,30(i+1)).
$$
All bounds are conditional on the incoming region. Use the [packed proposal](CREATOR_COINS.md) with $F_j$ draws and one stream at $N>2^{18}$. For smaller nodes we implemented a bounded inverse CDF with residual randomness. The following argument applies to the rounded kernel with unlimited independent input bits.

1. For an urn of size $n\le N$ start at its mode with integer weight $2^{90}$. Walk both sides by the exact adjacent ratios, rounding down and stopping at zero. Deficits at distance i are at most i units by contraction, including after truncation. Renormalization costs at most $n^2/2^{90}$ in TV by coupling to the surviving mass. There are at most n outcomes for a nontrivial urn. Products are bounded by $2^{126}$ and the sum S by $2^{108}$.
2. Shift S and all cumulative masses right by the same amount until the denominator T lies in $[2^{63},2^{64})$. Each bucket probability changes by less than $2/T$. Keep a uniform rank v in $[0,R)$, starting at $(v,R)=(0,1)$. Append fresh fair bits to v, multiplying R by the corresponding power of two, until $2^{62}\le R<2^{63}$. Select by $\lfloor vT/R\rfloor$. A bucket $[l,r)$ has exact inverse interval $[\lceil lR/T\rceil,\lceil rR/T\rceil)$. Subtract its lower end and save the interval length as the new R. The remaining rank is conditionally uniform. Products fit below $2^{127}$. The total TV charge including the weight deficit is at most $n^2/2^{90}+n(2/T+1/R)/2<5\cdot10^{-19}n$.
3. A nontrivial two-token urn uses one independent bit and leaves the rank unchanged. After b input bits, the final R is exactly $2^b$ times the probability of the realized rounded decision sequence. This follows by multiplying the conditional bucket fractions and includes the two-token case. Since $R<2^{63}$, the total probability that b exceeds $H_j+172$ is bounded by $2^{H_j}2^{63-H_j-172}=2^{-109}$. Use $C_j=\lceil(H_j+172)/180\rceil$ columns of three 60-bit chunks. With two leaves and one unary pulse only one bit can be needed. That case stores a single field word.

For larger N set $C_j$ to the cap in [§4](CREATOR_COINS.md#4-packed-refinement). Let $l_j$ be the word count per column (one or three), $c_0$ the packed birth cap and $N_0$ the formation draw bound. The exact private seed byte count is $8W$ and a conservative whole-transcript error is
$$
\begin{aligned}
 W&=3c_0+\sum_j E_j l_j C_j,\qquad V=3c_0+\sum_j M_j l_j C_j,\\
 \varepsilon_{\rm sec}
 &\le 4.34\cdot10^{-19}(W+V)+(m+1)\,2\cdot10^{-32}\\
 &\quad+4.01\cdot10^{-15}(N_0+\sum_j M_jF_j)
 +5\cdot10^{-19}\sum_{j:N\le 2^{18}} M_j F_j N.
\end{aligned}
$$
W charges the reduction of seed bytes modulo the prime. V charges extraction of fresh bits after the rank argument. The cap union covers formation and every possible internal node. Actual observations have fewer calls than the bound. The asymptotic construction can use the general proposal at every depth with precision increasing logarithmically. The finite small-node optimization improves space at the cost of longer individual CDF walks.

## What actually ran

[Small and medium runs](evidence/creator_slice.tsv) matched fully materialized **test** coefficients through $2^{21}$. In the [largest run](evidence/creator_slice_huge.tsv) the signed slab $d-1\le 3x-2y+z\le d+1$ centered at the lower middle site selected 67,108,864 sites from $2^{40}$, with 174,296,604 splits. It returned a histogram across the full history, requiring about 45.5 seconds on one local multicore run. The signed inflow at tick 9 was −4,418,505 packets. Unbalanced sums would result from ignoring relocation across the cut.

The large run uses a **64-bit repeatable test key**. The full seed would take 154,065,104,760 bytes for one arbitrary request or 597,506,117,496 bytes for four. Those are calculated capacities. The large runs did not allocate them. The corresponding one-cut bound is about $1.38\cdot10^{-4}$ **only with independent input bytes**. The [smaller comparison](evidence/creator_plane_test.tsv) attacks actual streamed plane pixels and adaptively intersecting lines against direct labeled simulation. [Validation](VALIDATION.md) gives the checks.
