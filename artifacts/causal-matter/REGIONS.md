# Which cuts really require more history?

A [small time index](CUTS.md) can tell us the mean mineral fill of any box made of whole tiles. Suppose a cut goes through the middle of a tile. Two questions are different.

* What can we still conclude from the information already stored?
* What would we have to add at formation to make a chosen family of cuts reliable?

The results below apply to a single time. Because the underlying error bound holds simultaneously over all covered times, the observer can choose the time and cut after seeing previous answers.

## Tight interval from the tile information alone

Count every fine cell as one unit of volume, with scaled mineral fill between zero and one. For tile i let \(c_i\) be its cell count, \(z_i\) the nominal sum of fills clipped to \([0,c_i]\), \(x_i\) the unknown true sum and \(q_i=\sum_{\text{tile }i}1/w\). At the requested level let \(A=4\sqrt{N}R_j\). The [disjoint error bound](CUTS.md) gives

\[
 \sum_i (x_i-z_i)^2/q_i\le A^2 .
\]

Clipping cannot increase the discrepancy from a true sum. A query gives the number \(r_i\) of selected cells in each tile, with \(C=\sum r_i>0\). A tilted plane or a connected pore mask can be supplied this way. Finding the counts from the geometry is the query provider's work. No shape regularity is assumed.

**Claim.** For any vector a of nonnegative gaps set

\[
 D(a)=\max_{0\le p_i\le1}\left(\sum_i p_i a_i
                  - A\sqrt{\sum_i q_i p_i^2}\right).
\]

The exact interval of selected mean fills consistent with the displayed bound and the capacity constraints **alone** is

\[
 \left[D((r+z-c)_+)/C,\quad 1-D((r-z)_+)/C\right].
\]

For fixed totals the maximum selected fill is \(\sum_i\min(r_i,x_i)\), achieved by filling selected cells first. Relative to z, improving the upper endpoint can be restricted to increases \(0\le d_i\le a_i=(r_i-z_i)_+\) with \(\sum d_i^2/q_i\le A^2\). The deficit is then \(\sum(a_i-d_i)\). This is bounded below by the dual expression at **any** feasible p, by Cauchy–Schwarz. If the budget covers every gap, choose d=a and p=0. If A=0 choose d=0 and p=1. Otherwise choose λ>0 with

\[
 d_i=\min(a_i,\lambda q_i),\qquad \sum_i d_i^2/q_i=A^2 .
\]

Taking \(p_i=d_i/(\lambda q_i)\) attains equality. This proves the upper endpoint. Apply it to empty capacity for the lower endpoint. Convexity fills the intervening interval. Different queries can have different extremizers. A bounded array attaining the endpoint may violate chemistry or trajectory constraints, which the relaxation has discarded.

The [Rust implementation](examples/active/regions.rs) sorts the positive breakpoints \(a_i/q_i\) and solves for λ on the remaining set by subtracting saturated costs. It evaluates the dual, so a suboptimal multiplier can only widen the real-arithmetic interval. It takes \(O(L\log L)\) work after locating the window, for L=512. As elsewhere, ordinary floating arithmetic is checked experimentally. The tests compare 3,600 dual evaluations with separately bisected primal witnesses. A two-cell tile of total one at zero error still permits a selected cell to be anywhere in [0,1].

## A sharp price for coordinate layers

Suppose an encoder has the exact sums on a b × b × b rectangular partition of an n × n × n cube. There are b nonempty bands on each axis. For the next theorem the input can be **any** field in \([0,1]^{n^3}\). How many more jointly continuous real numbers suffice to recover the means on **every full one-cell layer**, perpendicular to any coordinate axis? The decoder may be arbitrary. There is no other side information.

**Theorem.** For worst-case absolute error strictly below \(1/4\), the minimum is exactly

\[
                       d=3(n-b).
\]

For n>b and even lengths of all bands, the minimax error with \(d-1\) extra continuous real numbers is exactly \(1/4\).

**Construction.** Sum the given tiles to get the total in each band. On every axis, store all but the last layer total within each band, equivalently the within-band cumulative sums at its internal boundaries. This uses precisely d scalars. Two prefix differences recover every full slab, including a single layer. This works for unequal band sizes.

**Lower bound.** Choose three profiles \(a(x),b_1(y),c(z)\), each of sum zero within every band of its own axis. Their joint vector space has dimension d. On its unit sphere in the maximum norm use the family

\[
 F(x,y,z)=\tfrac12+\tfrac14(a+b_1+c-a b_1 c).
\]

The trilinear expression in parentheses is ±2 at all eight corners of the profile cube. By separate affinity it lies in [−2,2] throughout. All tile means are \(1/2\) by factorization of the rectangular sums. The layer means are exactly \(1/2+a(x)/4\), \(1/2+b_1(y)/4\) and \(1/2+c(z)/4\). For d>0 the maximum-norm sphere is antipodally homeomorphic to the Euclidean sphere of dimension d−1. By Borsuk–Ulam any jointly continuous encoder with fewer than d extra real outputs identifies two antipodes. Their layer means differ by \(1/2\) somewhere. The same decoded answer is wrong by at least \(1/4\) for one input. When d=0 the tiles already give the answer.

**Cost of missing one coordinate.** If the bands have even lengths choose fixed ±1 profiles \(v_x,v_y,v_z\) balanced in every band. The vector of all layer means, after subtracting its known band means, belongs to the d-dimensional profile space. Store its projection modulo the line spanned by \(v=(v_x,v_y,v_z)\), using d−1 linear coordinates. Any two fields F and G agreeing on all recorded values have differences in their layer means equal to \(\lambda v\). Averaging over the cube gives

\[
 3|\lambda|=|\operatorname{mean}[(v_x+v_y+v_z)(F-G)]|
 \le \operatorname{mean}|v_x+v_y+v_z|=3/2 .
\]

The feasible layer vectors form a compact interval along that line by convexity. Decode its midpoint. This attains worst error at most \(1/4\), proving the matching upper bound. No efficiency claim for that decoder is required.

### Adaptive measurements

The same sharp threshold \(1/4\) holds for **deterministically selected affine probes**, even when the next probe and the stopping rule depend discontinuously on earlier answers. In fact each individual probe h need only be continuous and satisfy \(h(F)+h(1-F)=2h(1/2)\) on this family. Here \(1/2\) denotes the constant field.

Run the encoder on the constant field and freeze its list of probes through stopping. Suppose this list has length less than d. The list of outputs from these *fixed* probes on the trilinear family is continuous. Borsuk–Ulam gives an antipodal collision. Antipodal fields are complements, so each coincident value must be the baseline answer. All tile sums are already equal. By induction the adaptive encoder follows exactly that branch on both fields, including stopping. This gives the same half-unit separation as before. The upper constructions use fixed linear probes. The proof does not cover unrestricted adaptive nonlinear measurements.

### How many bits are needed for one field?

Consider any deterministic fixed-length binary summary in addition to the exact tile totals. No continuity is needed. Let \(0<\varepsilon<1/4\) and count all bands of all three axes, writing t for a band's length. Then \(\sum(t-1)=d\). The worst-case price for absolute layer error strictly below ε is

\[
                  d\log_2(1/\varepsilon)+O(d)
\]

uniformly in the mesh and partition. For d=0 it is zero. Here are explicit bounds for d>0.

**Packing.** Let Q be the largest odd integer at most \(\lceil1/(4\varepsilon)\rceil\). Choose each profile coordinate from Q equispaced values on [−1,1] while keeping each band sum zero. If Q=1 use just zero. The number of choices in each band is the central coefficient \(C_t\) of \((1+x+\cdots+x^{Q-1})^t\). Use the trilinear construction above on the full profile cube. All fields have the same tile totals. Two distinct codewords differ in some layer mean by at least \(1/[2(Q-1)]>2\varepsilon\) when Q>1. Thus the lower bound is \(\lceil\log_2\prod C_t\rceil\).

The central coefficient is maximal. Starting with one uniform sequence, convolution with the next uniform sequence takes a sliding sum, preserving symmetry and unimodality as seen by comparing the entering and leaving terms. Hence \(C_t\ge Q^t/[t(Q-1)+1]\ge Q^{t-1}/t\). Now \(Q\ge1/(8\varepsilon)\) and \(\sum\log_2 t\le d\). These inequalities already give the leading term within \(4d\) bits.

**Coding.** Take \(q=\lceil1/\varepsilon\rceil\). Scale the means in a band by q, round them all down and increment the largest fractional parts until their sum equals the rounded scaled band total, with fixed tie rules. That total is already known from the tiles. The number of increments is at most the number of positive fractional parts. Thus each scaled error is strictly below one. Only the first t−1 integers in radix q+1 need to be sent. The final integer follows by subtraction. This gives the upper bound with \(d\log_2(q+1)\) bits rounded up.

There is also a useful finite-size alternative. Use \(K=\lfloor1/(2\varepsilon)\rfloor+1\) equal bins on [0,1]. For t≥2 record the bins of the first t−1 means. Their possible sums span length at most \((t-1)/K\), so the known band total places the final mean in an interval that can be covered by t−1 subintervals of length at most \(1/K\). Report its subinterval too. Decoding with midpoints gives strict error below ε. This uses at most \((t-1)K^{t-1}\) words. Storing all t bins is another option. Choose the smallest word count independently per band, multiply counts, then take the ceiling of the base-two logarithm. A singleton needs no bits.

At \(b=8,\varepsilon=0.01\) the [exact integer counts](evidence/layer_bits.tsv) give **321–447 bits at side 32** and **755–1,021 bits at side 64**. The [counter](scripts/check-slabs.py) uses integer polynomial coefficients. These are bounds on additional bits for a single unrestricted scalar field given exact tile totals. They cannot be multiplied by the number of observation times. The [compressed time histories](SLABS.md) exploit correlations and store a different set of outputs.

## Transfer to physical runs

The dimension theorem does **not** say every physical trajectory can produce this family of fields. Its obstruction is to a universal representation of bounded data. A physical law and its known history may enable a much smaller representation. The theorem is per scalar field. Applying the construction to every stored initial state, inverse weight, terminal state and clipped bend gives an upper bound on our archive size. Multiplying the lower bound by the number of such arrays would require a separate independence argument.

Set b=8. The [layer recorder](examples/active/layers.rs) needs 72 extra numbers per scalar table at n=32 and 168 at n=64. While forming the ordinary tile index, it also accumulates three sets of within-band layer prefixes. It keeps the previous endpoint for reuse. Once the time window is located, a slab query takes constant work. For any union of distinct full layers on a single axis the bound is exactly the [same weighted formula](CUTS.md) as for a box, since the layer sums of the inverse weights are available too. For a single layer the weight floor alone gives \(4R_j\sqrt{n/2}\). It could exceed 0.01. The measured radii must be checked.

Each extra scalar table is charged three passes over \(N+24\) locations for its three directions, plus 2d for clearing and prefixing. Also pay \(2L\) units for replacement of the two original zero arrays, \(48n\) for checking all layer weight sums and 256 per window plus one such group for the coverage report. The full tile index is still included. Logical payload grows by \(16d(1+W)\) bytes for W>0 retained windows. If no windows survive, the index has no payload and we still charge initialization and any discarded work. File I/O, hashing, individual queries and the independent dense validation are outside this meter. No time or work saving is inferred from the number of possible queries.

## The test that broke the first index

Test the same eight programs in all five ways. There are 23,803 queryable times across them. The [dense audit](examples/active/regions.rs) chooses one of the regions **after seeing the fine reference at that time**. Pick the cell with greatest mineral fill from every tile. Also ask for all cells except those peaks. The only inputs to the readout are the index and the selected counts. The test deliberately lets the validator know where the actual maxima are.

| Region | Times with radius <0.01 | Times midpoint actually within 0.01 | Largest measured error |
|---|---:|---:|---:|
| Central x layer, one cell thick | 0 | 480 | 0.22487 |
| One side of a diagonal plane | 0 | 23,803 | 0.00124 |
| Central ball of radius 0.3 | 295 | 20,502 | 0.01580 |
| One maximum per tile | 0 | 146 | 0.29218 |
| Everything except those maxima | 23,803 | 23,803 | 0.00388 |

All 119,015 intervals contained the direct measurements within the numerical check allowance of \(10^{-10}\). In 9,518 peak queries the answer was essentially the entire interval [0,1]. The diagonal half shows the danger of interpreting a loose certificate as evidence of poor prediction. The central layer shows the opposite danger. Midpoints were frequently very wrong, and indistinguishable bounded arrays can force large error. These are [deliberate attacks on the index](evidence/regions.tsv), a different measurement contract from the original 76 readings. The region algorithms are a retrospective extension. No blade orientation or location was used to tune the physical solver.

## The test after adding the layer statistics

Use the same eight programs, this time measuring **every full single layer in all three directions at every queryable time**. The separate trajectory began empty and ran the original cell updates. Its 3,667,872 layer means all met their bounds to numerical check tolerance. The largest observed error was 0.00000878 or less. Even the largest whole-block layer allowance was below **0.00912**. Thus every full slab also meets 0.01 by taking a convex combination of its layers. Each requested slab can use its own, often tighter, radius. This result covers axis-aligned slabs that span the entire other two directions. A sphere, the peak mask and oblique sections can still be uncertain. Combining layers on different axes can double-count unknown intersection totals.

| Rust cases | Charged saving with both indices | Layer means checked | Worst allowance |
|---|---:|---:|---:|
| 32³ cases 400, 401, 500 | 2.60% | 524,448 | 0.00557 |
| 64³ cases 400, 500 | 20.07% | 2,740,608 | 0.00912 |
| Controls 32³ cases 11 and 203, 34³ case 405 | 2.25% | 402,816 | 0.00660 |
| Combined | 18.61% | 3,667,872 | 0.00912 |

See [case costs](evidence/layers.tsv), [group totals](evidence/layers_summary.tsv), [the original five masks](evidence/regions_summary.tsv) and the [independent price check](scripts/section-check.py). Case 11 cost **36.05% more** than ordinary stepping under this bill. Case 203 cost 4.74% more. Dense stepping here pays just its original work even though we ask additional questions of the index. This makes the accounting conservative. We give no wall time gain for the instrumented versions.

## Try the same cut twice

From the crate directory, use a fresh file path.

~~~sh
python3 scripts/cuts.py --record-slabs inputs/dual-feed.json out/layer-sample.bin
printf 'fine 1 2155 15 0 0 16 32 32\nslab 1 2155 0 15 16\n' | out/cuts/cuts --read out/layer-sample.bin
~~~

* `fine p t x y z X Y Z` gives lower and upper bounds from **tile counts alone** for a half-open box in fine cell coordinates, even if layer data also exist. `mask p t` followed by 512 nonnegative cell counts in x-fastest tile order uses the same rule. The third output column says whether the midpoint radius is below 0.01.
* `slab p t axis lo hi` gives the mean and radius using the extra layer data. The half-open interval [lo,hi) uses fine layer indices, with 0, 1, 2 for x, y, z. The third column tests that radius against 0.01. Old files without the extra values return `unavailable`. Pulse numbers begin at zero. Steps within each pulse start at one.
* The first line above yields **[0, 0.63322]** to five decimal places. The second line asks about exactly the same slice and yields **0.24622 ± 0.00119**. The [file](evidence/layers_example.json) grew from 189,384 to 215,880 bytes. The original bath and inventory answers and the physical program were identical.

All comparisons are deterministic real-arithmetic guarantees with experimental floating-point checks, conditional on the discrete model and valid index. Sharpness belongs to the stated information problems only. See [prior work](PRIOR_ART.md) on separable allocation, continuous measurements and range queries.
