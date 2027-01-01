# What fits in 689 bytes?

During one sustained exposure on a 64³ grid, a solver replaced thousands of individual time steps with 68 checked advances. An observer later asks how much mineral occupied a one-cell-thick layer at step 15,000. They can choose any of the three axes and any layer. The [689-byte file](evidence/slab-64-400.lin) answers for **every one of 7,915 covered times**. It holds three profiles of the specimen connected by two straight lines. We checked all 1,519,680 layer readings against a separately stepped trajectory.

**Was the rock almost frozen?** A reader selecting one fixed vector of answers at a time would require exactly eight different vectors on this example, even if allowed to reuse them in any order. The time dependence mattered. Allowing interpolation changed its price.

This is an optional, retrospective compression test of the [layer recorder](REGIONS.md). It starts with output already available from the accelerated solver and makes a much narrower file. It adds work. The [formation speedup](FORMATION_RESULTS.md) and cost of building the original index are separate measurements. The small file cannot be used to restart the simulation or query individual cells, boxes, tilted cuts, or earlier times outside the indicated ranges.

## Try the stored example

Run from this crate. The first command builds the readers with the existing Rust toolchain. The second command reads a committed file without running the simulation.

~~~sh
python3 scripts/check-slabs.py --build
printf 'slab 0 15000 0 31 32\nslab 0 15000 2 16 48\nslab 0 100 0 31 32\n' | out/slabs/store read evidence/slab-64-400.lin
~~~

The queries request a pulse, an original step **after** updating, an axis (x=0, y=1, z=2), and two layer indices defining a half-open interval. All other coordinates are averaged. The first two answers are approximately 0.116848 and 0.135991 with allowance 0.009975 in mean fill. The last returns `unavailable`. This file begins at step 13,478 and ends at 21,392. The reader prints its coverage on standard error. It checks the file and loads the knots at startup. Thereafter a single layer takes a binary search and two lookups. A contiguous slab of h layers takes an additional O(h) sum. Reading order does not change the answers.

To pack an existing `--record-slabs` file, use fresh destination names. A failed fit leaves the original usable. The audit runs a full trajectory and is unnecessary to pack or read a result.

~~~sh
out/cuts/cuts --record-slabs inputs/dual-feed.json out/native-slabs.bin
out/slabs/store pack out/native-slabs.bin out/lean-slabs.bin
out/slabs/store audit inputs/dual-feed.json out/native-slabs.bin out/lean-slabs.bin
~~~

The example above produced a 401-byte file with 1,343 steps on the second pulse. Its worst observed discrepancy across 128,928 layer answers was less than 0.008649. This demonstration is outside the eight-case study.

## A bound before evaluating any omitted state

Work with one time window, let \(u\in[0,1]\) be its local coordinate, and write the native estimate for any layer as

\[
 f(u)=(1-u)f_0+uf_1+u(1-u)b.
\]

The [weighted error test](CUTS.md) bounds the unknown layer mean at **each original step** by \(f(u)\pm r\), with
\(r=4R\sqrt{Q/n}\), Q the sum of inverse mineral weights on the layer and R the terminal error radius of this window. This drops a factor no larger than one. It works because the layer volume is \(n^2\) cells. A proposed straight segment g may cross many such windows. On any one of them its residual is

\[
 f(u)-g(u)=(1-u)a+uc+u(1-u)b,\quad
 a=f_0-g(0),\quad c=f_1-g(1)
\]

where g is restricted to that window. Its maximum absolute value occurs at an endpoint or, for nonzero b, at \((c-a+b)/(2b)\) when inside the interval. Add r for that layer. If the maximum across **all** crossed windows and layers is below 0.01, the segment covers every requested layer simultaneously by the triangle inequality. Convex averaging extends the guarantee to a full slab. The continuous maximum bounds a polynomial. Physical readings are guaranteed only at the prescribed integer steps.

## Minimum bytes in a specified family

Within each covered pulse place a candidate knot at every original window boundary. At each knot choose the entire vector of 3n layer means rounded to the nearest multiple of \(1/255\) or \(1/65535\) after clipping to [0,1]. Round positive ties upward. Knots are shared between adjacent segments in a pulse, including precision. Start over at a new pulse. No curve crosses a change of bath.

Each boundary and width is a vertex of a directed acyclic graph. Join earlier to later vertices exactly when the continuous test above passes. Each knot occupies one tag byte and either 3n or 6n data bytes. The first knot of each pulse also needs four bytes for its step. Each edge costs 14 bytes for pulse, end step and allowance, plus its destination knot. The common 78 bytes cover magic, input hash, side, edge count and file checksum.

Every legal representation is a path per pulse with exactly this cost. Conversely every such path decodes directly, using the incoming segment at a shared step. Once the last vertex is fixed, the next edge has no dependence on the earlier path. Minimizing cost to each successive vertex therefore minimizes the **serialized byte count**. This says nothing about a different rounding grid, free knot locations, independently chosen layer slopes, other certificates, or arbitrary compression. A feasible path need not exist. An individual window can be too curved even when its endpoints are exact.

For W windows in one pulse the [Rust driver](examples/active/slab_store.rs) takes at most \(O(nW^3)\) work and \(O(nW)\) extra space. Neither the initial packing nor its optimality calculation enumerates the fine time levels. The separate validator does. Tests compare the chosen cost with all 972 possible paths and precision assignments on each of 48 six-window examples. They include curvature failures with exact endpoints, an eight-bit failure, empty records, damaged headers with recomputed checksums and query ownership at pulse boundaries.

## Measured storage and accuracy

All eight [previously tested cases](evidence/layers.tsv) are included. The 16-bit-only column gives the byte count from a separate optimization restricted to that width. The 8-bit-only column does the same for the lower precision. Every mixed file is committed. A knot holds either an entire narrow or an entire wide vector.

| Side and case | Windows | Straight segments | 8-bit only | 16-bit only | Mixed bytes | Maximum observed error |
|---|---:|---:|---:|---:|---:|---:|
| [32³ 400](evidence/slab-32-400.lin) | 47 | 2 | 401 | 689 | 401 | 0.009190 |
| [32³ 401](evidence/slab-32-401.lin) | 53 | 1 | 290 | 482 | 290 | 0.008634 |
| [32³ 500](evidence/slab-32-500.lin) | 45 | 1 | 290 | 482 | 290 | 0.008139 |
| [32³ 11](evidence/slab-32-11.lin) | 47 | 2 | 502 | 886 | 502 | 0.008883 |
| [32³ 203](evidence/slab-32-203.lin) | 43 | 1 | 401 | 482 | 386 | 0.009393 |
| [34³ 405](evidence/slab-34-405.lin) | 28 | 1 | 302 | 506 | 302 | 0.009258 |
| [64³ 400](evidence/slab-64-400.lin) | 68 | 2 | 689 | 1,265 | 689 | 0.009839 |
| [64³ 500](evidence/slab-64-500.lin) | 81 | 1 | infeasible | 866 | 674 | 0.008788 |
| All | 412 | 11 | infeasible | 5,658 | **3,534** | 0.009839 |

The [measurements](evidence/slabs.tsv) include 18 narrow and two wide knots. Error entries above round up. The largest stored allowance was 0.00997498 or less. The same test against the approximating native values plus their own time-dependent error bounds also passed. In the raw table zero bytes in a width control means no certified path. A 16-bit representation could require fewer segments than the mixed optimum. Case 203 deliberately spends one wide knot to avoid another segment. Case 11 has two pulses and therefore two initial knots.

For comparison the original files occupy 4,176,384 bytes and support additional queries. An explicit **modeled** layer-only baseline keeps the same 78 fixed bytes, the initial 3n binary64 layer means, and for each window a new vector, a bend vector, pulse, start and end steps and one worst-case binary64 allowance. This is \(78+24n+W(48n+18)\) bytes per nonempty file, 880,152 bytes in all. It retains much higher precision. No claim of an optimal baseline, file-I/O acceleration or reduced simulation work follows.

## Could time have been erased?

Fix \(\varepsilon=0.01\). Imagine a reader allowed to choose a different stored vector of 3n unrestricted real numbers at every covered time, without interpolation. It must use one whole vector for all the layers at that time. Count vectors alone, ignoring the cost of recording which one to use.

Suppose every true layer value lies in [l,h]. To be even **possible** at error ε, the stored value must be in \([l-\varepsilon,h+\varepsilon]\). To be **sufficient for every compatible value** it can be chosen inside \([h-\varepsilon,l+\varepsilon]\). Take products over all layers.

* Find a list of times whose possible boxes are pairwise disjoint. No two times on this list can use the same vector, even with arbitrary ordering and knowledge of the true trajectory. A greedy list gives a lower bound, with no claim that it is the largest list.
* Partition each covered pulse into the longest successive prefixes with nonempty common interior of the sufficient boxes. Pick the midpoint per coordinate in each intersection. This works for every compatible trajectory. Longest prefix is optimal for the consecutive feasibility test because restricting any feasible block to a shorter interval preserves feasibility. Induct on the remaining suffix. We use an open margin in the integer upper bound.
* When the counts agree, they also give the exact minimum for the reader with unrestricted reuse of fixed vectors, for every trajectory within the stated envelope.

| Case | Times | Vectors necessary | Vectors sufficient |
|---|---:|---:|---:|
| 32³ 400 | 2,015 | **8** | **8** |
| 32³ 401 | 1,829 | 6 | 7 |
| 32³ 500 | 1,619 | 7 | 9 |
| 32³ 11 | 689 | 8 | 9 |
| 32³ 203 | 1,297 | 6 | 7 |
| 34³ 405 | 2,080 | 5 | 6 |
| 64³ 400 | 7,915 | **8** | **8** |
| 64³ 500 | 6,359 | 7 | 9 |

The [Rust tests](evidence/slab_holds.tsv) also relax the possible boxes into a consecutive lower bound. In each archive, even allowing a separate constant vector per pulse, some answer must have error above 0.05. This is a restriction on the answers of a particular decoder, never a count of how many historical fields nature must remember.

## Independent arithmetic audit

The [integer checker](scripts/slab-integer.py) reads the bytes independently. Treat the original stored binary64 numbers as exact dyadic rationals. Recover the original prefix differences before rounding. Scale by \(S=10^{12}\). Round each layer endpoint and bend down. Their coefficients in the reconstruction are nonnegative and sum to at most \(5/4\). With one further floor of the weighted sum, the exact scaled center lies between the computed integer and that integer plus three. Use the terminal allowance of each window throughout, dropping the time-dependent exponential. To bound the scaled radius above, square it as a rational, take the floor, then use the integer square root plus one. These operations define closed integer intervals containing all values in the serialized quadratic envelopes.

Compute the compressed line as an exact rational at every covered time using \(65535=257\cdot255\). Apply the interval test for each answer and both counting arguments independently. The [integer results](evidence/slab_integer.tsv) give an absolute error ceiling of **0.009974825390** across the 3,667,872 exact rational interpolants before final binary64 evaluation. In one file the integer outer bound exceeds the stored binary64 radius rounded down by two trillionths. The reader adds \(10^{-10}\) to the radius and reports whether this still fits 0.01. All eight pass. In the table, `ppt` denotes units of \(10^{-12}\).

This exact statement starts **at the serialized envelope**. It does not prove that the upstream binary64 solver rounded its certificates outward. The separate Rust audit checks the dense numerical trajectory itself. The real-arithmetic theorem for formation, these file witnesses, and the measured comparisons have distinct assumptions. The checksum detects damage and does not authenticate a maliciously rewritten source. See [validation](VALIDATION.md) and [related work](PRIOR_ART.md).
