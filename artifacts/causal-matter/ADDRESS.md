# How much of a small deposit must survive a restart?

A deposit can be too small to register on a bulk gauge and still leave a record of where it grew. This example isolates that information. At 8³ a clean cube answers the entire tracer experiment within tolerance, without simulating the initial exposure. At 16³ and 32³ a restart must distinguish **all 24** possible locations of that exposure, even though all four rounded inventory gauges agree. The proof covers one synthetic specimen, one preparation family and one subsequent measurement.

## The experiment and the claim

Use the [unchanged finite-volume model](MINERAL.md), seed 17 and an initially clean cube. Pick one of the 24 exterior patches. Connect only that patch to a bath with $a=b=1$, $t=0$ for 0.016 time units. Remove the bath. Give the reader the mesh size, geometry seed, this protocol, and the four inventories $(\bar a,\bar b,\bar t,4\bar m)$ rounded to the nearest 0.01. Hide the patch label and discard the spent bath. The archive may send a message. For the read, connect **all** patches to fresh baths with $a=b=0$, $t=1$ for 0.04. The same deposition, dissolution and transport laws apply throughout. Return the 24 normalized inward tracer transfers. Each equals one minus the final tracer concentration in that bath. Require absolute error at most 0.01 in every coordinate. The result also holds if total tracer inventory is requested.

Let $y_i$ be the true vector following preparation $i$ and $y_*$ the clean read. The [interval calculation](evidence/skip_address.tsv) gives these conservative outward summaries. The middle column is a **lower** bound on the smallest separation over the 276 pairs, using the largest absolute coordinate difference within each pair. The other numerical columns are upper bounds.

| Side | Largest $4\bar m$ after writing | Minimum pair separation | Largest clean prediction error | Largest error in total tracer using clean | Minimum fixed-length write bits |
|---:|---:|---:|---:|---:|---:|
| 8 | 0.000851 | 0.002195 | 0.009469 | 0.000536 | 0 |
| 16 | 0.001837 | 0.026159 | 0.029981 | 0.001478 | 5 |
| 32 | 0.002147 | 0.038726 | 0.057353 | 0.002595 | 5 |

The four common gauges say $(0.01,0.01,0,0)$ on every row. At 8³ use $y_*$ for everyone. At each finer resolution the closed error balls of radius 0.01 around the answers are pairwise disjoint. Two histories with the same message and the same common inputs would have to share an answer, which is impossible. Thus at least 24 messages are necessary. A 5-bit code sending the patch label suffices, since the reader can replay the specified dynamics. Even with shared randomness independent of the label and a uniform hidden preparation, $K$ possible messages permit success probability at most $\min(1,K/24)$. Fix all coins, count the at most $K$ disjoint answers that can be hit, then average.

There is a second way to change the result. If only the **total** amount of tracer matters, zero bits suffice even at 32³. All the information in the lower bound comes from observing which patches took up the tracer. The original material has no tracer until the common read. Reactant differences affect that reading only through time-dependent mobility.

## What the interval program proves

[The Rust implementation](examples/skip_witness.rs) encloses the exact-real discrete experiment. It assumes correctly rounded IEEE binary64 operations in round-to-nearest mode with subnormals, no reassociation or fast math. It widens nonexact decimal constants and each arithmetic result by a predecessor and successor as appropriate. Inputs to integer operations, including wraparound seed generation, are exact. The selected cell positions and 53-bit numerators are representable exactly before division. For a duration given in thousandths, the integer step count is the ceiling of the integer numerator divided by 1000. The program constructs the analytic substrate anew, checking that every ordinary Rust value of $g$ lies inside the corresponding interval. The geometry calculation uses interval products even for a square that crosses zero. The squared transverse distance is nonnegative and at most 100 since warped coordinates stay in the unit cube.

**Transport.** Symmetric feeds imply $a=b=q$ exactly. Both $q$ and tracer remain in $[0,1]$ since transport averages and the reaction takes $q$ toward 0.15 without crossing it. At fixed old mineral, every transport row is a convex combination. Bound the row at the vector of all lower concentrations and separately at the vector of all upper concentrations. For a lower endpoint, each contribution has form $w_{ij}(q_j^- - q_i^-)$. If the difference is negative use the upper weight, otherwise the lower weight. Reverse the choice for the upper vector. The function called flow computes **two row contributions**. They need not, on their own, be ordered bounds on an isolated flux. Monotonicity applies to the complete row including the identity term. Harmonic means are increasing in both positive arguments. Series with the film is increasing in the cell diffusivity. A bath row uses the reverse difference scaled by $20/n^3$, always with its old concentration. The algorithm relaxes correlations between weights, a valid enlargement.

**Reaction.** Write $R(q,q,m)$ as $F(q,m)$. On both sides of the saturation switch the derivatives obey
$0\le F_q\le64$ and $-128\le F_m\le0$.
Since $\delta\le1/416$, both $q-\delta F$ and $m+\delta F$ are nondecreasing in **both** arguments. The branches meet continuously. Evaluating at the two diagonal corners therefore encloses both new coordinates, also when an interval straddles saturation. Intersect only with the proved state bounds, including $m\in[0,0.25]$. The slight negative lower bound on a zero inventory in the 4³ regression row is outward rounding after division.

**Separation.** Subtract spent intervals from one. For each pair of answer boxes take the largest nonnegative gap along a coordinate, rounded down. Minimize that over all pairs. For the clean control use the largest distance between outer endpoints, rounded up. Multiply the signed sum of tracer changes by 0.05 to get the total inventory difference. The ordinary Rust path is checked inside the inventory and read enclosures for all preparations. The widest single read enclosure at side 32 is below $2.45\times10^{-11}$. This is a computer-assisted interval argument with ordinary source review. It has no proof-assistant verification.

## How this example was selected

This is an exploratory counterexample to a bulk-mass test. A preliminary [floating-point scan](examples/skip_memory.rs) over preparation times at 8³ and 16³ informed the choice of 0.016. It is separate from the three [blind comparisons](SKIP.md). The fixed time, patch areas, geometry and law then stay unchanged in the interval comparison. The lower bound is conditional on denying the reader the earlier input label, individual boundary transfers and any other record of that location. A public schedule already contains the five bits. No argument here forces simulating every cell, spending a particular number of operations, or storing five bits per pore. Replaying from a label can be expensive. The clean control still pays for a tracer read. No continuum extrapolation or arbitrary future observations are covered.

~~~sh
cargo +1.95.0 build --release --offline --locked --example skip_memory --example skip_witness
target/release/examples/skip_memory 8 17 .04 all 24 .014 .015 .016 .017 .018 .019 .020 .021 .022
target/release/examples/skip_memory 16 17 .04 all 24 .014 .015 .016 .017 .018 .019 .020 .021 .022
target/release/examples/skip_witness 4,17,1,2 8,17,16,24 16,17,16,24 32,17,16,24
~~~
