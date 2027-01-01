# What was tested on the competing passages

The [model and probability calculation](BRANCHING.md), [paired theorem](PAIR.md) and [search proof](SEARCH.md) make distinct claims. The table below records which ones have executable checks. No numerical experiment optimizes over all decision trees at astronomical sizes. The optimality statements depend on the proofs.

## Physical checks

* [A second graph solver](tests/branching.rs) assembles edges individually and eliminates the dense matrix. It checks all 1,286 patterns of previously removed sites for the sizes $(m,k)=(1,1),(2,1),(2,4),(3,3),(1,9)$ against the linear-work solver. Both native reaction and passive label mixing are compared, including isolated fragments. Further tests challenge the survival band with adversarial terminal loading, exact ties in a reader's box and eight completions of transcripts for each small accepted budget case.
* [Exact two-chain calculation](examples/branch_witness.rs) uses integer determinants for both growth steps. One endpoint capture changes the second seal in the other chain. [Output](evidence/branch_witness.tsv) includes the exact margin numerator with denominator $65536$ times the listed deposit denominator. The native third deposit, trapped mass and pulse values are numerical. The exploratory height and the choice to put the final tip between the thresholds are recorded in rows 150–151 of [the ledger](climb.tsv).
* [Short proof classification](examples/branch_window.rs) tests the nonredundant X,Y prefix types at 512, 768 and 1024 sites. The Y pair test bounds every distinct pair by the largest two entries. The 56-cell enumeration checks overlap by minimizing over allocations separately at each cell. The [results](evidence/branch_window.tsv) record the minimum directed separation of the tested inequalities. Loading is evaluated in binary64 in that table. Analytic bounds in PAIR use the exact algebraic value. Mode zero is the hot control. Modes −1 and 1 are the matched perturbations. At the chosen 512-site completion the actual last height differs from threshold by about $+0.0001293$ of clearance for minus and $-0.0001045$ for plus. The probe tests a deliberately exposed corner, with m = 2.
* [The random comparison](examples/branch_trials.rs) constructs every initial input and solves every fluid site, including both finite reservoirs. The observer receives only the next digit for each queried variable. It checks every charged count and every decoded answer against the full solver. The solver uses ordinary binary64 for the sampled cases. The soundness proof for arbitrary real completions instead uses the outward intervals in [the observer](src/branching/reader.rs) and inequality (1). Numerical coincidence at a physical tie is never used to prove an exact equality.

## Paired sampling and the cost of the fallback

At each k in 2, 4, 6, 8 and 10 choose m nearest the reciprocal of the nominal zero-shift pressure. This gives 7, 50, 358, 2,535 and 17,966 rows. For each stream use 4,096, 4,096, 2,048, 1,024 and 256 generated input arrays respectively. Run each array both with and without shared uncertainty at four budgets. Base budget per row is 1.5 without supply or $\log_2 k$ with supply. Add 0, 1, 6 or 20 to this before multiplying by m and rounding down. The summary counts **decisions**, with repeated measurements of the same worlds.

| Stream | Method | Certified open | Certified closed | Refused | Wrong | Digits actually read |
|---|---|---:|---:|---:|---:|---:|
| Development | [Full fallback](evidence/branch_full.tsv) | 35,913 | 17,129 | 39,118 | 0 | 300,631,537 |
| Development | [Staged](evidence/branch_staged.tsv) | 41,917 | 18,984 | 31,259 | 0 | 291,648,046 |
| Held out | [Full fallback](evidence/branch_full_hold.tsv) | 35,691 | 17,348 | 39,121 | 0 | 303,314,903 |
| Held out | [Staged](evidence/branch_staged_hold.tsv) | 41,680 | 19,129 | 31,351 | 0 | 294,329,159 |

Each stream covers 23,040 model runs, 16,323,584 rows and 92,160 decisions per policy. The development stream used base seed 0x1a82a39d1755af31. The held-out stream used 0x51279a43b002de9b, fixed in ledger row 152. The generator uses 53-bit samples. This is a repeatable finite stress set. The continuous prior belongs to the mathematical analysis. A finite input grid is never promised to the observer.

The full fallback reads all local candidate inputs to the chosen depth. Staging reads X first and adds Y precision as needed, terminating early when an entire row is settled across the full range of the common shift. Both use the same cap $4\lceil\log_2(\max(k,2))\rceil$ and include the same final precision when needed. Staging also clips the early positive trigger to the largest physically possible supply shift. This combined policy reduced held-out refusals by 7,770 of 39,121 (19.86%) with no increase in any of the 40 aggregate cells. It can still refuse an individual trial. At k = 8 with supply and three reads per row, 371 of 1,024 were unresolved, well above the limiting risk. No claim of finite optimality is warranted.

The nominal independent-row prediction by itself disagreed with true connectivity 76 times in development and 79 times on the held-out arrays. Those errors were inside the 780 and 822 respective cases where the physical envelopes with exact inputs did not certify an answer. The largest held-out relative native mass discrepancy was bounded by $1.28\,10^{-13}$ and the absolute tracer discrepancy by $3.7\,10^{-14}$. At small k the endpoint correction is material. Treating independent nominal predictions as true labels would silently corrupt the validation.

## Rare-event arithmetic

[Positive subset expansion](src/branching.rs) integrates each independent variable in turn. Store every subset product moment. When adding a column of coefficients, choose any subset R of the selected factors to take that column. Multiply the moment for the remaining factors by the chosen coefficients and divide by $1+|R|$ for the uniform moment. All contributions are nonnegative. Deleting each factor in turn also gives the log derivative. An independent tensor Gauss rule through k = 5 and all three envelope signs checks this algorithm.

[Conditional moment bounds](src/branching/tilt.rs) use two integrations by parts to compute pressure and slope intervals with quadratic work. The intervals contain the subset midpoints through k = 12 at zero shift. Tests include both signs and shifted factors through k = 10. At 512 sites the enclosing probability width relative to its lower endpoint is under 0.51%. The [scale table](evidence/branch_scale.tsv) gives pressure and slope endpoints rounded for display, references through 12, and timing for the kernel plus nominal quadratic calculation alone.

The last four probability columns in [the diagnostic](examples/branch_scale.rs) **freeze** the limiting digit prices, set the row count to Poisson mean $1/p_k(0)$ and substitute the finite-k score tails. They omit fluctuations of the scan, prefix decisions, integer budgets and supply. They are illustrations of the pressure limit. For $d_i=-t/k\pm e_i$ expand $\log\mathbb E\prod_i(T_i+v d_i)$ from v = 0 to 1. The linear term is $-t a_k$ within $\sum e_i/\ell$. The remainder is between $-\frac12\sum_i(|d_i|/(\ell-|d_i|))^2$ and zero by the same curvature argument as BRANCHING. This cancels the tiny common pressure before widening. The integrated hazard uses left and right sums with 8,192 panels. Exponentials and the displayed diagnostic decimals are ordinary numerical evaluations. The finite optimal-risk bounds at k = 4096 in PAIR are derived separately.

## Reproduction

Run these commands in the crate with Rust 1.95.0 and cached locked dependencies.

~~~sh
cargo +1.95.0 test --release --locked --offline --test branching --example branch_window --example branch_trials --example branch_witness --example resonance
cargo +1.95.0 run --release --locked --offline --example branch_trials -- hold
cargo +1.95.0 run --release --locked --offline --example branch_trials -- full hold
cargo +1.95.0 run --release --locked --offline --example branch_scale
cargo +1.95.0 run --release --locked --offline --example branch_window
python3 scripts/verify.py
bash scripts/replay-research.sh --exhaustive
~~~

The complete replay compares deterministic columns, ignoring only timing columns. It also rebuilds the older GPU enumeration on CPU for an independent byte comparison. This study used Rust on CPU for branching, with no new GPU allocation. The finite comparison uses exact small integer arithmetic and directed bounds. Enumerating the astronomically large balanced ensemble directly would be infeasible on either processor.

## Varying the entrance size and storage

[The heterogeneous extension](POPULATION.md) adds public height offsets and unequal terminal volumes. Its [population experiment](examples/branch_population.rs) uses 4,096 passages of 32, 64, 128, 256 and 512 sites. The largest full system has 2,097,152 sites and two reservoirs. [The table](evidence/branch_population.tsv) compares the first-site excess predicted by a semi-infinite cold chain to actual mass in a finite graph. The chosen row is closest to the midpoint of the two five-digit crossing values. All other rows use a single high X digit at its lower endpoint and all Y inputs are zero. The two reservoir factors are one and two, then two and one. The same tip leaves a path in the first graph and seals the second at each tested length. This direct sample has deliberate large changes of storage. The theorem about exponentially small changes follows from the slope of the center, with no simulation at the balanced asymptotic size.

The suite checks the independent dense solve on 768 further patterns across three unequal storage pairs. It measures a sparse hot-row perturbation to the cold bound on chains of lengths 10 through 18, enumerates front prices for 4,096 marks with three loadings and two storage factors, and checks the first-site probability response against direct subset integration. A charged observer sorts rows by their public mark and receives private inputs only through the digit callback. The order, count and every issued decision were checked against direct growth for 512 sampled worlds at three budgets.

~~~sh
cargo +1.95.0 test --release --locked --offline --test branching --example branch_population
cargo +1.95.0 run --release --locked --offline --example branch_population
~~~
