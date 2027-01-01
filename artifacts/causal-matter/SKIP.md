# How much work can we avoid before the rock exists?

**Some early chemistry matters enormously even when we can skip most of the steps used to calculate it.** In one independent test at 32³ we replaced 2,488 steps of an initial feed with 316 applications of a transport operator. We simulated a second, short feed in full before the other reagent arrived. Removing the first reagent from both early feeds changed the later average deposit by 18.83 percentage points of capacity. Accelerating its delivery instead saved 35.03% of the counted work for the entire experiment, including the cost of checking the error. The largest permitted error was one percentage point in any reading. Our bound was below 0.282 percentage points.

That is [program 4](evidence/skip_counterfeed.tsv). The full test is more informative. Ten new schedules at three resolutions took **21.14% less counted work** overall and **30.30% less time** across [four repeated comparisons](evidence/skip_clock.tsv). The solver found a useful shortcut in 13 of 30 runs, including all six short growth programs at 32³. Every long growth program ran in full. The exact same policy on [an earlier set with longer reacting tails](evidence/skip_carry.tsv) saved only 4.24% overall.

The [method and proof](CARRY.md) use a bound on how much the flows in a partially computed rock can change if its earlier history is slightly wrong. [The arithmetic audit](CARRY_PRECISION.md) checks the numerical allowances for accepted shortcuts. There is also a [separate asymptotic result](SPATIAL_LIMIT.md) for much finer meshes. Its constants are too large to choose a useful working resolution.

## What was frozen

The [physics](MINERAL.md) was fixed before these optimizations. A clean unit cube contains warped, connected channels with lateral loops. Material can enter or leave only through finite exterior baths. Two dissolved reagents can precipitate or dissolve a solid, which changes local transport for both reagents and a passive tracer. No hidden interior feeds, global switching vote or growing specimen size. The remaining diffusivity is positive even at maximum obstruction. This experiment cannot test absolute pinch-off, hydraulic pressure, evolving crystal surfaces or new independent roughness appearing with every refinement. It is an uncalibrated synthetic material.

The [prospective protocol](SKIP_PROTOCOL.md) gives the solver a geometry seed, side length and exposure schedule. No previous simulation, calibration run or lookup table for the specimen is allowed. It must output every signed transfer across 24 exterior patches for each of three liquids, divided by bath volume 0.05, and the means of both reagents, tracer and solid, with solid divided by its capacity 0.25. That makes 76 numbers at **every** exposure. Maximum absolute error is 0.01 in those units. It is not a relative tolerance on small signals. The reference is the explicit discrete solution on the requested mesh, rather than an inferred continuum solution.

The physics group supplied [drives and reference](SKIP_REFERENCE.md) and a separate [CUDA solver](scripts/skip_gpu.cu). The algorithm group built the predictors. The mathematics group developed stability results and attacked the arguments. The challenge group prepared unseen schedules on separate branches. The locks below precede opening each challenge. Separation relied on workflow and hashed submissions. This is internal review, with no claim of cryptographic isolation or external peer review. A challenge moved to development status immediately after its first score.

### How to read the work numbers

* Ordinary work is $n^3\sum_p\lceil T_p(10n^2+256)\rceil$ full cell updates. All comparisons start clean. For the dense denominator we give setup and measurement away for free.
* Updates include paid full-grid or active-cell steps, pilot steps and polynomial stencil applications. Failed attempts stay in the numerator. One grid traversal is charged for precomputing the transport graph where used. Extra vector passes, geometry samples, guard scans and explicit checks are counted separately. The final solver charges a second complete stencil for its error monitor at every active step, even though it accumulates the necessary flow data during the physical pass. Bath links are reported separately as part of stencils. On monitored steps the face counter includes the check.
* Charged work adds these counts. It is a comparison of algorithmic work under a stated convention. A scalar check, a tree lookup and a cell update have different actual costs. Timings measure that difference. Verification against the reference and the counterfactual are independent scoring costs, excluded from both algorithms. The timing series uses no counterfactual.
* Every percentage in the comparison table uses sums of costs over complete histories, including declines and restarts. The larger resolutions naturally carry more weight. No combination of the fastest method after seeing each case is scored. These are observed savings under sufficient error bounds. They give no optimality claim.

## Five prospective comparisons

All three meshes, 8³, 16³ and 32³, use the same physical schedules within a comparison. A negative saving means extra work. Some scores measure a shortcut over time, others also avoid sampling part of space. One challenge compares two independently fixed precision policies on identical inputs.

| Test and predictor lock | Trials | Pulses | Fewer updates | Less charged work | Worst measured error |
|---|---:|---:|---:|---:|---:|
| [Mixed exposures](evidence/skip_blind.tsv), 61191f2 | 60 | 198 | 5.09% | 3.44% | 0.003535 |
| [Strong reaction, terminal forecast](evidence/skip_late.tsv), e706d0b | 42 | 324 | 2.71% | 1.23% | 0.001995 |
| [Near onset, energy bound](evidence/skip_onset.tsv), 9005f97 | 36 | 201 | 0% | −1.27% | below $3.0\times10^{-15}$ after fallback |
| [Preload, real arithmetic](evidence/skip_preload.tsv), 567fb6d | 36 | 168 | 25.95% | 12.07% | below $1.26\times10^{-12}$ |
| [Same preload with a precision allowance](evidence/skip_meter.tsv), 567fb6d | 36 | 168 | 0.003% | −0.38% | below $1.26\times10^{-12}$ |
| [Preload, observed flux and numerical protection](evidence/skip_counterfeed.tsv), 0617dc7 | 30 | 117 | 33.92% | 21.14% | below $9.89\times10^{-15}$ |

**What changed between them?**

1. The [mixed solver](examples/skip/engine.rs) could exclude untouched space, some time steps and tiny doses. It took the dense path on all 36 long reacting trials. Twenty of the 60 trials beat the charged baseline.
2. The [terminal forecast](FORECAST.md) succeeded during appreciable deposition. At 32³ it replaced 14.24% of the steps in the final exposure across 14 trials, yet the savings over the entire history after overhead were only 1.38%. Earlier steps were still necessary for this algorithm.
3. The [multi-exposure energy estimate](JUMP.md) can omit whole intervals of chemistry under a bound on how much mineral changes. An [A100 control](evidence/skip_sweep_check.tsv) at 64³, case 9, required 596,377,600 updates and 1,205,451,198 charged units in place of 6,509,035,520 ordinary updates, an 81.48% charged saving. The true normalized mean mineral was only 0.00005344 and the forecast reported zero. The new onset challenge admitted **zero** jumps in 36 trials. A [post-test diagnosis](evidence/skip_diagnosis.tsv) showed that ignoring chemistry would have passed in 23 of those 36 cases. Half resolution failed 24 cases. Both failed 11. In case 5 at 32³ a normalized solid mean of 0.006331 hid a tracer error of 0.010126. Low average mineral is an unsafe decision rule.
4. The [first preparation bound](PREPARATION.md) lets the first dissolved field affect all later growth. At 32³ the exact-arithmetic rule won 11 of 12 trials. But the estimate of possible amplification ranged from about $10^{17}$ to $10^{237}$. Reserving room for a $10^{-10}$ incoming perturbation erased every shortcut at that resolution. We retained the original counters and applied an [audited additional charge](evidence/skip_meter.tsv) for a missed validation scan and coefficient-buffer initialization. This changes the overall exact-arithmetic saving from 12.090% to 12.069%.
5. The [final bound](CARRY.md) measures the actual concentration differences across the flows we do compute. This avoids assuming the steepest possible gradient across every face on every step. It permits a larger numerical allowance. Its advantage appears when a long earlier exposure is followed by a shorter, substantial chemical reaction. This test family has real causal dependence on that earlier exposure. It would be misleading to extrapolate the savings to arbitrary rocks or to the earlier challenge mix.

### What information could we lose?

[The location experiment](ADDRESS.md) is separate from the five comparisons. Give the restart process the four rounded inventory gauges and hide which one of 24 patches received a short preparation. At 8³ a completely clean tracer calculation meets the tolerance. At 16³ and 32³ all 276 pairs require different answers. The reader needs at least 24 possible messages, or five fixed-length bits, and the patch label suffices by replay. If only total tracer matters, zero bits suffice at all three resolutions. A simulator with access to its original input already has the label. This is an information requirement for that particular read, with no implied lower bound on arithmetic work.

## What survives spatial refinement?

The [time acceleration theorem](FIRST_PASS_THEOREM.md) gives an exact-real worst-case construction taking $n^{4+o(1)}$ arithmetic operations in place of order $n^5$ at fixed physical durations. It uses dissipation and backward density estimates to pay for changes in mineral-dependent mobility. It still stores an entire spatial mesh.

The [spatial comparison](SPATIAL_LIMIT.md) uses a [translation estimate](SHIFT.md), smooth comparison of fields across meshes, and an energy bound on gradients weighted by their contribution to the observation. For fixed pulse count $P$, fixed substrate Lipschitz bound, diffusivity bounded away from zero and even $b\le n\le2b$, it gives, for sufficiently large $b$,

$$
 \|O_n-O_b\|_\infty\le b^{-1/24}\exp(C_P(1+\log b)^{3/4}).
$$

The right hand side is summable along a doubling sequence. For fixed accuracy and fixed observation program, beyond a finite cutoff a bounded amount of simulation suffices independently of the requested finer resolution, plus the cost of reading the request. The explicit cutoff is astronomically large. This is a draft mathematical result for this model. The practical solver uses different bounds. None of these proofs lets us answer arbitrary microscopic cuts or grow a deposit backward from a few numbers.

The [independent GPU checks](evidence/skip_gpu_check.tsv) show why a practical cutoff is hard to justify. Over the public cases the worst discrepancy at 16³ versus 32³ is 0.018174, already too large. At 32³ versus 64³ it is 0.007630 over eight programs, then 0.003157 on six shared programs and 0.000510 on three. These are successive differences on shrinking comparison sets. Drive 4 has no deposition at 64³ and a nonzero deposit at 128³. [The active calculation](evidence/skip_active.tsv) bounded its effect and saved 68.20% of charged work. The 33 T4 runs covered 72 exposure endpoints. Maximum discrepancy against ordinary Rust across the 38 common exposure endpoints was $2.17\times10^{-15}$ or less. Seven A100 schedules provided another 30 exposure endpoints. The [validation guide](VALIDATION.md) explains what the offline replay checks.

## Error bounds in the mixed solver

The other proofs have their own pages. These three rules complete the justification for the first [mixed comparison](evidence/skip_blind.tsv). They concern exact arithmetic. The implemented comparisons check floating-point outputs against the measured bound with $10^{-9}$ slack and check conservation separately.

### Bound the entire supply before sampling any cell

In [the dose rule](examples/skip/dose.rs), a cell reaction preserves $a-b$. For each reagent let $d$ bound its own excess over the other reagent in all fresh baths so far, including zero. The larger of its greatest feed and $(d+\sqrt{d^2+0.09})/2$ bounds every concentration because transport averages and reaction moves toward equilibrium without overshoot. Use the maximum feed alone for tracer. Denote the corresponding bound by $B$. The total row rate out of any bath is at most $40/(1+4/n)$ by the film resistance. A fresh level $w$ loses, in normalized units, between $f(w-B)$ and $fw$ with $f=\min(1,40T/(1+4/n))$ over duration $T$. To see this, write its final level as a weighted mean of the initial bath and successive neighboring values. The weight off the original level is at most the sum of its per-step outgoing weights. Predict $fw/2$ with error at most $f(B-w/2)$.

Accumulate the upper inward totals $A_j=\sum0.05fw_j$ through that pulse. With $B_a,B_b$ the pointwise bounds, update the upper solid bound by
$M'=\min(0.25,A_a,A_b,M+32T\min(A_a B_b,A_b B_a))$.
This follows by integrating the upper reaction rate $32ab$, using each species budget in turn. Predict half this amount as solid and $(A_j-M')/2$ as dissolved reagent, half the cap for tracer. Errors are at most $2M'$ on normalized solid, $(A_j+M')/2$ on either reagent and $A_t/2$ on tracer. The predicted sums exactly account for the predicted net transfers.

In [the scale example](evidence/skip_supply.tsv), four short, localized feeds and a long rest pass this test with 800 scalar charges and no cells. At side 10,000 the formula replaces a nominal $2.41960066\times10^{20}$ cell updates. The upper bound is 0.009797. Only the three small grids have dense comparison data. The program refuses general explicit runs above side 256. A trillion-cell calculation here is a proof about a limited dose, not a simulated trillion-cell precipitate.

### Leave distant regions unallocated

[Active cells](examples/skip/space.rs) sit in indexed pages of size 4³. All attached faces enter the active domain. A new cell starts at zero. The approximation reflects along omitted edges. Retained transfers are equal and opposite. Let $E,M$ bound the old maximum errors in liquids and solid, with zero prediction outside. Let $Q$ be the largest measured single face increment in concentration units on retained links. Let $v$ bound any old liquid next to an omitted link. Stochasticity of true transport and the coefficient error give a pre-reaction bound

$$
 E_*=E+192QM+6\delta n^2 v.
$$

Indeed $|\partial_m\log D|\le30$ and the same relative bound passes through series resistances. The previous acceptance test implies $M\le0.0025$, so $\exp(30M)-1\le32M$. Pay for six faces. Each bath has at most $n^2/4$ edges scaled by $20/n^3$, a factor $5/n$ in total. Each missing link has true weight at most $\delta n^2$. Include its cost at both endpoints. A cell that acquired a neighbor at this step only creates new unvisited links at its own old zero value.

The same reaction comparison as [the terminal forecast](FORECAST.md) gives
$E'\le(1+32\delta)E_*+132\delta M$ and $M'\le M+66\delta E_*$. Here $|a-b|\le1$ bounds the liquid row difference. Require $E'+4M'\le0.00999$ at each step or replay fully. The tentative reverse prices in the planner only choose where to try. Acceptance uses measured transfers. On the [rotating corner test](evidence/skip_moving.tsv) at side 64 this rule sampled 102,508 of 262,144 cells, used 35,611,341 of 109,051,904 updates and paid 39,467,671 units overall. Expanding every nonzero-support cell instead reached the whole cube.

### Finish a reflecting exposure without knowing the final field

For a closed last exposure, take a paid state and put $s=(a+b)/2$, $d=(a-b)/2$, $\phi(d)=\sqrt{0.0225+d^2}$. Denote specimen means by brackets. Over $k$ remaining equal steps the change in mean solid lies in $[-L,U]$, with

$$
 U=\min(\langle(s-0.15)_+\rangle,\bar a,\bar b,0.25-\bar m),\qquad
 L=\min(\langle(\phi(d)-s)_+\rangle,\bar m[1-(1-2.88\delta)^k]).
$$

Indeed $\langle\min(s,0.15)\rangle$ cannot decrease under averaging or a reaction moving toward $\phi(d)\ge0.15$. For the reverse direction, the mean deficit $\langle(\phi(d)-s)_+\rangle$ cannot increase by Jensen. A dissolution consumes that deficit by exactly the amount released, and precipitation creates no deficit. The other bound follows from the maximum fractional dissolution rate. Predict the midpoint of the possible change and adjust both dissolved means consistently. The normalized solid error is at most $2(U+L)$. The [remaining passive route](HEAT_SKIP.md) covers linear transport when no precipitation can occur.
