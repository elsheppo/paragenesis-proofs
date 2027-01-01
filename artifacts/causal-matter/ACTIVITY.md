# Did growth occur in the steps we actually saved?

A speed comparison alone cannot exclude a shortcut that advances through a nearly inert tail. A second full simulation can check that. Can the accelerated calculation establish it by itself?

## A certificate from the same endpoints

Select any union of retained proposed blocks, even after observing their costs. We use only blocks with positive savings after the stage and monitoring charges. Discard the selection on rollback. For each maximal consecutive selected run r with endpoints p and q, let \(D_r=4(m_q-m_p)\) be the change the ordinary method would have produced in the scaled mineral field. Let \(Z_r\) denote the corresponding difference in the accepted approximation. At each endpoint j the [joint test](STRIDE.md) bounds the RMS error in m by \(E_j/\sqrt{2}\), since every mineral weight is at least two and the cell volumes sum to one. Take zero at the last ordinary checkpoint. An exterior bath change leaves the mineral unchanged.

Accumulate \(Z=\sum Z_r\) and a scalar \(u=\sqrt{8}\sum_r(E_{p_r}+E_{q_r})\). In exact arithmetic the bound is simultaneous, even for a data-dependent selection. With \(D=\sum D_r\), telescoping on each run and the triangle inequality give \(\|D-Z\|_2\le u\). Only changes of selection status matter for u. This cancellation is valuable where many consecutive blocks pass. With mean over cells denoted by angle brackets, three lower bounds follow.

| Quantity along the true selected intervals | Lower bound |
|---|---|
| Net change in scaled mineral | \(\langle Z\rangle-u\) |
| Total movement, summed mean absolute fine increments | \(\max(0,\langle\lvert Z\rvert\rangle-u)\) |
| Sum of half mean absolute deviations of the fine increments from their own spatial means | \(\tfrac12\max(0,\langle\lvert Z-\langle Z\rangle\rvert\rangle-u)\) |

For the last two bounds use the triangle inequality over time, and mean absolute value bounded by RMS. Centering is orthogonal projection in the volume norm, so it costs no factor of two in the error. All estimates concern integrated movement over the selected times. They do not reconstruct the individual positions of fronts. Equal precipitation and dissolution can cancel. A zero lower bound says nothing about whether the domain was inert.

For the independent check one may accumulate the same disjoint intervals in a separate ordinary solve and compare the two fields. This is validation only. The algorithm needs the accepted endpoints, their existing radii and a single accumulator array. It sees neither an ordinary fine trajectory through these intervals nor an external reference answer.

## What the diagnostic costs

An eligible block of k with s stages and r monitor calls must have
\(kn^3>C+(n^3+24)+256\), with C from the [stage comparison](ALLOT.md).
The extra terms pay for an accumulation pass and a scalar decision. Every accepted block pays the latter even if excluded. Total extra work also includes four scans for initialization and finalization, plus 256 scalar units. The [Rust diagnostic](examples/active/movement.rs) resets all credit on failed attempts and keeps those charges. Local profitability alone does not imply an overall saving. The rule makes its selection online when the endpoint passes. The theorem is true for a retrospective selection too, but the single array then needs saved endpoints or replay.

Run `python3 scripts/within.py --predict 32:400` to return the independent lower bounds without a reference solve over the selected steps. The [driver](scripts/within.py) adds read-only calls in a temporary copy of the locked update, and builds [the Rust validation program](examples/active/within.rs). Omit the flag for a separate check after the estimate. It runs the ordinary library at the boundaries of the selected intervals. Splitting a pulse with its original step count can change the last bits of its time step. The public API also requires a starting bath no greater than one, even for an intermediate restart. A spent bath can exceed that limit under the theoretical 1.023 cap. This optional check has no general guarantee of finishing under every schedule. The true_absolute and true_spread columns are moments of D. They already lower-bound the corresponding sums of fine increments. As in the base result the formal inequalities are real-arithmetic statements. Field comparisons in binary64 exercise the formulas numerically.

## Independent implementations

The supplementary [C++ driver](scripts/assay.py) builds a measuring process and a separate full-physics process. It takes only the original program as input. A read-only [observer](scripts/merit.cuh) accumulates Z on the device, emits its prediction, and can export the fields and exact selected windows to the checker. The checker saves the starting mineral at the identified steps, retains all original update sizes, and measures D directly. This does not feed any data back. Its work and field transfer are outside the prediction. The [reader](scripts/read-assay.py) checks the source/input digest, the selection, the radius sum and the extra charges. It requires the block trace, aggregate price, scalar error certificate, all accelerated readings and the entire independent reference to match the uninstrumented comparison. A new measurement never earns time credit from a separate run.

The Rust tests enumerate every union of ten intervals on a short field with signed changes, including selections separated by gaps, and force cancellation of credit after rejection. On the fourth cohort at side 32 the extra scans still leave a 15.81% work saving in the ten sustained schedules. In the [two preselected larger examples](evidence/allot_within.tsv), the retained work with the diagnostic saves 24.49% and 26.80%. These two examples by themselves cannot establish the overall rate.

## How much of the specimen changed?

Did a tiny region account for all the growth? The same certificate gives a lower bound on the volume fraction that gained more than a specified amount of mineral. Thresholds below are changes in local filled fraction over selected times. A 0.01 increase here means one percentage point of local mineral capacity, a different quantity from the accuracy tolerance on a bath reading.

**Count theorem.** Put \(N=n^3,\ d_i=(Z_i-\tau)_+^2\). For all \(\lambda\ge0\) simultaneously,

\[
 \frac{\#\{i:D_i>\tau\}}{N}
 \ \ge\ \frac1N\sum_i\min(1,\lambda d_i)-\lambda u^2 .
\]

Indeed a cell at or below threshold spends squared discrepancy at least \(d_i\), while a cell above pays for at most one count. Add the inequalities. The maximum over λ exists, including when there is no positive bound because λ=0 is allowed.

**Sharpness with only that norm information.** Sort the m positive costs in ascending order, put \(B=Nu^2,\ S_j=\sum_{i\le j}d_{(i)}\) and \(r=\max\{j\in[0,m]:S_j\le B\}\) over integers. The fewest possible cells above the threshold is m−r. Set those r least expensive cells to exactly τ and leave all others fixed. Any alternative that removes one more must exceed B. When r<m, λ=1/d₍ᵣ₊₁₎ yields
\(m-r-(B-S_r)/d_{(r+1)}\) after multiplying by N. Rounding the maximized lower bound up to an integer therefore recovers the same count, including ties. When r=m the maximum is zero. This optimality uses just the ball in field space. The extremizer need not come from any physical run.

To avoid sorting and numerical integer rounding in measured runs, use only \(\lambda=0\) and \(2^{2j}\) for j=4 through 13. Report the real lower estimates, without rounding up. For the two fixed thresholds 0.01 and 0.05 charge 20 additional scans of N+24 vertices and 20 groups of 256 scalar units. The [implementation](scripts/merit.cuh) sends the twenty sums and the error radius to the reader, which needs no full trajectory to evaluate the right hand sides. A separate ordinary trajectory provides actual counts on those same windows. These additions affect only the auxiliary cost. The configuration was chosen after the first primary comparison and before the instrumented device runs. This is an application of a [standard optimization argument](PRIOR_ART.md).
