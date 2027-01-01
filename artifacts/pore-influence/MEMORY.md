# How much of its history does a stone need to remember?

Consider two cuts through the same simulated pocket. The same 16 small passages narrow for one pulse. In one history they narrow during the first pulse, in the other during the second. Both then receive two unrestricted pulses.

On stone 401 the target quarter captured 2.24 mm³ less material in the first pulse of the early restriction. The other pulses made up almost all of it. The two final regional gains were 80.29 and 80.40 mm³. A measurement of the total would miss a substantial rearrangement inside the cut.

This raises two separate design questions. Can a few simulated histories predict where the rearrangement happens? What is the smallest mark the material would have to retain for us to distinguish the histories later?

## Predict a change before growing every candidate

First choose the target. The [two transport fields](MATH.md) rank possible restrictions using the initial pocket. Freeze the sixteen most negative sites. One intervention throttles links crossing those sites by 90% for a single pulse. The only subsequent choice is the set $S$ of pulses in which the intervention operates.

Write $Y_t(S)$ for a quantity at pulse $t$. It could be the amount of new mineral delivered to a chosen region, or the smoothed solid fraction at a particular location. Measure the unrestricted history and each isolated intervention once. A first prediction is

$$
\widehat Y_t(S)=Y_t(\varnothing)+
\sum_{i\in S,\ i\le t}\left[Y_t(\{i\})-Y_t(\varnothing)\right].
$$

The term for $i<t$ measures an effect that survives after a passage reopens. Keeping those later responses costs no extra trajectories. Four pulses require five calibration runs per stone to screen sixteen schedules. In general that is $T+1$ calibration runs for $2^T$ binary schedules. Scoring every candidate still takes time, and interactions can make the estimate poor. The comparison here measures prediction quality, without an end-to-end speed claim.

For a spatial forecast, store the smoothed occupancy on a 0–255 scale and use the first pulse with predicted value at least 128. Keep a site occupied after that crossing. Compare against the same site in the open control. A timing change requires both histories to finish solid and to cross in different pulses. A final-state change requires one history to finish open. Ignore the original host. In the measured primary comparisons the threshold was never crossed backwards.

### When can a detail safely be dropped?

For one output at a fixed time, define $\Delta_iY(A)=Y(A\cup\{i\})-Y(A)$. Suppose a bound $B_{ij}$ holds for $|\Delta_j\Delta_iY(A)|$ in every relevant context $A$ disjoint from $i,j$. Then

$$
|Y(S)-\widehat Y(S)|\le \sum_{i<j,\ i,j\in S}B_{ij}.
$$

**Proof.** Order the active pulses. Telescope the actual response by adding them one at a time. In each term subtract that pulse's isolated effect. Introduce the earlier pulses one at a time into this difference. Each increment is a mixed difference, and each pair occurs once. Apply the triangle inequality.

If the resulting bound is smaller than the distance from the forecast to the occupancy threshold at each stage through the predicted crossing, the first crossing is certified. An open site requires the check at every stage. For a regional amount use the intended tolerance in place of a threshold.

**Limit.** The five runs alone cannot supply those interaction bounds. Adding $C\,1_{\{i,j\}\subseteq S}$ to a response leaves all five controls unchanged. The empirical maps below can prioritize simulations. They cannot certify that a proposed cut is safe to discard.

### Test on four untouched geometries

For seeds 1229, 1301, 1409 and 1511 we saved the predicted regional amounts and site classifications before simulating any combined interventions. The digest is in the [experiment log](FINDINGS.md). Each geometry had its own five controls. All 44 test schedules passed the prescribed volume check. The table pools site and schedule comparisons in the chosen quarters at 0.30 mm. A site can recur across schedules. There are four independent seed choices under one pocket generator and feed layout.

| What the map flags | Correct flags | False alarms | Misses | Precision | Recall | F1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Shifted arrival pulse | 11,765 | 1,191 | 1,595 | 90.8% | 88.1% | 0.894 |
| Final solid versus pore | 3,138 | 434 | 1,756 | 87.8% | 64.1% | 0.741 |

Precision measures the fraction of flags that were correct. Recall measures the fraction of actual changes found. F1 is their harmonic mean. These are tests of where a change occurs, without requiring the exact new pulse or direction. Copying the earliest or latest active single-intervention map instead gave timing F1 of 0.773 or 0.201. The sum won on each of the four stones. Twelve of 1,140,480 predicted site histories recrossed, so their first crossing was kept.

Final regional volume error averaged 0.643 mm³ in absolute value. Ignoring delayed effects gave 1.850 mm³ and predicting no change gave 1.820 mm³. On 1409 the no-change prediction was better than the sum for that total. The four initial seeds had corresponding mean errors of 0.551, 1.968 and 1.732 mm³.

**A design decision.** Looking back at the six schedules with exactly two interruptions, restricting during pulses 1 and 2 gave the most changed arrival times on all four new stones. The predicted ranking picked that winner in each case. Simply choosing the first two pulses would have done just as well. The map adds the location and the likely cost in final geometry.

On 1229, the early pair moved 652 arrival times and changed 69 final states relative to the open control. Restricting during the last two pulses moved only 97 arrival times and changed 188 final states. On 1409 the cost went the other way. The early pair changed 52 final states and the late pair changed 29. The forecast got the direction of both tradeoffs right, but missed it for 1301. Check the boundary before committing to a cut.

## A final boundary erases information

Let $a_t(x)$ be 1 if a site has become solid by pulse $t$, and 0 otherwise. Compare two histories with the same initial state. Put $d_t(x)=\Delta a_t^A(x)-\Delta a_t^B(x)$ where $\Delta$ means the increment since the previous pulse. For cell width $h$,

$$
M=\frac{h^3}{2}\sum_x\left(\sum_t |d_t(x)|-
\left|\sum_t d_t(x)\right|\right).
$$

This is exactly the volume of cells that changed arrival pulse while finishing solid in both histories for monotone binary occupancy. At such a cell the sequence has a $+1$ and a $-1$. A final-state change contributes just one sign and therefore zero to $M$. Taking the absolute value at each location before adding the cells prevents a gain on one side of the stone from cancelling a loss on the other. The thresholded volume and the continuous regional inventory measure different things.

### Moving the interruption from pulse one to pulse two

The 0.15 mm grid replayed the plans selected at 0.30 mm. Each target is an XY quarter through the full depth. The last four seeds test a prediction fixed after examining the first four. The count of shifted sites exceeded the count of final-state changes in every region.

| Seed | Target | Newly solid in both | Different pulse | Different final state |
| --- | --- | ---: | ---: | ---: |
| 401 | Upper right | 24,447 | 1,106 | 111 |
| 503 | Upper left | 48,505 | 1,437 | 118 |
| 607 | Lower right | 31,677 | 447 | 70 |
| 709 | Lower left | 4,781 | 184 | 30 |
| **Initial four** | | **109,410** | **3,174** | **329** |
| 811 | Upper right | 23,718 | 1,217 | 113 |
| 907 | Upper left | 49,536 | 1,268 | 135 |
| 1009 | Lower right | 31,224 | 605 | 128 |
| 1103 | Lower left | 4,683 | 154 | 20 |
| **New four** | | **109,161** | **3,244** | **396** |

Timing shifted in about 3% of shared new solid on the new stones. The ordering also held at thresholds 96 and 160 of 255 after excluding recrossings. At 160, some sites fell below the threshold again. The comparison does not establish grid convergence.

## Design a marker for a question

Give material arriving in pulse $i$ a passive label $c_i$. Let $W_{ij}$ count locations whose two arrival pulses are $i$ and $j$, in either order. The number of differences the labels reveal is

$$
D(c)=\sum_{i<j} W_{ij}\,\mathbf{1}[c_i\ne c_j].
$$

The design problem is a weighted graph cut with pulses as vertices. With two possible marks, enumerate the eight assignments up to a global exchange of labels. Once the six pair counts are known, choosing a marker costs no additional growth simulations.

**A rule that can be used before simulation.** If a shift is known to be at most $L$ pulses, repeating $L+1$ distinct marks detects every nonzero shift. Equal marks require a lag divisible by $L+1$. Conversely, if every pair of pulses in a block of length $L+1$ is possible, any fewer marks must miss a pair. The bound on the shift is the key assumption.

For the one-pulse postponement every observed shift was between neighbors. Marking pulses 1 and 3 revealed all 3,244 timing changes on the four new stones. Marking only pulse 1 exposed 2,165. A binary mark is enough to detect those differences between histories. Reading a single mark cannot tell pulse 1 from pulse 3.

The harder test uses all 120 pairs of schedules per initial stone at 0.30 mm. Sites can recur across these 480 comparisons. Among 98,700 changes, 94,420 shifted by one pulse, 4,072 by two, and 208 by three.

| Pulse labels | Changes detected | Changes missed | Sensitivity |
| --- | ---: | ---: | ---: |
| AAAA | 0 | 98,700 | 0% |
| ABAB | 94,628 | 4,072 | 95.87% |
| ABCA | 98,492 | 208 | 99.79% |
| ABCD | 98,700 | 0 | 100% |

Each listed assignment attains the maximum count for its label budget in that dataset. The binary code fails in 168 schedule pairs. The three-label code reuses only the two pulses furthest apart. The same four pulses could have very different optimal labels under a different feed schedule.

These marks denote the first half-occupancy crossing. They do not modify chemistry, model optical visibility, or establish which state predicts subsequent reactions. A pigment that changes transport would require a coupled test.

## Reproduce the measurements

The [method and private inputs](README.md) describe the initial graph, scale, chamber and toolchain. The virtual barriers act only during the prescribed pulses, without adding a solid. Each pulse requests 90 mm³ and eight steps. The four-pulse comparisons require the cumulative volume to stay within 0.2 mm³ of the requested amount at every stage. In an exploratory six-pulse test on 401, pulse five added only 73.53 mm³ and pulse six had a negative net increment. Those raw results remain in the vault. We made no extrapolation past four pulses.

From this directory, audit the archived measurements using Python 3.10+ and Node 22. The first block requires no growth solver.

~~~sh
python3 prospective.py audit
node spatial.mjs check --fresh --pairs
node spatial.mjs check
python3 compare_timing.py forecast
python3 compare_timing.py timing
python3 -c 'from new_stones import check; check()'
node bands.mjs
node stress.mjs
node sections.mjs
~~~

For a fresh replay use a separate copy with the archived inputs, the original steering plans and an empty time directory. Build the coarse transport probe as described in the README. Supply the release dependency directory in the shell variable deps. The following commands run the two transfer comparisons, spatial estimates and forecasts. Keep the prospective plan and test steps in that order.

~~~sh
python3 build.py "$deps" --pulses
python3 build.py "$deps" --pulses --fine
python3 timeseries.py plan
node spatial.mjs predict
python3 timeseries.py test
python3 timeseries.py transfer
for s in 401 503 607 709
do
    python3 temporal.py "$s" warm fine 0100
done
python3 new_stones.py
python3 prospective.py plan
python3 prospective.py test
~~~

The archived saved fields and forecasts (not bundled) remain in the local worktree's ignored vault. The static analysis, growth probe and visual comparison are isolated from the live engine.
