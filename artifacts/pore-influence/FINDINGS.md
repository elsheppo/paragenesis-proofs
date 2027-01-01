# Which details deserve simulation?

**Hypothesis.** Predict the change in the share of a fixed mineral dose that enters a chosen region. Weight the flow through each uncertain passage by the difference in the chance of reaching that region at the passage's two ends.

**Success criteria.** Verify a simultaneous uncertainty bound against exact small networks, including a case where the two endpoint predictions are identical but the interior is consequential. Freeze a ranking on an engine snapshot before testing the same edits on new seeds. Compare the regional effect of the top choice against high flow and ordinary sites. Record failures and the size of the effect in physical units.

## Baseline

The earlier third-pulse experiment compared different grid spacings after growth. It gave no way to assign priority to individual regions before the next pulse. The cheapest reference here ranks apertures only by absolute flow. The share of a fixed supply is a different objective from absolute consumption at fixed concentration.

## Run 1. Test simultaneous narrowing without assuming monotonic capture

Built an exact rational test of the fixed-dose equations. The 16 five-node networks passed all 11,664 configurations. These include single-link checks of the signed finite-change formula. Two additional symmetric networks show why testing only the open and jointly narrowed states fails. Narrowing both gates by 90% leaves the target at half the supply. Narrowing one moves the target by 9/26 of total supply.

The interval covers every partial narrowing, although in the 90% example its width is too loose for small decisions. The result is about the fixed geometry. Next compare an inexpensive ordering with measurements on moving fronts.

## Run 2. Predict before moving any walls

Seed 142 was the development case. A unit-input graph with 52,722 unknowns and 451,973 links produced a signed score for 1,879 potential membranes in 417 ms, excluding geometry creation and file output. Ranking by flow and by the predicted absolute effect chose the same leading site. The signed score also found a different site predicted to steer deposition toward the target. The two choices moved the share of the next pulse going to the positive X,Y quarter by −0.304 and +0.084 percentage points. The simple score underestimated both. One small prediction had the wrong sign.

The group bound for simultaneous losses of up to 90% at 939 low-score sites was about −0.88 to +1.29 percentage points for the fixed graph. This does not warrant dropping the entire half at a 0.5 percentage point tolerance.

**Frozen comparison.** Use seeds 311, 587, 929 and 1201, with no adaptation to their results. Run the two solves for every seed and save all ranks first. Test the largest absolute score, largest flow, largest positive and negative scores, median absolute score and six uniformly sampled sites without replacement. Deduplicate for simulation. Measure share of net new solid in the positive X,Y quarter after one nominal 90 mm³ pulse. Report signed hits separately from magnitudes. Compare the low quarter and low half as groups, under both rankings, against a tolerance of half a percentage point of the fixed budget. The comparison is exploratory with four independent seeds.

## Run 3. Test the frozen screen

The 7,575 candidate patches on four fresh seeds needed two static fields per seed. The 36 distinct growth replays matched the predicted direction 32 times. Each of the four strongest negative choices gave the largest absolute response of its nine replays. All four were the same high-flow location. Largest actual effects were only 0.327–0.339 percentage points, versus predictions of 0.127–0.130. The four deliberately positive choices gained 0.066–0.091 points. The exact frozen equations and the moving simulation use different deposition laws.

Simultaneous uncertainty on the bottom quarter of the score ranking, 471–475 sites, stayed inside ±0.322 percentage points by the computed interval. Flow alone placed a tighter upper bound on absolute error in all four bottom quarters. Neither method cleared the 0.5 point threshold on the bottom half. The checksums of all stored plans matched after the replays. See report.py for audit calculations.

**Next comparison.** Test where a signed score is useful. Before any new trials, fix four new seed and target pairs (401 northeast, 503 northwest, 607 southeast, 709 southwest in parent XY). For each, choose 16 barriers for a gain, 16 for a loss, 16 by absolute flow and 16 by uniform sampling. Compare each allocation against the unedited growth on the same seed. Also apply the entire low-score quarter together to test the limits of the static bound. Check whether predicted gains and losses actually steer all four regions in the intended direction. Use raw volume as a check on the share.

## Run 4. Change the target and use the scores for inverse design

Ranked 7,533 membrane locations across four new seed and region pairs. Every targeted set of 16 changed both the share and the raw volume in the chosen direction. The largest reduction was 3.212 percentage points on 401. The largest increase was 1.995 on 503. Six moving results, including five deliberately steered cases, lay outside the static interval. That interval is only a statement about the fixed model. All four unchanged simulations matched the archived engine field exactly.

The weak quarter applied as a group changed the moving result by at most 0.213 percentage points. This small result is empirical. The static tolerance test at 0.5 points would have declined to clear the weak quarters on 607 and 709. Neither score nor threshold was fitted on these cases.

**Transfer test.** Replay the saved coordinates for both directed plans and the low quarter at half grid spacing, 0.15 mm. Preserve the same world-space patch extent and align each face exactly, without another ranking. Compare to the finer grid's own control. This reuses the four target pairs and tests grid dependence.

## Run 5. Replay without reselection at 0.15 mm

All eight intended changes retained their direction in both regional share and net volume when the grid doubled along every axis. The effects on share were 63–80% of their sizes at 0.30 mm. The largest absolute change among the four low-ranked groups was 0.162 percentage points. Plans were byte-identical before and after validation.

This is evidence for steering in these pockets and for testing the chosen edits on a finer model. The method underestimates the single-site changes and the coarse moving simulation overstates the strength of all eight directed plans. No claim about real specimens, an eventual photograph, arbitrarily small features or multiple future pulses follows. The study ends at this measured scope.

## Run 6. Start with a temporary intervention

Can we steer several ages of a deposit and predict the consequences of reopening a feed? The earlier experiment ended after one growth episode. Use its original 16 loss locations on 401 as the development case. Do not change the selection. Give six identical 90 mm³ pulses, with eight requested steps apiece. Compare an unedited stone with one obstructed during the first pulse only. Look separately at the new material in each later pulse and at the total retained difference. Check a cold restart of the concentration field to separate persistent geometry from solver initialization. No color or camera enters the measurement.

The first loss of 2.868 mm³ was followed by −0.135, +0.836 and +1.850 mm³ relative to the original quarter. The first four stages made up 89.0% of the initial deficit, or 89.7% with the concentration reset. Dose-normalized results gave 87.8% and 88.3%. These are changes in regional inventories only.

**Failed dose control.** On 401 the fifth pulse added only 73.53 of the requested 90 mm³. The sixth showed −0.23 mm³ in the unedited run. With the reset it added only 10.03 mm³. All raw rows are retained. The warm and cold starts disagree once growth stalls. The net negative volume is a numerical failure for a deposition model. Do not infer physical depletion or growth beyond stage four from these runs.

For subsequent comparisons, ask for four pulses explicitly. Require the cumulative added volume at every stage to be within 0.2 mm³ of its prescribed dose. Exclude and report any failed trajectory from dose-matched comparisons. Repeat the single early intervention unchanged on the other three targets. Test at 0.15 mm in addition to 0.30 mm. Evaluate whether total capture can converge while the age distribution still differs. Test an additive prediction of the other 11 settings from one baseline and four isolated interventions before replaying combinations.

## Run 7. Fit the response to time

An open control and four isolated restrictions at 0.30 mm produced a triangular table for each of four seeds. All 20 controls cleared the mass rule. Before any multiple-restriction replay, wrote and hashed the 44 predicted trajectories. Each prediction adds the recorded single-pulse responses. Its comparison uses the same table but discards responses from previous pulses. Test mean absolute errors in the regional amount by stage and in the final total. Compare against assuming no change too. Numerical outputs are trial observations, not independent physical specimens.

On development stone 401, postponing the same one-pulse edit from the first to the second changed early capture by about 2.87 mm³ while the final totals were indistinguishable at the solver's precision. Repeat that specific contrast at 0.15 mm on all four stones. Separate changes in the final total from the equal and opposite changes that disappear when the ages are combined. Preserve the chronological fields in the private vault for sectional inspection.

## Run 8. Verify the schedules and separate age from occupancy

All 44 new combinations cleared the cumulative dose rule. Forecast errors averaged 0.227 mm³ per pulse with delayed responses and 0.540 without. Final regional errors averaged 0.551 and 1.968 mm³ respectively. All predictions matched their frozen digests. A direct equality check on the logged totals found a difference of 0.0000000001 mm³ between otherwise matched prefixes on 607. All prefix values passed within 0.00000001 mm³. The step outputs are sums over floating-point cells.

In the 0.15 mm tests, the first-only interruption recovered 57%, 64% and 88% of the initial deficit by stage four on 401, 503 and 607. On 709 the deficit grew a further 13%. Postponing the edit one pulse changed the final regional net by at most 0.145 mm³. Counting the same cells in the same parent coordinates, the four regions had 3,174 changes of first occupation among shared new solid and 329 changes of final occupancy. Counts use the halfway threshold of the smoothed volume fraction. Timing changes outnumbered final occupancy changes on all four stones, also at thresholds 96 and 160 of 255 excluding recrossings. A different history does not imply a visible change without a marker.

Freeze an independent test on four previously unused seeds 811, 907, 1009 and 1103 in quadrant order. Use only the 16 most negative initial scores at 0.30 mm. Move the interruption from stage one to stage two at 0.15 mm without reselection. Test whether first-occupation changes still outnumber occupied-versus-open changes within the target region, retaining the same mass rule. Keep counts and scale distinct from the four exploratory comparisons.

## Run 9. Test the timing contrast on fresh stones

All eight fine runs cleared the mass rule, with maximum cumulative error below 0.139 mm³. All four new stones passed the directional test. In those target quarters, 3,244 of 109,161 shared newly occupied sites crossed half occupancy in a different pulse. Another 396 sites disagreed on final occupancy. No site recrossed at this threshold. The same ordering held at 96 and 160 out of 255 among sites with no recrossing. The largest absolute change in regional net volume was 0.087 mm³.

**Next test.** Can one bit per newly occupied cell retain this distinction? If interruptions mostly shift a crossing by a single pulse, assigning alternating labels to the four pulses should preserve almost all differences between the two histories. Before looking at pulse-pair counts, predict at least 90% retention on each new stone at the halfway threshold. Compare labeling pulses 1 and 3 with marking pulse 1 alone and with the best possible binary label assignment. Only the comparison between histories is at stake. No label enters the transport solver.

## Run 10. Distinguish recordkeeping from reconstruction

Every one of the 3,244 changes on the four new stones crossed a single adjacent pair of pulses. The counts for 1–2, 2–3 and 3–4 were 2,165, 522 and 557. Marking only the first separated 66.7%. Alternating labels separated 100%, as on the earlier four stones. The alternate thresholds also gave only adjacent shifts after discarding reversals. This code does not recover a cell's exact birth pulse.

Look for failure on the previously measured 0.30 mm factorial design. In 480 within-stone pairs of schedules, 168 pairs contained a two-pulse jump. Alternating labels missed 4,072 of 98,700 changes. Three cyclic labels missed 208. Counts include repeated sites across pairs. Only the first permutation of label names is distinguished.

After seeing the aggregate results, split the comparison retrospectively into pairs of controls and pairs of combined schedules. The controls uniquely favor the alternating binary code among partitions. Three labels gave four ties among codes using at most three labels. Breaking ties by cycling predicts the optimal two- and three-label codes in the combined schedules. The tie rule was chosen after seeing the overall failures. An independent prospective test would need new cases.

## Run 11. Inspect the cuts and specify the spatial test

[Section extraction](sections.mjs) uses the entire target quarter, traversing Y in increasing order and Z from top to bottom. It starts at the first section maximizing changed crossing times in the region. Keep the same section on both sides. No smoothing or synthetic texture. Independent review flagged overloaded blue, unclear marker controls, and mixed local and total counts. Split the keys, use separate colors for marked material and the two kinds of differences, and clarify the scope of the pulse choices. Rerendered 811, 401 and 709 at the same cuts and both display themes for 811. A second reviewer found no blocking ambiguity. A single boundary pixel can be hard to spot. All 576 pairs of sections summed to their measured regional counts in the interactive check.

**Spatial forecast.** Before computing any cell prediction accuracy, use the five archived controls per stone to superpose the changes in the 8-bit smoothed occupancy field at each stage. Take the first crossing of 128. Compare each multi-interruption history to the untreated parent schedule. Separately score timing-only changes in shared new solid and changes of final occupancy. Use positive-class precision, recall and F1. Compare to copying the earliest or last active isolated trajectory. All three methods see only controls. Keep all 44 cases at 0.30 mm. This is a retrospective test, since their true aggregate responses have already been examined. Record any nonmonotone predicted paths.

## Run 12. Locate the missing layer

On the 44 archived combinations the spatial sum located 11,328 of 12,869 timing changes with 955 false alarms. Final occupancy was harder, with 2,875 of 4,979 changes located. Timing F1 was 0.901 for the sum, 0.763 for the first isolated intervention and 0.222 for the last. Seventeen of 1,140,480 predicted trajectories recrossed. Keep the first crossing as specified.

**Freeze the prospective check.** Four unused seeds 1229, 1301, 1409 and 1511, same quadrant order, sixteen most negative transport scores and 0.30 mm grid. Use the identical predictors, five calibration runs per seed. Write and hash the 44 volume predictions and the three sets of cell maps before any combined simulations. Report the pooled timing F1 against copying either isolated response, along with positive-class precision and recall. Expect timing F1 above 0.80 and higher than either copy. Check final-state results separately. Keep the same four cumulative dose checks. Report any failures.

All 20 calibration histories passed the dose check. The frozen SHA-256 of prospective.sha256 is `e4c90a0bcb0c8bd1c1c350079ae0a243c4cb13e5ea2b238519ae874529cc698d`. There are 12 predicted recrossings before observing the combined histories. The mask plans and volume and timing estimates are included in this manifest.

## Run 13. Check the frozen maps on four new stones

All 44 new trajectories passed, with maximum cumulative error below 0.150 mm³ across all 64 runs. Timing F1 was 0.894 versus 0.773 and 0.201. Final occupancy F1 was 0.741 versus 0.391 and 0.484. The regional total had a mean absolute error of 0.643 mm³ versus 1.850 without delayed responses and 1.820 for no change. The no-change total won on 1409. Every saved digest matched.

A retrospective choice among six two-pulse schedules per stone found that starting early always produced the most timing shifts. The corresponding cost in final-state changes was not consistent across stones. The stored maps guessed the sign of that cost in three of four early versus late comparisons. See [the derivation, numerical results and replay steps](MEMORY.md).
