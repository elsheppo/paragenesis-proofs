# Which small passages can steer a whole stone?

**Before growing the next layer, choose a part of the stone where more or less mineral should land.** One calculation follows the incoming supply. Another asks how likely material at each site is to reach the chosen region. Together they ranked about 1,900 possible flow restrictions per stone.

[Derivation and proof](MATH.md) · [Experiment log](FINDINGS.md) · [Exact network checks](checks.py)

**[How much of its history does a stone need to remember?](MEMORY.md)** Five growth runs per stone predicted the locations of timing changes in eleven other schedules. On four new stones the method found 88.1% of those changes. It found 64.1% of changes in final occupancy. The study derives a condition for certifying a prediction and tests how many distinct marks are needed to reveal the history in a cut.

## A decision an artist can make

In the local Paragenesis model, stone 401 sent 20.53% of its next deposit to the upper right quarter. Restricting transport at 16 deliberately chosen sites lowered that share to 18.05%. Choosing 16 different sites raised it to 21.14%. Restricting all 468 low-ranked sites together shifted the result by 0.055 percentage points.

These are measurements of modeled growth. A region with more mineral might look better or worse. The recipe must still earn its place under the saw and the light.

## Transfer to a finer grid

The predictor chose the edits at 0.30 mm. Each plan was replayed at 0.15 mm without another search. The target extends through the depth of the pocket. Changes are in percentage points of the new deposit relative to each finer unedited control.

| Seed and target in XY | Original share | 16 sites for more | 16 sites for less | Lowest quarter together |
| --- | ---: | ---: | ---: | ---: |
| 401 upper right | 20.534% | +0.607 | −2.488 | +0.055 (468) |
| 503 upper left | 43.736% | +1.436 | −1.712 | +0.154 (469) |
| 607 lower right | 27.633% | +1.101 | −0.734 | +0.162 (471) |
| 709 lower left | 5.208% | +0.178 | −0.519 | −0.012 (475) |

All eight targeted directions held for both the share and the actual regional volume. The fine effects on share were 20–37% smaller than the coarse effects. The two spacings give a transfer test, without establishing convergence. The four seed and target pairs share a pocket generator and feed layout. Each target was tested with one seed.

## Comparison with simpler rules

The first trials used one development seed, then four fresh seeds and a fixed upper right target. The signed score got the direction right in 32 of 36 selected single-site growth replays. It underestimated the strongest shifts. Ranking by flow alone picked the same leading site on all four stones and bounded the bottom quarter more tightly. For a user who only wants a place to look, flow is a useful baseline.

For steering, the sign matters. The next four cases compared the two directed plans, the highest-flow sites, a uniform random sample, and the low-ranked quarter. The first four plans had the same budget of 16 restrictions. These changes refer to the 0.30 mm moving simulations.

| Seed | More | Less | High flow | Random | Low quarter |
| --- | ---: | ---: | ---: | ---: | ---: |
| 401 | +0.780 | −3.212 | −2.107 | +0.001 | +0.079 |
| 503 | +1.995 | −2.150 | +0.457 | −0.031 | +0.210 |
| 607 | +1.621 | −1.165 | +1.421 | +0.111 | +0.212 |
| 709 | +0.235 | −0.662 | +0.057 | −0.053 | −0.014 |

The high-flow plan has no way to specify the direction. Compared with each equal-count control, the directed selections gave a larger shift toward the requested goal in all eight cases. Only one random control was drawn per case. None of this establishes a global optimum.

## What the proof guarantees

With fixed wall absorption, a common feed and a symmetric transport graph, two additional solves bound any combination of partial restrictions in a chosen group. In the first four test cases, the computed change for the lowest-scoring quarter was bounded within ±0.322 points even with up to 90% loss at each site. The lowest half exceeded the 0.5 point tolerance in the bound. That larger group remains unresolved.

The proof applies to the static model. The reported bounds use floating-point solves without interval rounding. Six of the 20 moving results in the second comparison fell outside the corresponding static interval, including five targeted plans. Multiple growth steps change the geometry. The dynamic solver also uses a different rule to translate flux into motion. Recompute sensitivities after growth or chemistry changes.

## Method

- Start from an 18 × 21.6 × 7.2 mm pocket with no prior pulse. Use one 90 mm³ pulse, reaction length 1.15 mm, capillary length 0.22 mm, eight requested steps and no bath recharge. Hold the material label fixed. The result is a share of net new solid computed by the engine's smoothed occupancy integral.
- A site is a thin, x-normal square, 1.8 × 1.8 mm. Crossing fluid links lose 90% of their conductance in either direction. The experiment changes transport only. These virtual membranes lack thickness, absorption and optical effects of their own. This does not test 20 µm geometry.
- For ranking, use the initial pocket, its feeder mask and 18-neighbor Robin wall weights. Merge feed nodes into one unit source. Ignore outer ghost links. The moving calculation uses the original copied boundaries, curvature, kinetic texture, velocity extension, adaptive steps and reinitialization. It continues to apply each chosen restriction as fluid sites become solid.
- Score patches with at least 30 active links and nonzero flow above the stated numerical floor in [predict.rs](predict.rs). The group ranking sums signed first-order terms before taking magnitude. The leading positive and negative groups are chosen separately. The nominal unedited simulation matched the archived release library exactly on the coarse validation runs.
- The two graph solves and ranking took roughly 0.42–0.44 seconds per steering case on this Mac. That excludes initial geometry, the engine's unused diagnostic solve, I/O, validation and rendering. The screen uses no growth trajectories. Each changed trajectory was run afterward to check a selected plan. No end-to-end production speedup has been measured.

## Replay

`python3 checks.py` runs completely standalone using only the Python standard library and verifies the paired-gate counterexample and 11,664 rational configurations across 16 networks. The archived 3D moving-boundary PDE replay logs referenced by the secondary report scripts (`report.py`, `steer_report.py`, `transfer_report.py`) reside in external storage and are not bundled in this public repository.

~~~sh
python3 checks.py
python3 report.py
python3 steer_report.py
python3 transfer_report.py
~~~

The first command needs only the standard library. The others read the archived choices and measurements. [build.py](build.py) verifies the two input hashes before extracting an instrumented copy of the engine. Access to the original release dependency directory is required to rebuild. The bundled executables in the private vault can also run locally on Apple Silicon. Reproducing the whole study writes fresh measurement files, so save a copy of the vault study directory first if retaining the original timings.

~~~sh
deps=/path/to/matching/engines/paragenesis/target/release/deps
python3 build.py "$deps"
python3 build.py "$deps" --fine
python3 screen.py screen 142 311 587 929 1201
python3 screen.py replay 142 311 587 929 1201
python3 groups.py 311 587 929 1201
python3 steer.py plan
python3 steer.py run
python3 transfer.py
~~~

Archived raw steering measurements (external storage, not bundled) include the full candidate tables, selected site identifiers, checksums and observed results at both resolutions. The score and response columns are fractions. The report scripts convert them to percentage points. The study does not change the production engine or expose a live editing tool.
