# Resolving the first reactive panel

A disagreement with the independently sampled Robin walk exposed a local
error in the original boundary element trace. On the fast wall of the
seed 0 equal-depth run at t = 12 the first panel midpoint is
(0.014652849424095338, 4.9132683549506915) µm. The 256-panel trace gives
**0.66319525** there. The walk gives **0.66100095** with estimated sampling
standard error **0.00001933**. Refining the boundary solve on the same
polygon brings the value to **0.66099537**, within 0.29 sampling standard
errors of the walk.

## Reproduce

```sh
cargo +1.95.0 run --release --offline --example nonplanar -- --corner
cargo +1.95.0 test --release --offline --example nonplanar
mkdir -p out
cargo +1.95.0 run --release --offline --example nonplanar -- --profile > out/nonplanar-profile.tsv
cargo +1.95.0 run --release --offline --example profile_walk -- out/nonplanar-profile.tsv 16777216 4 53517 corner
```

The first command grows the same profile as `--profile` once, then freezes
the vertices, reaction length 3 µm and both port concentrations
(0.681287177331301, 0.01657134542028639). Each new point splits an existing
straight edge by linear interpolation. The odd number of subpanels on the
first edge keeps a collocation point at the original midpoint. Its coordinates
are checked to 1e−14 µm. The unit test checks preservation of original
vertices, collinearity, area and midpoint. Both mirrored walls share the
refinement.

| First edge splits | Panels per half-port | Upper wall panels | Concentration |
|---:|---:|---:|---:|
| 1 | 64 | 256 | 0.663195246 |
| 3 | 80 | 258 | 0.661708756 |
| 9 | 96 | 266 | 0.661186447 |
| 27 | 128 | 294 | 0.661042962 |
| 81 | 160 | 386 | 0.661005635 |
| 243 | 192 | 678 | 0.660995372 |

The wall refinement tapers with distance. For first-edge split count q,
edge 1 gets q/3, edges 2–3 get q/9, edges 4–7 get q/27 and so on, with
a minimum of one panel per edge. The TSV column `extent` caps the number
of original edges eligible for splitting. `spread` multiplies the size of
each group after the first edge. Port panels retain the quadratic grading
toward the mixed corner from [the moving-wall experiment](NONPLANAR.md).

## Controls and limits

* Raising only the half-port count from 64 to 320 on the original wall
  gives 0.663285165. Resolving the wall itself is crucial.
* At q = 243, raising the half-port count from 192 to 320 changes the
  result by 5.60e−7. Doubling the spread changes it by 2.15e−6.
* Restricting the fine solve to the first four original edges left a
  2.13e−5 discrepancy against the broader refinement. Extending that
  region to eight edges reduced it to 5.24e−6. The main result permits
  32 edges, of which 16 actually split.
* The walk command compares with the original TSV trace. Its printed
  z-score uses that coarser value. Comparing its mean with the q = 243
  solve uses the identical point and boundary data.

This diagnoses the field evaluation on one frozen polygon. Refining the
growth trajectory itself changes the location of the wall and the supplied
concentrations. The experiment does not bound that separate error, the
bias of the walk's finite boundary steps, or the error at pinch-off.
