# Which throat closes first under local growth?

Two eight-lane samples start with the same 15 µm aperture and the same six fast lanes by count. The first four lanes have three times the depth of the last four. At first contact, the predicted downstream volumes differ by a factor of about **1.63**. The slower lanes still provide passage.

| Seed | Fast depth fraction | Contact time | B volume at contact | Remaining bypass width | Absolute mass residual / supply |
|---:|---:|---:|---:|---:|---:|
| 0 | 0.875 | 32.48425 | 0.63342 | 13.7143 µm | 1.91e−5 |
| 5 | 0.750 | 31.80192 | 1.03106 | 13.7143 µm | 1.88e−5 |

These are two selected cases. The calculation uses 128 wall panels, grading 0.9375, and 512 midpoint steps per 12 model time units. The relative mass residual uses the independently measured inlet current, panel wall volume and deposited amount. The sharp comparison between cases persists under refinement. The last digits are numerical diagnostics.

## Mechanics and verification

The [local-growth control](NONPLANAR.md) provides a two-column boundary integral solve on the moving, mirror-symmetric aperture. This experiment starts afresh and follows the same class laws, with one explicit change at the feed boundary. We assume an inlet extending flat into its reservoir. At its edge we set the inward speed to the **Dirichlet concentration** divided by the reaction length. The adjoining node receives the rest of that panel’s uptake with trapezoidal weights, preserving integrated volume. This is a boundary kinematic assumption. A different moving contact angle or a replenished interior could change the answer.

The cumulative inlet exposure is the integral of c_A over time. The fast inlet reaches zero at exposure 15 × 3 / 2 = 22.5. At that instant the slow aperture is 15 − 2 × 22.5 / 35 = 13.7142857 µm. The driver checks these identities against independently integrated feed and the actual minimum remaining width. The time integrator tests the first zero of all vertices in a trial, with a midpoint inside the domain. Its last increment is clipped to the first zero of the linear segment. At a zero inlet no degenerate boundary panels are assembled.

This event disconnects an entire fast lane from A in the extruded geometry. The chamber beyond that inlet remains fluid. The experiment stops at the event. Continuing afterward would require a one-port model for trapped or partially fed pockets. In an open 3D chamber, a point of contact could leave a path around it, as [the topology control](TOPOLOGY.md) demonstrates.

### What had to be resolved before inspection?

The total fast count K and fast count J in the first four lanes give total fast depth (K + 2J) / 16. The solve evolves one nonuniform profile for each reaction class. Individual locations are sampled only after that history is complete. At 64 panels, explicitly evolving all eight profiles gave the same first contact times for both seeds. Across both cases the largest absolute difference in B was 3.11e−15, and the maximum discrepancy in final width queried in reverse order was 6.40e−14 µm. This tests a reduction of the same discrete dynamics. It cannot measure physical error in the shared dynamics.

## Why the first attempt was held

Setting the endpoint speed from the nearest panel average delays contact. With grading 0.75 and seed 0 the average gave first times of 35.535, 34.159 and 33.403 at 64, 128 and 256 panels. Halving the timestep at 128 panels changed contact time by only 0.00062. The spatial trend is much larger.

Using the boundary trace instead yielded 32.550, 32.508 and 32.487 at the same resolutions. At 128 panels increasing the grading from 0.9375 to 0.96875 and halving the step changed time by at most 0.00090 and B by at most 0.000033 across the two seeds. These are convergence checks, without a continuum error guarantee. The fixed-polygon [corner check](CORNER.md) isolates concentration error, a different question from how to prescribe endpoint motion.

## Reproduce

The first command includes both explicit comparisons, the temporal and spatial convergence sweeps, the inlet exposure check, and a mass gate. The optional single-run arguments are wall panels, steps per 12 time units, seed, grading and endpoint rule. Select a seed containing both classes.

```sh
cargo +1.95.0 run --offline --release --locked --example nonplanar -- --pinch
cargo +1.95.0 run --offline --release --locked --example nonplanar -- --pinch 128 1024 0 .96875 trace
cargo +1.95.0 run --offline --release --locked --example nonplanar -- --pinch 256 256 0 .75 average
```
