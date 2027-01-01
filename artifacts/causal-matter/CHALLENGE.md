# Frozen moving-solver challenge

**20 of 20 in-domain cases passed.** The largest normalized error was 2.774e-7 in downstream B, in a single lane with only 0.002763 reaching B. All six extrapolations also passed the 0.001 target. The adversarial replay found a separate limitation. Two seeds can produce the same history and different material at the same point. A separately stored archive pin caught this substitution in the follow-up.

## Reproduce

From this crate on Rust 1.95.0, run

```sh
cargo +1.95.0 run --release --offline --example challenge
```

The [fixture](examples/challenge.rs) fixes all 26 inputs and prints the tables below. It exits nonzero for a failed case. These are intentionally selected boundary cases and controls. Their pass rate does not estimate a population success rate.

The first run used the solver at `fb40e0a` with local bridge and section work in progress. The SHA-256 of `src/history.rs` was `dc08e133a7f4a2ac8ad6197b42effb6dc8143161fb5cc838e1e0d55eca27a0bd`. The tables preserve that run, before archive pins. The follow-up used `493ae69` with the pin assertions in the example. Every row matched the first run at printed precision on aarch64-apple-darwin. No solver parameters were fitted.

### Inputs

The trial number indexes `trials()` from zero. Seeded trials use `Engine::grow(20261213 + index)`. Cases 01–08, 19 and 23 call `Engine::conditioned` with the two fast counts printed in their row. The oracle gets a Boolean per lane in actual lane order from the tape seed and counts. This holds the realization fixed while testing the integration. It cannot independently validate the distribution of the branch generator.

In the table below, L and d are the two lengths and depths, n the two lane counts, g and w the original and switch gaps, ℓ the initial, fast and slow laws, and s and b the supply and sink. All geometric dimensions are in µm. The code specifies complete values by applying one set of overrides to the named base.

| Base | L | d | n | g, w | ℓ | s, b |
|:--|:--|:--|:--|:--|:--|:--|
| Default | 30,24 | 1,1 | 8,8 | 15,11 | 15,3,35 | 4,2 |
| Edge | 15,60 | 1,1 | 5,3 | 15,11 | 2,2,100 | 4,2 |
| Twin | 37,37 | 1,1 | 9,9 | 15,11 | 15,3,35 | 4,2 |
| Scarce | 60,15 | 1,1 | 13,7 | 15,11 | 100,2,100 | 4,2 |

| Case | Base | Overrides |
|:--|:--|:--|
| 00 | Edge | none |
| 01 | Edge | n = 0,1 |
| 02 | Twin | none |
| 03 | Twin | L = 37,37.000000001 |
| 04, 05 | Scarce | n = 1,0 |
| 06 | Scarce | n = 31,17 |
| 07 | Scarce | d = 2,0.1 |
| 08 | Scarce | d = 0.1,2 |
| 09 | Twin | ℓ = 30,29.999999,30 |
| 10 | Scarce | w = 14.99999 |
| 11 | Edge | w = 0.01 |
| 12 | Edge | w = 14.5 and ℓ = 100,2,100 |
| 13 | Edge | s,b = 0.25,8 |
| 14 | Scarce | s,b = 8,0.1 |
| 15 | Scarce | s,b = 12,16 |
| 16 | Edge | d = 0.02,3 and n = 1,19 |
| 17 | Default | L = 51.2,18.7 and n = 47,1 |
| 18 | Default | L = 28.125,33.75 · d = 0.7,1.3 · n = 11,17 · w = 7.25 · ℓ = 9.5,3.25,46.8 · s,b = 2.7,0.37 |
| 19 | Default | L = 60,60 and n = 21,33 and w = 10 and ℓ = 2,2,5 |
| 20 | Edge | g,w = 1,0.75 |
| 21 | Edge | g,w = 90,47 |
| 22 | Scarce | L = 2,4 |
| 23 | Edge | L = 120,180 and n = 3,1 |
| 24 | Edge | ℓ = 0.25,0.1,5 |
| 25 | Scarce | ℓ = 120,150,300 |

## Error measures and controls

The moving solver uses the default 256 nodes, 64 modes and 12 panels. The explicit-lane reference uses independent finite-volume response tables at resolution 256 with 512 nodes per branch. Its physical-time RK4 step is bounded by the smaller of 0.5 and the first seal time divided by 512. FV drift is the largest of the same four errors for a 128/256 reference with twice that step relative to 256/512. This diagnostic measures sensitivity to refinement. It cannot bound the true error.

* **Seal** is the maximum absolute time difference across active slots divided by each slot’s own reference seal time. Inactive slots must have zero seal time. First and last seal times must equal the active extrema.
* **Feed** and **B** are absolute differences divided by the corresponding reference values. **Band/B** is the largest absolute difference across the four delivered amounts divided by total reference B. All four must be strictly below 0.001. No denominator floor hides a small B. A small absolute error in a faint band can still be a large fraction of that band.
* **Replay** is the maximum normalized defect for concentration bounds, nonnegative widths, one-way closure, monotone time, exposure, deposited volume and downstream delivery, seal closure, clock inversion, mass balance, band accounting and section coverage. The checks use natural scales of one for fractions, gap for widths, end time for time and exposure, initial volume for wall deposition, total B for downstream mass and feed for whole-system balance. Samples cover 257 uniform times and each event and band edge with offsets of zero and ±1e-10 of the end time, clipped to the episode. The follow-up also scanned the stored adjacent events. No negative values or backward steps were observed in that scan or the sampled frames.
* **Mirror** reports the maximum normalized deviation after exchanging bundle lengths, depths, counts and fast counts and mapping their slots back. The test compares the four summary metrics, widths, concentrations and cumulative wall and B. Both replay and mirror must be at most 1e-9.
* **Checks** covers exact restoration of tapes, sampled frames, lane assignments and whole-section mixtures, agreement of counts and seal slots, and rejection of six individually altered fields. At 37% and 100% of run time each section is compared with a direct lane sum. Both sides of layers thicker than 1e-7 of the gap are probed at their midpoint. These tests share the public lane selector and concern axial sections only.

## Original results

### Gap 15 µm, lengths 15–60 µm, all ℓ from 2 to 100 µm

| Case | fast | FV B | seal | feed | B | band/B | FV drift | replay | mirror | checks | result |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| 00 corners | 4/2 | 6.259e1 | 7.028e-9 | 5.398e-11 | 1.023e-9 | 3.091e-9 | 8.09e-8 | 2.36e-13 | 2.96e-16 | true | pass |
| 01 trace | 0/1 | 2.763e-3 | 7.042e-9 | 8.439e-13 | 2.774e-7 | 1.967e-7 | 8.87e-7 | 5.89e-13 | 0.00e0 | true | pass |
| 02 twins | 2/2 | 2.966e1 | 5.732e-10 | 7.936e-11 | 3.049e-9 | 2.940e-9 | 6.85e-9 | 6.82e-13 | 0.00e0 | true | pass |
| 03 near tie | 2/2 | 2.966e1 | 5.732e-10 | 7.936e-11 | 3.049e-9 | 2.940e-9 | 6.85e-9 | 6.82e-13 | 4.74e-16 | true | pass |
| 04 single slow | 0/0 | 8.111e1 | 1.298e-10 | 1.694e-9 | 2.049e-8 | 2.054e-8 | 6.97e-12 | 7.96e-13 | 0.00e0 | true | pass |
| 05 single fast | 1/0 | 4.385e1 | 1.397e-9 | 8.440e-12 | 1.819e-10 | 9.019e-11 | 1.58e-8 | 4.14e-13 | 0.00e0 | true | pass |
| 06 one rogue | 30/0 | 3.878e2 | 1.443e-9 | 9.575e-11 | 3.736e-10 | 3.752e-10 | 1.62e-8 | 7.63e-13 | 4.74e-16 | true | pass |
| 07 all fast | 13/7 | 8.767e1 | 1.185e-9 | 3.141e-12 | 6.926e-11 | 9.422e-11 | 1.34e-8 | 7.11e-13 | 0.00e0 | true | pass |
| 08 all slow | 0/0 | 6.299e2 | 3.572e-10 | 1.272e-9 | 2.363e-9 | 2.385e-9 | 4.26e-11 | 3.59e-13 | 0.00e0 | true | pass |
| 09 close laws | 5/5 | 4.790e1 | 7.761e-11 | 2.985e-10 | 7.216e-9 | 7.179e-9 | 6.15e-11 | 4.57e-13 | 0.00e0 | true | pass |
| 10 early | 9/4 | 2.103e2 | 7.408e-9 | 2.350e-10 | 1.492e-9 | 2.895e-9 | 8.51e-8 | 5.07e-13 | 8.29e-16 | true | pass |
| 11 late | 1/3 | 2.449e0 | 6.533e-9 | 1.039e-10 | 4.786e-8 | 4.581e-8 | 5.56e-7 | 5.09e-13 | 4.14e-16 | true | pass |
| 12 just open | 2/2 | 2.776e2 | 6.299e-9 | 1.238e-11 | 6.240e-11 | 1.357e-9 | 7.23e-8 | 4.79e-13 | 4.74e-16 | true | pass |
| 13 starved | 2/1 | 2.240e2 | 6.198e-9 | 5.995e-11 | 3.611e-10 | 1.183e-9 | 7.02e-8 | 3.76e-13 | 1.07e-15 | true | pass |
| 14 weak drain | 4/0 | 4.400e1 | 1.768e-9 | 3.916e-11 | 1.040e-9 | 6.964e-10 | 1.98e-8 | 8.88e-13 | 4.14e-16 | true | pass |
| 15 strong drain | 7/2 | 6.170e2 | 1.611e-9 | 4.836e-11 | 1.366e-10 | 1.732e-10 | 1.82e-8 | 5.58e-13 | 2.66e-16 | true | pass |
| 16 depth skew | 1/6 | 5.353e1 | 5.896e-9 | 1.029e-10 | 5.301e-9 | 4.287e-9 | 6.80e-8 | 8.46e-13 | 1.24e-15 | true | pass |
| 17 count skew | 27/1 | 1.919e1 | 5.420e-10 | 6.853e-12 | 3.820e-10 | 1.637e-10 | 6.59e-9 | 2.96e-13 | 4.74e-16 | true | pass |
| 18 odd | 5/8 | 7.279e0 | 1.131e-10 | 2.108e-12 | 2.785e-10 | 1.686e-10 | 1.33e-9 | 7.25e-13 | 4.44e-16 | true | pass |
| 19 sparse fast | 1/1 | 6.716e-3 | 5.986e-9 | 8.307e-13 | 2.231e-7 | 8.115e-8 | 4.80e-7 | 6.21e-13 | 3.79e-16 | true | pass |

The largest seal error occurred at an almost immediate branch change in case 10. Case 04 had the largest feed error. Case 01 dominated both B and band/B. Its FV drift exceeded the observed solver discrepancy. The figures measure agreement at a specified discretization.

### Extrapolations

| Case | fast | FV B | seal | feed | B | band/B | FV drift | replay | mirror | checks | result |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| 20 X thin | 4/1 | 1.367e-1 | 2.945e-12 | 4.195e-13 | 2.325e-10 | 5.083e-10 | 2.53e-10 | 7.65e-13 | 3.33e-16 | true | pass |
| 21 X wide | 1/1 | 2.381e3 | 1.935e-6 | 1.570e-7 | 6.021e-7 | 2.121e-7 | 1.69e-5 | 3.76e-13 | 3.95e-16 | true | pass |
| 22 X stub | 6/4 | 1.028e3 | 1.485e-7 | 5.931e-7 | 6.456e-7 | 6.454e-7 | 5.44e-8 | 3.91e-13 | 3.16e-16 | true | pass |
| 23 X long | 3/1 | 8.393e-8 | 6.623e-9 | 4.446e-15 | 4.238e-6 | 2.033e-6 | 1.41e-6 | 4.80e-13 | 0.00e0 | true | pass |
| 24 X reactive | 4/0 | 9.214e-1 | 1.543e-5 | 1.794e-8 | 2.196e-5 | 4.163e-5 | 2.96e-4 | 9.45e-13 | 4.74e-16 | true | pass |
| 25 X inert | 5/4 | 8.595e2 | 3.134e-10 | 2.678e-9 | 6.184e-9 | 6.187e-9 | 8.88e-11 | 8.32e-13 | 2.96e-16 | true | pass |

Case 24 triggered a second refinement because FV drift exceeded 5e-5. At resolution 512, 1024 table nodes and half the primary step, the four solver discrepancies were 1.101e-6, 1.362e-9, 1.665e-6 and 3.237e-6. The maximum change from the primary oracle was 3.839e-5. The original 4.163e-5 band/B entry remains in the table. These six results cover the specific outliers tested.

## Provenance counterexample and follow-up

In case 00, changing only the serialized seed from **20261213** to **20261249** preserved the fast counts **4,2** and the summary exactly. Plain `restore` accepted the substitute. At final seal, local point **[7.5, 0.0375, 0.5]** in bundle 0, lane 2 changed from age band **3** to **4**. Consistent aggregate histories alone cannot identify the original lane pattern.

In the follow-up, `restore_pinned` accepted both canonical archives under their own pins. It rejected each under the other's pin and rejected the seed edit under the original pin. All 26 original archives restored with the correct pin and failed after flipping one bit of the pin. Both restore paths rejected edits to sink, accuracy, event wall, summary B, branch count and version. The pin must be kept separately in a trusted record. Someone able to replace both bytes and pin can substitute a different valid realization.

## Subsequent version-two replay

After the frozen comparison a separate review found numerical failures on coplanar queries and a negative uptake outside the original mode range. The section now uses one half-open owner convention and measures fractional edge lengths in physical space. The spectral sum increases its mode count when the requested floor is too low. That change exposed a mirror failure at an exact kinetics switch in case 24. The implementation now sums each bundle first so exchanging bundles preserves both event times bit for bit.

The original results above remain the first challenge record. In the version-two rerun, all 26 cases passed, the mirror column was zero throughout, and the largest extrapolation discrepancy was 4.285e−5 for band/B in case 24. The additional untouched [holdout](examples/holdout.rs) used 32 new seeds and continuous parameters. Its first run gave maximum relative error 1.103e−8 on seals, 1.964e−7 on B, 5.208e−8 on feed and 1.966e−7 on band/B. Every new coplanar and one-float-wide footprint check passed. This is a test suite, without a probability guarantee on untested parameters.
