# When a global fast count loses information

With 64 fast lanes among 128, moving all fast lanes from the two stations nearest the strongest supply to the other two changes downstream uptake from **0.01250350 to 0.04581214**. Perfectly mixing both ports gives 0.03051153 for either placement. **One fast count per pair of shared endpoints** recovers all nodal concentrations and uptake for this frozen network.

Run locally from the crate directory.

```sh
cargo +1.95.0 run --release --locked --offline --example manifold
```

## What changes along the manifold

There are four stations along z. Each has a supply-side node A and a sink-side node B connected by 32 parallel lanes. The A nodes form a chain with conductance 0.12 per adjacent edge. The B chain has conductance 0.08. The respective local conductances to baths at concentrations 1 and 0 are

```text
station      0     1     2     3
supply     3.20  0.55  0.20  0.05
sink       1.15  0.60  0.20  0.05
```

Every lane has fixed length 30 µm, width 9 µm, and 1/128 of the total unit depth. The two possible reaction lengths are 3 µm (fast) and 35 µm (slow) everywhere. Both network solvers share the finite-volume coefficients from `reference::refined(..., 2048)`. Each lane contributes the symmetric two-port matrix with diagonal `g+a` and off-diagonal `-g`, scaled by its depth. Downstream uptake J is the sum of sink conductance times B concentration over stations.

The only difference between the two columns below is the placement of the fast lanes. The multiplier scales both lateral conductances together.

| Multiplier | Fast counts (32,32,0,0) | Fast counts (0,0,32,32) |
| ---: | ---: | ---: |
| 0.1 | 0.01226772 | 0.04763603 |
| 1 | 0.01250350 | 0.04581214 |
| 10 | 0.01841492 | 0.03914382 |
| 1,000 | 0.03020893 | 0.03070639 |
| Perfect mixing | 0.03051153 | 0.03051153 |

Even retaining one count for stations 0 and 1 together and one for 2 and 3 together loses information. At multiplier 1, assignments (32,0,32,0) and (0,32,0,32) give 0.02065668 and 0.03474620 despite identical pair counts. These deliberately extreme placements establish nonuniqueness. The next calculation measures typical error under a specified probability law.

## Best possible prediction from the stored counts

Assume independent fair binary labels. For each station, the probability of k fast lanes is `choose(32,k) / 2^32`. The example enumerates all 33⁴ = 1,185,921 vectors of four counts and weights each by the product of these probabilities. At multiplier 1 the mean J is 0.0217645708 with standard deviation 0.0028688479.

For any stored statistic K, the conditional mean minimizes expected squared error. Even this estimator leaves a root mean squared error of `sqrt(E[Var(J | K)])`. The table reports that lower bound for predictors given only K and the fixed model parameters. A seed that can regenerate hidden counts carries additional information. The last column evaluates the same conditional means against 4,096 seeded, lane-by-lane solutions. Each plus sign means that only the sum of those stations' counts is available.

| Stored counts | Minimum RMS error | RMS / mean J | Seeded RMS error |
| --- | ---: | ---: | ---: |
| 0+1+2+3 | 0.00164479 | 7.557% | 0.00165546 |
| 0+1, 2+3 | 0.00065700 | 3.019% | 0.00065462 |
| 0, 1, 2+3 | 0.00034661 | 1.593% | 0.00034858 |
| 0+1, 2, 3 | 0.00055817 | 2.565% | 0.00055264 |
| 0, 1, 2, 3 | 0 | 0% | below 1e-15 |

## Exact grouping and an optional error budget

At one station, all lanes see the same two concentrations. If k of them are fast, the combined matrix is exactly `k Y_fast + (32-k) Y_slow`. This determines the network equations for every arrangement within the station. Positive supply and sink conductances give a unique solution. At formation, sample the four counts with `birth(seed, station, 32)`. Store them with the seed and allocator version. Resolve lane identities later with `fast` conditioned on the appropriate station count. Computing this exact response requires two per-lane matrices and four counts, with no enumeration of assignments.

For verification the explicit solver resolves each lane, adds its coefficients to an eight-node matrix and uses dense elimination. The count solver uses a separate block tridiagonal elimination along z. Across seeds 0 through 4,095 the largest absolute differences were 8.89e-16 or less for any nodal concentration and 6.25e-17 or less for J. The explicit solver's maximum absolute discrepancy between supply, wall uptake and downstream uptake was 2.36e-15 or less. These figures check network assembly with shared numerical slit coefficients.

For approximate prediction, the example also replays an adaptive reveal. Start with the total. If its conditional standard deviation exceeds the budget, reveal the two pair counts. Choose which pair to split next by minimizing expected remaining variance given those two counts. Continue until the conditional standard deviation falls within budget or all four counts are known. At zero budget a partial state can stop only when it uniquely fixes all four counts.

| Budget as fraction of mean J | Runs retaining 2 counts | 3 counts | 4 counts | Measured RMS / mean J |
| ---: | ---: | ---: | ---: | ---: |
| 3% | 1,360 | 2,736 | 0 | 2.112% |
| 2% | 0 | 4,091 | 5 | 1.600% |
| 1.5% | 0 | 1,168 | 2,928 | 0.765% |
| 0% | 0 | 0 | 4,096 | below 1e-11% |

The budget controls conditional RMS for J. A particular history can exceed it. An approximate conditional mean can conflict with subsequently resolved lanes, so use the exact grouping for a ledger that must replay consistently. The adaptive variance tables are an offline diagnostic whose exhaustive cost grows exponentially in the number of stations.

This experiment is static. Its exactness depends on common endpoints and identical lane matrices within each kinetic class. Distinct port pairs, heterogeneous geometry or unequal reaction laws can require separate groups. Lateral diffusion inside a lane, evolving geometry, and changes of connectivity would require a fresh sufficiency check.
