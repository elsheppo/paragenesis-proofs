# Can a younger crystal change an older ledger?

For the current first-formation study see [How much work can we avoid?](SKIP.md) and [the observed-flux proof](CARRY.md). The [governed decisions](climb.tsv) include both retained and unsuccessful methods.

This is the first study, which assumes exchangeable lanes. [The second study](INTERACTION.md) replaces those lanes with a shared moving 3D domain. It tests whether an entire set of possible continuations agrees on the next event.

Hypothesis. In a two-reservoir slit network with well-mixed ports, fast surface redistribution and exchangeable parallel lanes, the number of lanes changing kinetics at each aperture threshold suffices to evolve both reservoirs. A cut can reveal the lane assignments later under the conditional law. This is a deliberately restricted test of the causal claim.

Baseline. Independent cell-centred finite volumes for diffusion and a full physical-time evolution of individual lanes. Controls include a blocked passage with numerically indistinguishable transmission from an open one, scalar wall homogenization near a rough surface, and a single stochastic passage with two possible seal times.

## Gates before running the moving comparison

* Use 4,096 paired seeds. Check all present seal times, integrated supply, downstream deposition and four deposition intervals. Require maximum normalized error below 0.001 per observable (normalize intervals by total downstream uptake), relative mass imbalance below 0.0001, zero mismatches of the first sealing class when separable. Measure full costs and discretization sensitivity.
* Validate the conditional sampler independently of transport. Check distribution, shared counts, arbitrary query order, serialized restarts and thread schedules. Require bit-identical reads on the same build.
* Check moving mesh-free walks against an independent physical calculation. Record uncertainty and biases. Test near and far wall screening. Preserve failures.
* Freeze the integrated candidate before a fresh adversarial batch. Disclose numerical and modeling limits. A working restricted mechanism is the target. General crystal growth remains an open question.

## Iterations

The append-only [decision log](climb.tsv) is the iteration record. Each entry gives a change, command, result, diagnosis and next action, with the parent commit and SHA-256 of current sources including in-flight parallel work. Run `python3 govern.py` to verify the hash chain. Git checkpoints anchor it against truncation. Generated data go in ignored `out/`.

## What survived the climb

**The variable to store is the response of each physically interchangeable group.** For identical lanes that share both ports, have the same reaction law and do not exchange material laterally, it is enough to store total depth by class. The order of those lanes can remain unresolved. Each class contributes its depth times its two-port response. Solving the reservoirs gives the same forcing to every member, so equality persists through the next deterministic growth step. The [derivation](THEORY.md) shows why the argument survives moving walls.

A single slit illustrates the cost of guessing. The fast branch seals at time 478.13 and deposits 9.31 in B. The slow one seals at 1107.83 and deposits 38.19. Both are supported outcomes. Their average seal time is absent from this binary model. The solver samples the consequential branch information during formation. It never forces a later stochastic realization to hit a guessed time.

### Evidence and interpretation

| Test | Observed result | What it establishes |
|---|---|---|
| 16 lanes, all 65,536 binary assignments | 81 count pairs. Worst relative seal error 6.03e−10 and downstream error 9.19e−9. Maximum band error 9.42e−9 of B. No first-seal class mismatches | The reduced calculation matches an independently integrated lane-wise FV calculation for this entire finite support |
| 4,096 random histories | Joint empirical CDF discrepancy 0.01817 for first seal and B on the canonical support. Mean B 44.166 vs exact weighted model mean 43.967 | A distribution check distinct from the paired solver comparison. Conditional sampling also has standalone small-state and correlation tests |
| 26 targeted and 32 subsequent holdout cases | All pass. Worst fresh B relative error 1.97e−7 | New lengths, chemistry, counts, source and sink strengths, mixed cuts and replay. See [challenge record](CHALLENGE.md) |
| Unequal depth, same fast count | Count-only prediction was 56.5% high at t = 12. A second count recovered the correct weight. At first contact the two histories delivered 0.6334 and 1.0311 to B | A particular extra spatial witness affects the downstream ledger. The [local solve](PINCH.md) only followed the first contact |
| Imperfect mixing | A single count had an optimal RMS error of 7.56% of mean uptake. Four port-pair counts reproduced explicit network uptake to 6.25e−17 absolute over 4,096 seeds | Equivalence classes depend on reservoir connectivity and forcing |
| 3D connectivity | Every first touch left a path. All 8,192 first-closed ticks matched the analytic control. In 4,090 of 4,096 pairs the remaining path outlasted the first closure | Conservative promotion works on the prescribed shape family. Topology alone cannot certify prior fluxes |
| Evolved wall, x = 14.65 nm | 16,777,216 walks gave 0.66100095 ± 0.00001933 sampling SE. Original boundary trace 0.66319525. Refined fixed-geometry trace 0.66099537 | An independent walk caught a local discretization error that small mass residuals missed |
| 12,288 order-sensitive reads | Bit-identical samples in reverse and permuted order on 1, 3 and 9 workers, including archive restarts | Determinism on this build. Coplanar, subpixel and near-seal regressions are included |

The seeded distribution uses discrete ideal fair choices. A 64-bit PRNG cannot enumerate all assignments at very large sizes. Band times are prescribed windows, field probes have sampling and boundary errors, and the microgeometry is insulated. The correct next generalization must account for exchange between neighboring growing surfaces. Losing symmetry can require retaining every distinct state.

### Cost

An observed local CPU run for 4,096 default histories took 43 ms for the reduced formation loop and 460 ms for the lane-wise reference after building response tables in 4.9 and 119.8 ms respectively. The default tape is about 1.3 kB as compact JSON. It excludes shared code, response tables, the viewer and any expanded geometry. [The scale sweep](examples/scale.rs) includes bulk revelation and reports counts, paired sample sizes and warm costs. For 131,072 lanes, a representative warm run took 0.0118 ms to form the history, 1.38 ms to materialize all assignments, and 690 ms for explicit time evolution. Three paired solves at this size are a scaling diagnostic. The cost ratio compares two different solvers with replicated kinetics. The fixed-depth scaling sweep is a computational test, and its thinnest lanes have no physical interpretation.

A cleaner like-for-like comparison uses the same local boundary-element solve and the same time stepping on both sides. Two profiles used 514 dense factorizations against 2,056 for eight explicit lanes. This roughly fourfold reduction is the expected benefit of that symmetry. It says nothing about the cost for eight distinct interacting shapes.

### Decision

Keep the conditional allocation, exposure reduction, topology controls and independent field checks as a research benchmark. The static and moving experiments have different scopes. The walk drives the simple moving-plane experiment and independently probes the evolved polygon. Boundary elements drive the nonuniform experiment. Certification in 3D is geometric. The fully coupled 3D free-boundary problem with interacting tips, changes of connectivity and post-seal chemistry remains open.

## Reproduction record

The final local verification ran on a 14-thread Apple silicon CPU with Rust 1.95.0. All **57 release tests** passed including the two extended controls. The separate test profile passed its 55 enabled tests. Formatting, strict all-target Clippy, the independent numerical controls, three pinned cross-process reads and the [browser checks](VISUAL.md) passed. No cloud hardware was allocated. The [one-command check](scripts/verify.py) rebuilds the local outputs. Timing varies between machines and runs.

The suite separates discrete reduction, numerical accuracy, and physical assumptions. Treat the [original adversarial set](CHALLENGE.md) as regression fixtures after the repairs. Use a fresh set for future claims. Keep the logged negative results when comparing new algorithms.
