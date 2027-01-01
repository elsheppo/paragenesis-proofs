# Can a cut leave interacting history unresolved?

The phase-one benchmark depended on repeated, insulated lanes. This round starts from a shared, asymmetric 3D fluid volume. A precipitating surface can shield its neighbors, terminate a bypass, isolate a finite inventory and change the next deposit. The full spatial solve is a reference. Replaying everything from a seed would only demonstrate determinism.

## Targets before comparison

* A genuinely 3D shared transport solve with at least two distinct interacting families. Demonstrate competition by an intervention. Count tips, bifurcations in space and inter-grain contacts separately from loss of the last fluid path. Keep unsealed outcomes.
* Follow finite, nonnegative inventories through isolation. Report independent integrated mass residual including captured mineral and occluded solution. Require normalized residual below 1e-6 and downstream invariance under a post-isolation supply intervention. Show a positive pre-isolation response as a control.
* Separate mechanisms of compression. Check the same history under a partial read and a complete evolution. Identify work still paid at formation. Check transfer by port data or a sufficient local state, and include heterogeneous surfaces without any lane permutation symmetry. Measure new hidden cases independently of development inputs.
* Document the resolution and model limits. A numerical 3D benchmark alone cannot establish geological fidelity or unlimited zoom. Establish what can be left out, when it can be left out, and what the viewer must retain.

The chronological record continues in [climb.tsv](climb.tsv) after row 42.

## Result

There is a finite example where we can determine the **earliest possible disagreement** between all compatible microscopic histories. We can also rule out the influence of an entire unseen reactive chamber to a requested accuracy. The [derivation](CUT.md) gives the hypotheses and proofs. [The recorded cases](evidence/challenge3.tsv) include failures to close.

### How much history is observable?

In development body 3, each potential surface has 1,024 subpatches. Fix the first d levels of their kinetic trees everywhere. Each deeper split may vary subject to the [area, mean and support rules](CARPET.md). Require all completions to have identical capture times, locations, grain IDs and parents. The table pairs a lower bound on agreement from the equations with actual alternatives at the first tick where disagreement becomes possible.

| Levels read uniformly | Last tick of guaranteed agreement | First possible difference |
|---:|---:|---|
| 0 or 1 | 7 | Site 1162 at tick 8. One allowed change can move global closure from tick 38 to 37 |
| 2 | 34 | Site 1416 at tick 35. The last path still closes at 37 |
| 3 | 70, the entire horizon | None. All 304 growth events are forced |

In this body three is the **minimum uniform depth** for this event ledger. This statement concerns a family of admissible continuations sharing observations. It does not say another 64-bit hash seed realizes each continuation. The event proof alone leaves uncertainty in the amount deposited. Reading three levels at each exposed site bounds total B deposition to width 0.04154 at every tick. A fourth level narrows that to 0.004984. The full final B uptake is about 300.95 in the model's mass units.

Using the sharp split bounds and priority rule in [reveal.rs](examples/reveal.rs), an absolute width request of 0.20 on this body required 2,432 frontier evaluations, including repeated work. Of 554 exposed sites, 529 stayed at depth 2, 24 reached 3 and one reached 4. At a width request of 0.05 the same start cost 3,808 evaluations. The optimizer uses signed influence to rank reads. A final comparison proof makes the acceptance decision. Extra transport passes can cost more than the saved reads.

### Admissible hidden chambers

A second finding concerns **spatial** omission. A porous membrane exchanges precursor and dissolved monomer with an unbuilt compartment while preventing growth across that interface. We constructed one host certificate at conductance 0.1 before creating any of the four test compartments. Its 295 host events and both seals held in all four explicit replays. Whole-chamber B deposition changed measurably, with every cumulative value inside the same interval of maximum width 0.037682.

| Hidden sites | Hidden growth events | Events by port closure | Explicit evolution, ms |
|---:|---:|---:|---:|
| 936 | 549 | 83 | 80 |
| 4,608 | 2,647 | 79 | 188 |
| 12,288 | 7,477 | 166 | 457 |
| 26,880 | 17,141 | 219 | 1,120 |

The host screen took 146 ms once and read no guest sites. The smallest explicit solve was cheaper. Timings exclude creating the tessellations on both sides and come from a single local release run. The membrane closed at tick 5. Many events occurred after disconnection. The [raw table](evidence/scale3.tsv) separates them. These four tests use different guest populations and sizes. They illustrate one size-independent guarantee, without providing an asymptotic benchmark of arbitrary geometries.

For many alternatives at once, [budget.rs](src/budget.rs) computes a sufficient region of conductances from a host solve and two response fields per mouth. In body 1, the two example mouths individually permit about 0.05655 and 0.0007154. They cannot both spend their individual maxima at once. Three explicitly simulated chambers sharing the two mouths transfer correctly within the joint budget. The simpler direct screen can accept larger couplings for the cost of an additional solve. An unsuccessful test requests more information. It does not prove a particular guest dangerous.

The [single-site guest counterexample](POCKET.md) shows why this matters. The mouth closed at tick 8 in both histories. All 229 events through tick 35 were identical. Changing just one guest surface response shifted the final host seal from 36 to 37. The host retained that difference in its chemical inventory. The omission test refused this case. The lazy constructor in [World::decide](src/certificate.rs) also passes an explicit weak/strong control and follows the intervening inventory after both guest endpoints lose contact.

### What the solver integrates

A [clipped Voronoi tessellation](CELLS.md) of a rectangular body has two chambers connected by openings in a common septum. Fluid volume V, face area A and generator spacing h set the conductances DA/h. The left face exchanges monomer with a time-varying bath. Precursor P has no external supply. Its diffusivity is 0.42 times the monomer diffusivity. It converts to monomer C at rate λ. Time advances by one nondimensional tick with two implicit solves.

$$
[(1+\lambda)V + L^P_t]P_t = V P_{t-1},
$$
$$
[V+F+L_t+\mathrm{diag}(q_t r)]C_t = V C_{t-1}+F b_t+\lambda V P_t .
$$

The [growth rule](src/reactor.rs) gives each grain a crystallographic frame. Neighbor area, rate, habitat and an eighteenth-power angular preference set the capture coefficient q. Uptake at a site is q r C, accumulated while fluid. Every site in contact with growth competes through the same diffusion field. The largest geometric contribution on the capture tick assigns the parent. States update synchronously. Removing a competitor changes events among surviving grains. The benchmark measures branches of the growth tree, without assuming that every branch is a geologically realistic dendrite.

Threshold crossing removes fluid volume from the next solve. The ledger retains all uptake, including the amount beyond threshold during that last tick. Unconverted precursor and mobile monomer remaining in the removed cell are trapped and chemically inactive. Active disconnected fluid continues to react. This is an irreversible capture rule, with no continuous sub-tick event timing or resolved recrystallization. Initial dissolved inventory plus net bath supply must equal remaining dissolved inventory, trapped solution and precipitate. The [independent solver](FLUX.md) reassembles conductances, iterates the local balances separately and checks the downstream budget and interventions. In its post-cut test, both species matched bitwise at 630 downstream cells over 21 ticks despite upstream changes.

Each subpatch within a single site sees a common incident concentration. Moving whole area-rate pairs around within that site is still symmetric. Interactions, spatial shielding, grain competition and changing connectivity are resolved between irregular sites. The main moving solver is a finite-volume discretization. The [continuous walk](FREEWALK.md) tests frozen Dirichlet geometry independently. The [earlier Robin walks](WALK.md) remain separate. None of these experiments establishes convergence of the coupled moving problem to one continuum crystal law.

### Independent checks and paired evidence

* The [main pressure suite](examples/challenge3.rs) compared 1,728 distinct, predeclared cases at tree depth 10 against full enumeration and unconstrained evolution. Each case represents one combination of four body sizes, four anisotropies, four density parameters, three diffusivities, three release rates and three bath schedules. Each combination uses a different seed. Across 443,784 events there was no mismatch of event, parent, grain, route timing, per-site terminal deposition interval or cumulative B interval. Maximum B interval width was 0.011224 against the 0.015 request. Peak normalized mass residual was 1.22 × 10⁻¹¹. These are paired numerical checks using shared dynamics. The separately implemented local solver covers selected cases.
* 1,072 histories lost the last path and 656 retained a path. First contact came earlier in every complete closure. In [case 976](tests/independent.rs), the two labeled routes closed on ticks 30 and 31. A path through both regions survived until tick 32. Its positive clearance lower bound after tick 31 was 0.01583148 in model length units. The separate integrator and the [geometric witness](ROUTES.md) agree. Only the full fluid graph decides global closure.
* One, two and three passes were needed in 1,663, 35 and 30 cases respectively. The certificate charged 13,580,688 frontier evaluations versus 804,176,896 exhaustive leaf responses. These are different operations. The ratio is a count of evaluations, not an elapsed-time speedup.
* [A separate 128-case comparison](tests/selection.rs) tested shallow and deeper starts. Both matched every reference. Starting at depth 2 saved reads in 112 cases. The trade was 453 total passes versus 191 at depth 3. When evaluating a split is cheap, starting deeper can be faster.
* The [addressed reader](READER.md) replays subpatch uptake bounds from sparse exposure histories. On a level-32 tree, 8,192 addressed queries reproduced identical bits in reverse parallel order after dropping the world. Exhaustive leaf bookkeeping was checked separately at depth 8. A reader cannot invent a value after pruning and reports a missing result for that interval.

### Full-population check on Colab

We uploaded only the [standalone CUDA program](scripts/carpet.cu). It visits all kinetic leaves in FP64 and performs reductions in the same tree order as Rust. At depth 12 all 1,768 responses matched direct Rust enumeration bitwise. At depth 26 the G4 and A100 tables agreed byte for byte. At depth 32 the A100 enumerated **7,593,502,179,328 potential leaf responses**, of which 2,379,411,881,984 belong to the 554 exposed sites. Device kernel time was 59.84 seconds. Rust built the certificate from 8,864 frontier evaluations in about 0.14 seconds locally. The two timings include different work on different hardware. CUDA enumerated the response law, while Rust conducted the actual moving-domain replay and the comparison proof.

Body 3 retained all 304 events, both seals at 37 and the B interval at all five depths tested. Eight more seeds at depth 26 also passed. The kinetic radius shrinks geometrically, so very deep splits contribute little to this response. This is a check of bounded unresolved populations. Trillions of leaves are neither independent spatial degrees of freedom nor individually transported crystals. The [device timings](evidence/device.txt), [table hashes](evidence/SHA256SUMS) and response tables permit local replay without provisioning another GPU.

## Reproduce

Run from this crate with the locked dependencies cached. The selection stress test, independent solver, dose checks, geometric probes and long controls are included in the release command.

~~~sh
cargo +1.95.0 fmt -- --check
cargo +1.95.0 clippy --offline --release --locked --all-targets -- -D warnings
cargo +1.95.0 test --release --locked --offline --all-targets -- --include-ignored --test-threads=1
cargo +1.95.0 run --release --locked --offline --example device_reference -- --archive
mkdir -p out
cargo +1.95.0 run --release --locked --offline --example challenge3 -- 1728 >out/challenge3.tsv
cargo +1.95.0 run --release --locked --offline --example reveal
cargo +1.95.0 run --release --locked --offline --example budget
cargo +1.95.0 run --release --locked --offline --example scale3
python3 govern.py
~~~

The archived pressure table uses 0 for an event outside the observed window. Each run checks its own paired histories at full precision before printing a summary. Exact output bytes can vary across platforms. To regenerate the deepest table on a CUDA machine, compile and run the following and transfer the resulting TSV to the Rust machine if needed.

~~~sh
nvcc -O3 -arch=native --fmad=false scripts/carpet.cu -o out/carpet
out/carpet 32 3 1768 >out/rebuilt.tsv
cargo +1.95.0 run --release --locked --offline --example device_reference -- 32 3 out/rebuilt.tsv
~~~
