# Causal Matter

## How much formation can we skip?

[Start with the sustained-growth results](FORMATION_RESULTS.md). When both reagents entered from the first exposure, the checked solver saved **23.52%** of counted work on sustained feeds and **2.28%** under frequent fluid changes. Across the two conditions, 26,220 readings met the original 0.01 tolerance. These are measured savings on prescribed inputs. The proof controls error on the discrete model. It permits expensive runs, including a complete return to the reference steps.

[Run your own feed](FORMATION.md), [save an index and rewind](CUTS.md), or [test thin slices and irregular cuts](REGIONS.md). The last experiment includes a sharp dimension bound for storing layer averages of arbitrary bounded fields. It does not give a lower bound on how much work is necessary to simulate a physical rock.

[Open a 689-byte time history](SLABS.md). It answers every full axis-aligned layer at 7,915 covered times on one 64³ specimen. Keeping only this specific kind of average lets a small file answer questions about an evolving field. The compression has its own error allowance and costs additional work after formation.

## The earlier five blind comparisons

See [the first study](SKIP.md). At fixed specimen size, material now enters **only at the exterior**. The [finite-bath experiment](MINERAL.md) is a synthetic 3D reactive diffusion model. Twenty-four contacts deplete, mineral can grow and dissolve, and the deposit changes subsequent transport. The study asks for specified measurements at each exposure before we have simulated the specimen.

On that study’s [final independent test](CARRY.md), accelerating delivery of the first reagent and monitoring the later growth saved **21.14% of counted work** across ten schedules at three resolutions. Four paired timing rounds used 30.30% less elapsed time overall. Seventeen of the 30 runs took the full path. All the longer growth programs were among them. [The precision audit](CARRY_PRECISION.md) sets out the numerical assumptions. [A separate spatial argument](SPATIAL_LIMIT.md) gives a theoretical cutoff far outside practical resolution.

Related results describe [which histories can be distinguished](REACH.md), [the role of timing](DURATION.md), [what survives isolation](AFTER.md), [the cost of forgetting a deposit's location](ADDRESS.md) and [what public microscopy can and cannot establish](CHIP.md). See [validation](VALIDATION.md) and [the claim audit](PRIOR_ART.md).

## Earlier packet models with lateral loops

These studies answer a different question about consistent random access to a synthetic history. Some have local supply at each site or an external pump switch. Their scale results and information bounds do not apply automatically to the exterior-fed model above.

**A rock can have loops, feel a change across an entire connected
chamber, and still be generated locally.** We proved this for a class
of reacting square and cubic lattices. Neighbors share real transfer
decisions. Plugging a pore changes the next diffusion solve. Two
independently reconstructed regions agree exactly about what crossed
their common faces and what each retained.

The engine commits the pump history and a compact source of spatial
randomness. To inspect a pore, it reconstructs that pore's surroundings
from the same inputs every time. It never assumes the two sides of a
cut are independent. In a [128³ split](PARTITION.md), a net flow of
321 packets hid 18,839 crossings. Reconstructing all 16,384 shared
faces from the two sides recovered both directions exactly.

**The mathematical step is counting how often the past can change.**
A throat keeps its conductivity until it plugs. If you change only
that conductivity, its effect on a single solve is monotone. By the
next pulse, flow can rise and fall as previous deposits redirect
the fluid. That happened in 260 of 1,152 [3D sweeps](evidence/loop_axes.tsv).
[The proof](QUENCHED.md) bounds the average number of history
changes as we vary each conductivity in turn. That lets us bound
the probability that a local approximation changes even one rounded
transfer before its consequences can spread.

**When does one face cost a whole volume?** In the [combined experiment](JOINED.md)
the same conduction paths feed a fast capillary wash and slower diffusion.
The chemistry of the connected region sets the pulse duration. The engine
can learn the reaction probability only by sampling it. Below the
connectivity threshold, formation and local access cost at most a
polynomial in the logarithm of volume for fixed accuracy, duration and
read budget. Above threshold, answering one bit about one specified
transfer can require linearly many fresh samples, even with the pump
setting hidden. Keep the same pump and slow diffusion, but limit the fast
wash to a preselected grid spanning tree. The expected sample count
then stays bounded at every fixed opening probability below one.
This is a worst-case separation at sufficiently small fixed error.
Supplying the numerical rate removes that lower bound.

In the [paired control](BYPASS.md) on a 32³ lattice, changing the
reagent rate flipped the controller in 14 of 256 specimens on the tree.
Restoring lateral paths raised that to 242 of 256. Both runs used the
same edge bits, chemical draws and pump rule.

| What an investigator can ask | Result and scope |
|---|---|
| Four histories on a 10,000³ lattice, each conductivity drawn once | [Deterministic transfers](QUENCHED.md) have an adaptive total variation bound below 1.38×10⁻⁵ at two epochs. The [Rust run](evidence/loop_static_scale.tsv) used 1.46 GB of field coefficients plus workspace. |
| The same four-site budget with fresh rounding noise | [Stochastic transfers](IMPLICIT.md) give a bound below 1.70×10⁻⁶ with 438 MB of coefficients. The two reference laws differ. |
| A local history after capillary activation on 10¹² pores | The [planar case](evidence/loop_joined_scale.tsv) used 271 MB of coefficients and two reagent contacts on one draw. The bound over draws is below 6.09×10⁻⁶. |
| Eight sites over six pulses, or complete oblique cuts on a separate budget | [Coalescing pulses](LOOPS.md) can circulate, charge wall films and block routes. [One trillion-site case](evidence/loop_scale.tsv) used 12.4 MB. The clock can raise the planned field size to 486.4 MB. |
| What if the numerical rate is known? | A [specially calibrated exact voltage](METER.md) can still require linearly many private random bits through the first answer. That result depends on the precision of the instrument. |

The [six numerical bounds](LOOP_BOUNDS.md) assume independent private
bytes. They concern the distribution of the entire sequence of answers,
including adaptive choices. The scale tests used deterministic replay
keys. They actually generated the ledgers and queried the neighborhoods.
Only smaller cases were compared to fully expanded references.

A [second transition](LENGTH.md) isolates one passive hard-threshold
sensor in a periodic medium with independent marks. At fixed read budget
and fixed positive TV tolerance up to 0.1, worst-case expected contacts
scale as Θ(min(m,ℓ^d)), where m is volume, d dimension and ℓ diffusion
length. Once again the rate is available only through sampling.

The [verification guide](VALIDATION.md#loopy-networks) includes deliberately
wrong controls. The [research audit](PRIOR_ART.md) identifies direct
precedents. The [governed log](climb.tsv) starts this chapter at row 190.
These are discrete reactive laws with hidden real potentials, finite
storage and irreversible plugging. Continuous mineral surfaces, arbitrary
exact concentration readings and universal impossibility for long-range
physics remain outside the claims.

## Creating a world before placing its details

**A trillion passages can change the reservoirs before any individual passage has been placed.** In the [Creator study](CREATOR.md) the simulator draws how many of each kind of reaction happened, including all the premature closures. A later saw cut reconstructs where those reactions occurred. Shared supply, deposits, trapped fluid and time rewinds agree across observations.

A [3D run](evidence/creator_packed.tsv) with $2^{40}$ sites kept 16,424 bytes of macro history. Four point histories have a separate 7.28 MB statistical seed budget. Entire tilted cuts cost much more. A [67-million-site cut](evidence/creator_slice_huge.tsv) ran with a short deterministic test key. The statistical guarantee for that query would require 154 GB of independent seed capacity in this implementation. The scope is a hierarchy of reacting gates with finite storage and shared reservoirs.

**Why it matters.** In a deliberately sensitive 16,384-site case the chemistry later produced an unusual upstream deposit in 1,313 of 4,096 fully resolved worlds. Replacing the early fluctuations by their mean drove that down to **4 in 4,096**. The lazy methods kept the fluctuations and produced 1,395 and 1,385. The [test table](evidence/creator_composed.tsv) records the actual events. It illustrates how unrealized sites can still have a measurable chemical effect.

**Where the cost comes back.** A calibrated law lets the generator sample the population directly. A reservoir whose rate can only be learned from fresh contacts has a transition. Three-way feedback multiplies the unsaturated information cost by 2.25 per turnover in the specified model. Separately, a scientist who requests a complete face can demand millions of independent bits in one query. Neither obstruction rules out cheap random-access points in the calibrated model.

* [The theorem and implemented law](CREATOR.md) show why the conditional placement works and which interactions can break it.
* [The feedback transition](FEEDBACK.md) proves when learning an unknown rate from fresh contacts costs linear work. Giving the generator the numerical law changes the answer. [Closed worlds](CLOSED.md) have separate limits.
* [Intersecting sections](SECTIONS.md) and [finite randomness](CREATOR_COINS.md) specify the observer, entropy costs, exact balances and approximation budget.
* [Validation and replay](VALIDATION.md) include Rust 1.95 commands, independent labeled comparisons, bad controls and cross-process archive checks. The [claim audit](PRIOR_ART.md) identifies direct precedents, including conditional splitting of population flows. The [governed log](climb.tsv) starts this chapter at row 164.

## Earlier work on an existing specimen

**How much of a growing rock has to be resolved before its history is safe to commit?**

**The amount of dissolved mineral and the size of a passage can both be known exactly, and the next seal can still be uncertain.** One matched pair has the same shape, the same total mass and the same future supply. The liquid has different concentration profiles. One passage seals on the fourth tick, the other on the fifth. [See the pair and an independent spatial check](BUNDLE.md).

## When growth selects the surviving routes

**Two modeled rocks can keep the very same passages open yet differ in whether a short proof exists.** Give them identical microscopic inputs and transfer a vanishing fraction of the solute between their two reservoirs. In the matched family, the probability that even one passage differs in final survival tends to zero. At one common budget, the probability of lacking a proof in hindsight tends to 36.79% in one rock and zero in the other. The best live reader still has to refuse about 60.65% of the time in both.

* [A spread of entrance sizes](POPULATION.md) gives the stronger result. Keep every initial concentration identical and shift an exponentially small fraction of total fluid between the reservoirs. Hindsight failure still differs by 36.79 percentage points. The best live failure is about 60.57% with the new geometry. A model that freezes the end concentrations gets the surviving routes right with high probability while pricing their proofs incorrectly.
* [The two rocks and a finite bound](PAIR.md) give the counterexample and the exact critical cost. The change in cost is small relative to the whole budget and large relative to fluctuations.
* [The growth model](BRANCHING.md) explains why surviving a second reaction step depends on which other sites closed during the first. An exactly checked pair changes the downstream tracer deposit from zero to 34.77%.
* [The search laws](SEARCH.md) separate the best live policy from any fixed allocation. When a common supply is also hidden, even a reader that finds a viable passage may have spent too much of its budget to prove the supply is safe.
* [Tests and replay](BRANCH_TESTS.md) cover the observed runs, analytic bounds and where each stops. [The prior-art audit](PRIOR_ART.md) narrows the research claim.

The 41.61% ratio below survives under its original hypotheses. The paired result falsifies an extension to arbitrary growth-selected paths. Even in a smooth family, [changing the spacing of areas](RESONANCE.md) can produce two distinct limiting ratios when the binary phases align.

## The finite-residence results

Three questions require three different measurements.

| Question | Result | Where to challenge it |
|---|---|---|
| What must the simulator keep? | In a specified experiment one message of 92 bits predicts every future deposit increment and opening to absolute error $2^{-44}$ and gives the exact seal tick. A 91-bit message cannot suffice. | [Moving receiver](RECEIVER.md), [open-end code](NINETY_TWO.md), [general precision law](HISTORY.md) |
| How much must it inspect to find the clock? | In an adverse history the exact optimum is 115,956 successive binary digits. The program achieves it. All 256 prior controls can individually change the seal. | [Attainable integer bounds](OLDEST.md), [all nine allocations](evidence/oldest.tsv) |
| How often is that hard? | For the two specified smooth experiments with dispersed binary phases and many active uniform inputs, for every 100 cases the best live reader still cannot decide at a given budget, only about 42 lack a short proof in hindsight. The rest have a proof the reader could not reliably locate. | [Probability theorem](RISK.md), [integer enclosure](evidence/constant.tsv), [physical areas](BUNDLE.md) |

The number of questions depends on the allowed queries. A known finite input grid, a free measurement of a whole chamber or a correlated input law changes these experiments. The summary is specific to the end conditions, horizon conventions, chemistry and requested observables. The moving tubes have spatially continuous profiles and discrete time. The archive includes tests of other reactions and coupled chambers. It does not establish unrestricted three-dimensional crystal growth.

* [Transient transport](TRANSIENT.md) replaces instantaneous contacts in the two-bank experiment with liquid-filled passages. An arbitrarily small amount of storage can change which gate seals first, the eventual deposit and the required information.
* [Controlled removal of solute](FOLD.md) locates the memory inside a partially swept passage. [Disordered geometry](CURVATURE.md) proves when measurements that change only quadratically need fewer digits.
* [Validation](VALIDATION.md), [prior art](PRIOR_ART.md) and the [governed log](climb.tsv) distinguish proofs, numerical challenges, precedents and open questions. [Six treatments](TREATMENTS.md) are private proposals for editorial review.

## Why start with a downstream prediction?

A solver can leave a local disconnection undecided and still certify a downstream history. In two actual runs it saw exactly the same 38 geometry bits. A side chamber lost its connection on tick two in one run and tick three in the other. Both runs had the same two main gate outcomes, and one interval covered both downstream deposit histories. In another pair the main gates were again identical, but a hidden event changed the downstream deposit by 0.008762. A sufficiently precise reader had to resolve the difference.

These observations led to an information theorem for a family of irreversible reactive systems. It quantifies when to stop reading the geometry. The key variable is the uncertainty in a **particular requested observation over all physically possible histories** still consistent with the answers.

[Main result and proof](EXCHANGE.md) · [Single post-seal measurement](MEMORY.md) · [Prior art](PRIOR_ART.md) · [Validation and open problems](VALIDATION.md) · [Decision log](climb.tsv)

## Earlier geometry result

Two cubic banks compete through two passages to a receiving chamber. Each bank site exchanges solute with a separate liquid store through a growing aperture. Both stores retain their own precursor and dissolved inventory after closure. A query costs one bit of one initial aperture. The observer must determine both gate ticks exactly and enclose the complete downstream deposit curve within a specified width. It can choose the next digit based on everything learned so far.

For the family in [EXCHANGE](EXCHANGE.md), the **least information any correct reader needs** on the given input and the cost of **one constructive adaptive reader** both equal the following sum to within an additive $O_T(m^3)$ bits,
$$
 \sum_i \left[\log_2\left(
 \frac{m^3 k_i}{\epsilon}
 \min(1+r_i,1/\delta)^{\tau-1}\right)\right]_+ .
$$
Here $m=\min(n,\log_2(1/\epsilon))$, n is the bank side, and $k_i$ measures first-tick transport to the target. The adjustment depends on distance $r_i$, growth speed $\delta$ and the last tick $\tau$ when a route remains useful. At speed zero the distance term is uncapped. Neither the actual transport weights nor the future cut are supplied to the reader. It discovers where precision is needed while certifying decisions in time order.

The theorem holds for arbitrary initial heights and the stated contact kinetics, public bounds and fixed horizon T, at inputs whose live gate margins are at least $\epsilon$. Alternatives can be arbitrarily close to a threshold. It allows feedback strong enough for **every corner** of a rectangle of possible geometries to give the wrong cut for an interior input. In a large homogeneous bank the leading cost is proportional to $\log_2^4(1/\epsilon)$. The next term changes with growth speed and the number of connected ticks. [HIDDEN](HIDDEN.md) gives a complementary search lower bound for near ties.

## A control that removes every closure decision

[MEMORY](MEMORY.md) uses a different moving-wall law. Give the observer every closure time and the final passage geometry. Ask only for the amount deposited **during one later tick**. Even that scalar can retain information from arbitrarily many initial apertures. Each isolated tick divides the hidden contribution by four. Two more bits of required measurement accuracy exactly offset that tick. This concerns normalized precision, not a fixed reduction of two geometry queries.

| Tick | Minimum bits established | Bits read by Rust | Largest local radius used |
|---:|---:|---:|---:|
| 4 | 1,926 | 2,644 | 17 |
| 7 | 565 | 910 | 13 |
| 12 | 4 | 30 | 7 |
| 18 | 0 | 0 | 4 |

[Measured rows](evidence/memory.tsv) have width $2^{-30}$ and two virtual banks of side $2^{20}$. Only local rows were built. Lower bounds can be loose. Rust uses bounded, outward-rounded calculations and can refuse. The asymptotic and minimax proofs use exact public arithmetic.

## What the work establishes

| Question | Evidence and boundaries |
|---|---|
| How does a solver learn where it needs more geometry? | [General information theorem](NETWORK.md), [nonlinear moving fronts](FRONT.md), [bidirectional passages and growth speed](EXCHANGE.md) |
| How does the spatial geometry change the price? | [Spatial probes](SPATIAL.md), [anisotropic and random-medium limits](SHAPE.md), [information retained after isolation](MEMORY.md) |
| What if internal histories differ, or the observer never requests an event label? | [Irregular 3D solidification and exact finite decision trees](MASKS.md), [hidden switches and the obstruction to uniform competitiveness](HIDDEN.md) |
| How far can the result go in continuous space? | [Rough passage brackets](APERTURE.md), [multiple mouths and imperfect collars](TRANSFER.md), [resolution at an exact threshold](PRECISION.md) |
| Does observation order matter? | [Online substitution with a cutoff constraint](ORDER.md), [earlier conditional split experiments](BRIDGE.md) |
| Which ideas have prior art? | [Primary-source comparisons and direct reductions](PRIOR_ART.md). The mathematical candidates concern the transfer from feasible evolving histories to information costs. The underlying Green functions, entropy estimates, decision trees and search bounds have precedents. |

The earlier spatial networks use idealized quasi-static connectors, discrete mixed stores and event ticks. TRANSIENT through BUNDLE study finite residence under their own assumptions. It gives no calibration for a specific mineral, general moving-domain PDE convergence, visual zoom guarantee or priority determination. The [validation record](VALIDATION.md) lists independent adversarial reviews, corrected failures, reproducible checks and outstanding obligations.

## Reproduce the research

Use Rust 1.95.0 with rustfmt and Clippy. Populate the Cargo cache once with `cargo +1.95.0 fetch --locked`. Python drives the existing verification and log checks. The exhaustive flag also requires C++17.

~~~sh
cargo +1.95.0 run --release --locked --offline --example bundle -- equal
cargo +1.95.0 run --release --locked --offline --example oldest
cargo +1.95.0 run --release --locked --offline --example constant
cargo +1.95.0 run --release --locked --offline --example exchange_reference
cargo +1.95.0 run --release --locked --offline --example memory_cost
python3 scripts/verify.py
bash scripts/replay-research.sh --exhaustive
~~~

The [program](PROGRAM.md) begins at row 61 of the governed TSV. The [replay guide](VALIDATION.md) distinguishes computation, information, memory and the actual scope of the CUDA enumeration.

## Earlier results and instruments

The [interacting 3D experiment](INTERACTION.md) gives an exact answer for one family of hidden kinetic inputs. In one body the first possible disagreement moves from tick 8 to tick 35 as the solver reads a second level of detail. A third level forces all 304 capture events through tick 70. The [mathematics](CUT.md) also gives a way to leave an entire connected compartment unbuilt when every possible exchange fits the requested tolerances.

[Interacting results](INTERACTION.md) · [Proofs and limits](CUT.md) · [Earliest disagreement](CARPET.md) · [Delayed effect after disconnection](POCKET.md) · [Decision log](climb.tsv)

### Run the earlier experiments

Use Rust 1.95.0 and Python 3. Run the commands from this directory. On a fresh machine, install the Rust toolchain with rustfmt and Clippy and run `cargo +1.95.0 fetch --locked` once to populate the offline cache.

```sh
cargo +1.95.0 run --release --locked --offline --example reveal
cargo +1.95.0 run --release --locked --offline --example device_reference -- --archive
cargo +1.95.0 test --release --locked --offline --test fork -- --nocapture
python3 govern.py
```

See [reproduction instructions](INTERACTION.md#reproduce) for the 1,728-case challenge, Rust validation and optional regeneration on CUDA. The archived tables allow offline replay. The earlier [exchangeable-lane study](FINDINGS.md) has a separate inspector and additional checks.

```sh
cargo +1.95.0 run --release --locked --offline --example inspect
cargo +1.95.0 run --release --locked --offline --example ensemble > out/ensemble.tsv
cargo +1.95.0 run --release --locked --offline --example nonplanar -- --pinch
python3 scripts/verify.py
```

Open `out/index.html` directly in a browser. Scrub to the first seal and inspect which lanes remain open. Compare different seeds at the same model time. The inspector uses the planar, equal-depth benchmark. The local-growth calculation uses different contact kinematics, described in [PINCH.md](PINCH.md).

The full verification command checks the governance chain, formatting, strict Clippy, Rust tests including the long controls, distribution and convergence experiments, two independent walk comparisons, archive checksums and fresh-process reads. The optional `--browser` flag also runs the [offline UI checks](VISUAL.md) with local Chrome and Playwright Core. Output files are rebuilt under `out/`. To verify the governance record alone, run `python3 govern.py`.

For a separate archive read, use a digest retained at formation as the second argument. For example, on a trusted local build the following reads the time-500 cut from seed 20 and verifies its area against the wall volume.

```sh
pin=$(awk '$2 == "history-20.json" {print $1}' out/SHA256SUMS)
cargo +1.95.0 run --release --locked --offline --example read -- out/history-20.json "$pin" 500
```

### Earlier research map

| Question | Implementation and evidence |
|---|---|
| When can the solver leave microscopic inputs unknown? | [Mixed-corner extrema and sufficient budgets](CUT.md), [attainable continuations](CARPET.md) |
| What can a connected chamber change long after it closes? | [Counterexample](POCKET.md), [finite-volume and spacetime walk checks](FLUX.md) |
| What establishes a surviving 3D route? | [Cell geometry](CELLS.md), [path bounds](ROUTES.md), [continuous harmonic probes](FREEWALK.md) |
| How can we query a hidden surface without repeating the simulation? | [Direct reads and error bounds](READER.md), [replay against CUDA](examples/device_reference.rs) |
| Which state makes lazy refinement safe? | [Exposure reduction and proof](THEORY.md), [conditional split law](BRIDGE.md) |
| Does the reduction survive different geometry and timing? | [Independent FV comparator](REFERENCE.md), [adversarial cases](CHALLENGE.md), [fresh holdout](examples/holdout.rs) |
| Can the wall grow unevenly? | [Live boundary elements](NONPLANAR.md), [first contact](PINCH.md) |
| Does a grid-free walk see what the boundary solve sees? | [2D and 3D Robin walks and harmonic cache](WALK.md), [evolved profile walks](PROFILE_WALK.md), [mixed corner convergence](CORNER.md) |
| When are counts, area or first contact insufficient? | [Distributed supply](MANIFOLD.md), [rough-wall screening](SCREENING.md), [3D path certificates](TOPOLOGY.md) |
| Can inspection order change the sample? | [Section integrals](src/section.rs), [observer tests](tests/observer.rs), [archive tests](tests/replay.rs) |

All experiments are isolated from the production renderer. No claim is made about a full geological growth law, exact unbounded detail, GPU frame times or priority over the research literature.
