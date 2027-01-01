# Validation and replication

The [sustained-growth study](FORMATION_RESULTS.md) continues the [first-formation study](SKIP.md). It asks how much work a solver can skip when it starts clean. The [earlier boundary-fed study](AFTER.md) asks what information survives after the history has already been computed. Both use the [same fixed physics](MINERAL.md). The [loopy chapter](QUENCHED.md) tests shared physical transfers across evolving lattices. The [Creator chapter](CREATOR.md) measures the cost of drawing a new world and exposing it consistently. The earlier [fixed-specimen chapter](POPULATION.md) measures the cost of proving an outcome about a pre-existing world. These experiments have different access models and separate lower bounds.

## Reproduce locally

Run from this crate on a 64-bit host with Rust 1.95.0, rustfmt, Clippy, Python 3 for the existing driver and governance chain, and a POSIX shell. The exhaustive path also needs a C++17 compiler. Populate the Cargo cache once with `cargo +1.95.0 fetch --locked` if necessary. No remote service, secret or live GPU is required.

~~~sh
python3 govern.py
python3 scripts/verify.py
bash scripts/replay-research.sh --exhaustive
~~~

The [verification driver](scripts/verify.py) covers formatting, release Clippy with warnings denied, all release targets including normally ignored experiments with one test thread, documentation checks, older benchmarks, reference and walk comparisons, archive checks and fresh-process reads. Shared reference tests can run as example tests and again under the integration harness. Test counts include these repetitions. The optional browser check was outside this mathematical study.

The [research replay](scripts/replay-research.sh) checks [the earlier checksums](evidence/SHA256SUMS) and [the research manifest](evidence/RESEARCH.sha256). It recomputes current tables including non-timing work, output and memory columns, and checks the older full-enumeration tables with the Rust interval solver. Only columns named us, ms or median_ns at the end of a table are removed from that table comparison. Historical failed or superseded attempts are checksummed, not substituted for current results. The exhaustive flag independently rebuilds and enumerates the two-reservoir CPU comparator and byte-compares its tables to the archived CUDA outputs. Both full runs passed. Tables use the archived host's 64-bit layout. Changes to allocator capacities, struct layout or floating libraries can require investigation on another platform.

For targeted inspection use these commands. The tests that print measurements need the output-capture flag shown.

~~~sh
cargo +1.95.0 run --release --locked --offline --example exchange_reference
cargo +1.95.0 test --release --locked --offline --test exchange -- --include-ignored --test-threads=1 --nocapture
cargo +1.95.0 run --release --locked --offline --example exchange_cost -- weighted
cargo +1.95.0 run --release --locked --offline --example exchange_profile
cargo +1.95.0 run --release --locked --offline --example shape -- --exchange
cargo +1.95.0 test --release --locked --offline --test network -- --include-ignored --test-threads=1 --nocapture
cargo +1.95.0 run --release --locked --offline --example memory_cost
cargo +1.95.0 run --release --locked --offline --example network_cost -- moving sparse
~~~

The [log](climb.tsv) has a chained digest per record. The source digest includes Cargo files, governance, src, tests, examples and scripts. It does not attest to Markdown, output tables or the state of external literature. Git versions the proofs and the evidence manifests attest to retained tables. The chain can detect accidental changes, but is not an externally timestamped signature.

## Formation with both reagents from the first exposure

[Results and limits](FORMATION_RESULTS.md) · [fixed law](MINERAL.md) · [locked comparison](ALLOT_PROTOCOL.md) · [error estimate](STRIDE.md) · [growth proof](ACTIVITY.md) · [rewind](CUTS.md) · [region and layer tests](REGIONS.md)

From the crate directory, the first two commands below produce a cold physical prediction and an optional queryable archive. The archive writer needs a new file name. No command in this block uses Colab or a previous reference trajectory to answer queries.

~~~sh
cargo +1.95.0 run --release --locked --offline --example formation < inputs/dual-feed.json
python3 scripts/cuts.py --record-slabs inputs/dual-feed.json out/my-slices.bin
printf 'fine 1 2155 15 0 0 16 32 32\nslab 1 2155 0 15 16\n' | out/cuts/cuts --read out/my-slices.bin
python3 scripts/within.py --support --predict 32:400
~~~

For the shortest complete record check run `python3 scripts/verify.py --growth-receipts`. It checks the chain, the current source against the last logged digest, the archived inputs and all four suites of recorded results. It builds the needed executables, tests the price and error calculations and leaves out fresh full trajectories and timings. Use it on a clean copy including the full study source.

The following verification paths do run independent checks. Time columns for the T4 and L4 are read from device records. Replaying them on the CPU checks arithmetic and ordering. It cannot reproduce a wall-clock observation. The drivers require ordinary Python assertions and the Rust 1.95.0 toolchain, including rustfmt and Clippy. The first four commands check the records without expensive trajectories. The remaining two are alternative depths of a fresh replay.

~~~sh
export CM_VERIFY_JOBS=1 CARGO_BUILD_JOBS=2 RAYON_NUM_THREADS=1
python3 scripts/verify-active.py --receipts
python3 scripts/verify-allot.py --receipts
python3 scripts/check-cuts.py --receipts
python3 scripts/check-slabs.py --receipts
python3 scripts/verify.py --active
python3 scripts/verify.py --active --extended
~~~

The full `python3 scripts/verify.py` also runs the regular reacting suite. The `--active` path includes governance, formatting, Clippy, all Rust targets with normally ignored tests, documentation tests and then four checks.

1. [Earlier proposals](scripts/verify-active.py) reconstruct first, second and third study locks, audit held-out program identity across sizes, replay development and failure cases, run host code from the device implementation, reject tampering and reprice stored trajectories. The lock checker reconstructs the originally locked wrapper bytes before later optional solver selections.
2. [Fourth method and replication](scripts/verify-allot.py) rebuild the Rust solver and compare it to ordinary steps at 16 and 32. Reprice all runs at 16, 32 and 64, including retries and exact work on refusals. Verify stage counts by integer arithmetic, reject impossible paths and damaged field measurements, check cases that require rollback, test the input interface and re-evaluate the four matched rule combinations. Repeat the process on the [outside programs](OUTSIDE.md). Each device record binds the source and serialized programs by a digest. Stored device data are separately pinned. The predictor receives neither withheld results nor a hidden state.
3. [Index replay](scripts/check-cuts.py) builds a read-only hook in `out/` from the immutable algorithm. Check intermediate times against an ordinary trajectory, reverse the question stream, perturb archives and verify that forced rejection erases the index. [Section checks](scripts/section-check.py) include cuts through tiles, a mask chosen with access to reference fill and exact per-layer means from independent nested loops.
4. [Compact file checks](scripts/check-slabs.py) parse all eight [standalone histories](SLABS.md). Recompute the finite-alphabet counts. In a full replay create the inputs from the original Rust programs, regenerate the native files, check their hashes and pack them byte for byte. Compare every stored answer with a separate dense trajectory, with the native uncertainty and with [independent integer arithmetic](scripts/slab-integer.py). The regular replay rebuilds the six smaller inputs and exercises the two larger stored files. Use `python3 scripts/check-slabs.py --extended` for just this suite at all sizes. The quick path checks the saved counts and data integrity. Recomputing the integer witnesses needs the corresponding regenerated native archives.

Extended mode adds all small and medium Rust predictions against the independent device truth for versions three and four and the preselected larger Rust predictions. It also replays the two large fields in the diagnostic, rewind and section audits. The separate process used by `scripts/within.py` to check ordinary endpoints has [restart limitations](ACTIVITY.md). The device check and rewind monitor retain all original step sizes. The tests do not certify floating arithmetic, authenticate the original researcher, or verify the continuum limit.

### Reproduction record for the growth study

The extended replay was completed in stages as the readers were added. The first three suites ran through `python3 scripts/verify.py --active --extended`. Formatting, release Clippy and documentation checks passed. The Rust targets executed 488 passing tests including repetitions, with zero failed or ignored. Standalone and checked growth estimates matched on 22 programs. All 27 rewind cases and all eight irregular and layer cases replayed. Generated instrumentation also ran suites of three and fifteen tests.

The final fourth suite ran with `python3 scripts/check-slabs.py --extended --reuse-build` using the same generated reference observer. It rebuilt the compact reader, ran 19 tests including shared tests and reproduced all eight files byte for byte. All 3,667,872 dense comparisons and integer envelope checks passed. The reader rejected four damaged archives, an overwrite, a mismatched source and two tile-only requests. The claimed error of the rational interpolation is conditional on the saved envelopes. The dense comparison separately uses the original binary64 model.

A clean extraction of the 685 tracked files at `2ae9d09` passed the four-suite quick check, including all 281 research hashes. The documented [standalone example](SLABS.md) built successfully from that extraction. Repacking the sample from a new input run produced 401 bytes and matched all 128,928 requested values within tolerance. These checks do not rerun or independently reproduce the T4 clocks.

### Optional independent device rerun

To prepare the final jobs without acquiring a device, first build `allot`, `stride` and `off_support` in release mode. The following brace expansions use zsh order, with side as the outer index. Each packer produces an independent Python file under `out/` containing code and inputs. It requires an NVIDIA environment with nvcc and Python 3. Preparing or decoding a job does not start a paid session.

~~~sh
cargo +1.95.0 build --release --offline --locked --example allot --example stride --example off_support
python3 scripts/allot.py pack aprim {16,32,64}:{400..409}
python3 scripts/allot.py pack arefill {16,32,64}:{410..419}
python3 scripts/allot.py pack cprim {16,32,64}:{500..509}
python3 scripts/allot.py pack crefill {16,32,64}:{510..519}
python3 scripts/assay.py merit4 {32,64}:{400..409}
python3 scripts/assay.py merit5 {32,64}:{500..509}
python3 scripts/crossover.py cross4 {16,32,64}:{400..409}
python3 scripts/off-support.py pack
~~~

Execute each generated file once in the intended CUDA environment, retaining unmodified stdout as `out/NAME.log`. The last job uses the name `outside`. Release the study runtime after capture. To decode, repeat its packing command with `--decode out/NAME.log`. The raw data go to `out/NAME.dat`. For example, check the primary comparison and new diagnostic as follows, keeping the historical evidence unchanged.

~~~sh
python3 scripts/allot.py pack aprim {16,32,64}:{400..409} --decode out/aprim.log
python3 scripts/allot.py score out/aprim.dat --cpu evidence/allot64.tsv --audit out/reprice.tsv >out/new-main.tsv
python3 scripts/interval-audit.py allot out/aprim.dat >out/new-intervals.tsv
python3 scripts/assay.py merit4 {32,64}:{400..409} --decode out/merit4.log
python3 scripts/read-assay.py out/merit4.dat out/aprim.dat >out/new-activity.tsv
python3 scripts/crossover.py cross4 {16,32,64}:{400..409} --decode out/cross4.log
python3 scripts/crossover.py cross4 {16,32,64}:{400..409} --score out/cross4.dat --reference out/aprim.dat >out/new-crossover.tsv
python3 scripts/off-support.py pack --decode out/outside.log
python3 scripts/off-support.py score out/outside.dat --audit out/new-outside-audit.tsv >out/new-outside.tsv
~~~

For the second sustained arm use `confirm64.tsv`. Omit `--cpu` for the refill arms. The analytical checks, aggregate computations and comparison with archived records are reproducible offline. A new device run can have different timings and last-bit differences. Preserve it separately.

## Earlier first formation and memory

Run the short, decisive experiment first. This rebuilds the frozen Rust predictor, evaluates all 36 development and 30 blind trials on their actual meshes and checks the archived timing design. The benchmark invocation below independently measures four new rounds. The default full verification also runs the preceding experiments.

~~~sh
export CM_VERIFY_JOBS=2 CARGO_BUILD_JOBS=2 RAYON_NUM_THREADS=2
python3 scripts/verify-skip.py --carry
cargo +1.95.0 run --release --locked --offline --example skip_clock >out/clock-local.tsv
python3 scripts/verify-skip.py
python3 scripts/verify-inquiry.py --extended
~~~

For the optional laboratory comparison, fetch the public data once as documented in [CHIP](CHIP.md). The verification flag requires all 17 pinned inputs. If they are present the ordinary verification also includes that comparison.

~~~sh
sh scripts/fetch-chip.sh
python3 scripts/verify.py --chip
~~~

### Recorded verification on 14 December 2026

The integrated run with `--chip` passed through the first three blind comparisons and the earlier chapters. After the remaining studies were added, we ran `scripts/verify-skip.py` with `--supplement`, `--preload` and `--carry` separately. All three matched the archived results. The final Rust 1.95.0 release run including ignored experiments passed 421 test invocations across 118 targets. There were no documentation tests. Formatting, Clippy with warnings denied, the older exhaustive research replay and the 137 entries in the research checksum manifest passed. These runs verify the implementation and recorded comparisons. The mathematical arguments are hand proofs.

### Independence and time of disclosure

The law and reference, approximation, mathematics and adversarial inputs were separate responsibilities. The [protocol](SKIP_PROTOCOL.md) was fixed at 93312d9 on the earlier law c8efaf1. The [physics reference](SKIP_REFERENCE.md) was prepared on a separate branch in 1076de2 and the independent GPU code in fc347d5. The [research manifest](evidence/RESEARCH.sha256) binds the retained input, output and freeze files. All the inputs required for offline replay are checked in. The branch identifiers are provenance for the local study and are unnecessary for replay.

| Comparison | Independent input commit | Predictor lock | Packet comparison |
|---|---|---|---|
| Mixed | b0cc79b | [61191f2](evidence/SKIP_FREEZE.sha256) | [60 runs](evidence/skip_blind.tsv) |
| Terminal forecast | cc5dfde | [e706d0b](evidence/LATE_FREEZE.sha256) | [42 runs](evidence/skip_late.tsv) |
| Growth onset | 37fa063 | [9005f97](evidence/JUMP_FREEZE.sha256) | [36 runs](evidence/skip_onset.tsv) |
| Early feed with global error estimate | 5c4d413 | [567fb6d](evidence/PRELOAD_FREEZE.sha256) | [36 runs with two policies](evidence/skip_preload.tsv) |
| Early feed with observed flow | db2ccc1 | [0617dc7](evidence/CARRY_FREEZE.sha256) | [30 runs](evidence/skip_counterfeed.tsv) |

The first two locks include the challenge digests. The last three challenges were separately committed and are pinned by the research manifest. For the last comparison Rust formatting swapped the order of two module declarations in the outer driver after the first run. The [verification script](scripts/verify-skip.py) reconstructs that exact pre-format order to verify the original lock. It separately verifies the formatted bytes and replays every score. No change to predictor, physics, data or score computation was made. The original digest therefore needs the scripted check instead of a direct checksum comparison of the current wrapper. All five challenges are now regression data.

* The scores retain every input, including declines, restarts, debit and credit checks. The scalar total for a comparison uses the sum of full cell steps as denominator. For the earlier preload comparison, use [the corrected cost table](evidence/skip_meter.tsv). The frozen program missed one vector pass and initialization of the ratio array. The correction is applied uniformly to all applicable rows and the unmodified table remains available. The final solver includes the charges directly.
* The verifier recomputes all current tables and compares bytes after removing only the last two elapsed-time fields where present. The [four timing rounds](evidence/skip_clock.tsv) instead retain nanoseconds. Each round covers all 30 trials. The verifier checks both orders and identical non-timing results. It does not demand identical clocks. Earlier failed attempts, including [the expensive stress run](evidence/skip_carry_first.tsv), retain their historical hashes.
* [The final error argument](CARRY.md) is for a specified collection of measurements. [The arithmetic audit](CARRY_PRECISION.md) covers accepted results on fixed sampled inputs. [The address witness](ADDRESS.md) uses separately written interval arithmetic. These are different kinds of evidence. Neither argument certifies the continuum, absolute geometric seal, random-access fine histories or total variation against arbitrary observers.
* To repeat just the interval witness and the second GPU data comparison, run `python3 scripts/verify-skip.py --supplement`. For the early-feed comparison with both global policies use `python3 scripts/verify-skip.py --preload`. The [earlier inquiry replay](scripts/verify-inquiry.py) covers the memory experiments, including file damage, order and conservation tests. The extended option also reruns the larger censuses and duration controls.

### GPU evidence

[The CUDA program](scripts/skip_gpu.cu) is a separate double-precision implementation of the reference. The [packager](scripts/skip-colab.py) bundles that source and public pulse descriptions without repository or account files. Compilation disables fused multiply-add. The runner checks that the first program is repeatable, and its output carries a hash of the source and ordered inputs. The two campaigns returned [72 T4 endpoints](evidence/skip_gpu.tsv) and [30 A100 endpoints](evidence/skip_sweep.tsv). The local verification rebuilds the input digest, checks all ordered keys and mass balances, compares all 38 overlapping ordinary Rust endpoints for the first campaign and rescores the selected accelerated Rust runs. It does not rent another GPU.

To reconstruct a CUDA job on a separate NVIDIA host with nvcc and Python, first build the two Rust examples, then run the following from the crate. The generated Python file is self-contained. It can be moved to that host and its standard output brought back for decoding. No cloud credentials are required by the generated code.

~~~sh
cargo +1.95.0 build --release --locked --offline --example skip --example skip_jump
python3 scripts/skip-colab.py
python3 out/colab-ref.py >out/cuda.log
python3 scripts/skip-colab.py --decode out/cuda.log
python3 scripts/skip-colab.py --sweep
python3 out/colab-ref.py >out/cuda-sweep.log
python3 scripts/skip-colab.py --sweep --decode out/cuda-sweep.log
~~~

Compare the decoded files in out against the archived numerical vectors. Floating reductions across hardware and compilers can differ. The overlapping measurements, input digests and tolerances in the verification script define the offline checks.

## Loopy networks

Several laws test the same reconstruction requirement. [LOOPS](LOOPS.md)
uses coalescing pulses and an unbounded geometric clock. [IMPLICIT](IMPLICIT.md)
uses a globally supported real-valued intermediate solve and a stochastic
integer flux law. [QUENCHED](QUENCHED.md) removes the fresh rounding
coins and keeps one conductance per bond through all epochs.
[JOINED](JOINED.md) uses those same conductances to select a capillary
component whose chemistry sets the duration of the diffusion step.
Each has a finite reservoir, true lateral links, stored
liquid, plugging and continued accounting after isolation. The sampler and
the reference need only agree in law within the budget. A given private
seed must give the same overlapping cells and opposite face accounts in
either order, regardless of the statistical budget.

The [test suite](tests/loops.rs) includes computed-versus-gathered histories,
all faces of small bodies, a forced circulating plaquette, clipped clocks,
time reversals, complementary box budgets, oblique cuts including ties,
short input, adverse seeds and explicitly compressed seams. A full
380×380 solve and a 70³ solve certify the sample and outlet against
independent intervals across residue boundaries. At deliberately
inaccurate depth one the test still sums the individual stocks of 12³
cells for three conductances. Passing conservation alone would not
validate the chemistry. The persistent variant has independent interval
comparisons across real tile boundaries in 280² and 68³ domains, and a
separate full inventory test at depth one. Its signed product test covers
20,000 values and its replay test changes every unused future noise word.

The supplemental [interface example](PARTITION.md) has its own Rust
documentation test. In the 128³ split, both child ledgers summed to the
parent at both times. Reconstructing the second epoch from sixteen pairs
of patches recovered 9,580 eastbound and 9,259 westbound packets. It was
run separately from the 319 invocations above. A second supplemental
[Rust checker](LOOP_BOUNDS.md) reproduces the six trillion-site probability
ceilings with upward-rounded integers and overflow checking. The third
[paired control](BYPASS.md) keeps the pump and fast-edge bits unchanged.
At side 32 the controller changed between nearby rates on 14/256 tree
draws and 242/256 grid draws. All three supplemental documentation
examples have their own replay commands on their pages.

Both drivers execute and compare the following fourteen tables. For direct
inspection run the selected example with the exact release flags used here.

~~~sh
cargo +1.95.0 test --release --offline --locked --test loops
cargo +1.95.0 run --release --offline --locked --example loop_wash
cargo +1.95.0 run --release --offline --locked --example loop_attack
cargo +1.95.0 run --release --offline --locked --example loop_attack -- --film
cargo +1.95.0 run --release --offline --locked --example loop_scale
cargo +1.95.0 run --release --offline --locked --example loop_implicit
cargo +1.95.0 run --release --offline --locked --example loop_green
cargo +1.95.0 run --release --offline --locked --example loop_meter
cargo +1.95.0 run --release --offline --locked --example loop_length
cargo +1.95.0 run --release --offline --locked --example loop_hard
cargo +1.95.0 run --release --offline --locked --example loop_implicit -- --quenched
cargo +1.95.0 run --release --offline --locked --example loop_axes
cargo +1.95.0 run --release --offline --locked --example loop_green -- --quenched
cargo +1.95.0 run --release --offline --locked --example loop_joined
cargo +1.95.0 run --release --offline --locked --example loop_joined -- --scale
~~~

| Table | Challenge and observed result |
|---|---|
| [Pressure](evidence/loop_wash.tsv) | 30,720 paired samples. Compare the capped search with full union-find, then contrast two reagent rates under common contact draws. At 32³ and p = 1/16 the nearby rates changed 14 of 1,024 votes. At p = 1/2 they changed 964. The [theorem](WASH.md) needs sampling access to u. |
| [Original pulse](evidence/loop_attack.tsv) | 8,192 pairs per dimension. Largest lazy versus full frequency difference 141/8,192. None of 44 exceed 0.041. Blocking the seam crosses that threshold on 16 comparisons and permuting the left side on three. |
| [Recharging pulse](evidence/loop_film.tsv) | Same policy, same number of draws. Largest difference 161/8,192. None of 44 exceed 0.041. The blocking and permutation controls cross on 18 and two. The dense solver samples an infinite set of spectral modes by rejection. |
| [Power and scale](evidence/loop_scale.tsv) | Actual byte-backed coefficients against jump-ahead stress draws. At 10,000³, six pulses, eight spatial addresses and repeated times, five draws used 7,334,728 to 15,588,952 bytes. The maximum over the 42-step clock plan is 486,387,016 bytes. The same table includes a 1,707-cell line cut and 23,038-cell plane in smaller boxes. |
| [Implicit depth](evidence/loop_implicit.tsv) | 24,576 paired settings, 18,492,248 certified reference decisions, four ticks. One-step truncation changed 24,052 square histories and 2,357 grant sequences. One square still changed at 64 iterations and none at 128. Every depth reuses the same reference. |
| [Implicit scale](evidence/loop_green.tsv) | Two 10^12-site cases. The 2D and 3D implementations actually filled 138,816,600 and 438,083,040 coefficient bytes. The 3D read uses two epochs and four sites. Its analytic TV envelope is below 1.70×10^−6 for iid bytes. |
| [Voltage](evidence/loop_meter.tsv) | Exact rational enumeration of all 4,096 interior masks and 1,966,592 component labelings per profile. At 24 fractional bits two heterogeneous graphs still collide. At exact precision none collide for that rational profile. See [METER](METER.md) for the distinction between this small experiment and the asymptotic profile. |
| [Diffusion length](evidence/loop_length.tsv) | A single passive inlet. At side 32 and length two, substituting a 16³ positive Green row changed 8 of 1,024 votes, while discarding the exterior changed 181. The [contact theorem](LENGTH.md) gives matching orders for fixed error. |
| [Hard threshold](evidence/loop_hard.tsv) | No sensor noise. Corresponding disagreements were 15 and 484 of 2,048. All 65,536 row-trials excluded the threshold from every numerical interval. Repeated settings reuse test inputs. |
| [Permanent conductivity](evidence/loop_quenched.tsv) | 6,144 pairs with 4,619,942 enclosed reference transfers. Depth one changed 5,913 monitored four-site histories. Depth 32 still changed 102 histories and two grant sequences. At 64 and 128 they agreed. |
| [Single-bond sweeps](evidence/loop_axes.tsv) | 86,016 full solves. In epoch two the signed response to its own conductivity was nonmonotone on 55/192 planar and 260/1,152 cubic sweeps. Finite sampling can miss additional changes. |
| [Permanent conductivity at scale](evidence/loop_static_scale.tsv) | At 10¹² sites the actual field arrays used 77,184,480 bytes in 2D and 1,463,340,000 bytes in 3D. The corresponding independent-byte bounds are below 1.71×10⁻⁸ and 1.38×10⁻⁵. |
| [Hidden pump](evidence/loop_joined.tsv) | 4,096 rate pairs. Full union-find and interval solves agreed with the component marks, queried histories and stock records. The monitored 3D face bit changed on 51/1,024 pairs at p=1/16 and 358/1,024 at p=3/4. See row 211 for the initial harness defect. |
| [Combined law at scale](evidence/loop_joined_scale.tsv) | In 2D with one remote address, 10¹² sites, a 16-layer pressure search and 280 iterations, the run used 271,434,456 coefficient bytes. Its independent-input error bound is below 6.09×10⁻⁶. |

**How to read the attacks.** The adaptive probe uses eight calls. It crosses
the seam, uses the early returns and observed occupancy to select a
perpendicular turn, follows a signed square sum to a later endpoint,
checks its neighbor and scrubs backward. One negative control leaves the
geometry marks in place but blocks all motion through the middle plane.
The other reports left-half cells in a permuted order without transforming
their oriented face labels. The one-pulse agreement identity is violated
on 4,103 of 8,192 permuted 3D single-use draws. Observing both sides of
the same event is considerably more powerful here than looking only at
the total number of seals.

The threshold 0.041 for the selected scalar probes was fixed in the
executable before the first run. Under independent paired panels with
identical means, the two-sample Hoeffding comparison scale for 44
indicators gives the reference tail 88 exp(−8192·0.041²). This is a
diagnostic. The executable uses deterministic test streams. Different
probes share observations, and the full and lazy panels may differ by
the mathematical approximation error. There is no claim of independent
significance across rows, a statistical upper bound on TV from samples,
or a new held-out panel after the first failure. The full pulse comparator
uses a finite test word per geometric trial and a large cap, so it is
also finite. Full and local **implementations** are independently written.
The interval comparisons deliberately share the individual noise and film
realizations. They isolate diffusion error from sampling error. The hidden
pump comparison uses common streams for both rates. Its contact total counts
the shared contact uniforms once per pair. The binary flip fraction gives
empirical TV of the two bit distributions because the bit is monotone
across the coupled rates. For the full signed crossings the difference
fraction only gives an upper bound on empirical marginal TV.

The first implicit sweep used 512 seeds per setting. At 3D z = 18 it
changed 482 loop histories but no bonus decisions, failing the control.
The larger sweep retained all 512 seeds, the physics, and that check,
expanded the panel to 4,096, and added depths 64 and 128. At that setting
there were then 21 changed grant sequences at depth one. The original
failed attempt is preserved in row 197 of [the log](climb.tsv).

**Entropy and replay.** A plane costs a surface-scale tape. A thin cut
does not grant an uncharged volume of detail. No reported field size is
peak process memory. The private [loop replay](examples/loop_replay.rs)
uses OS bytes, a variable-length field, the fair-contact input block and
a preset pinned by version and checksum. Use a new path each time.

~~~sh
cargo +1.95.0 run --release --offline --locked --example loop_replay -- store out/loop.rock
cargo +1.95.0 run --release --offline --locked --example loop_replay -- forward out/loop.rock >out/loop.forward
cargo +1.95.0 run --release --offline --locked --example loop_replay -- reverse out/loop.rock >out/loop.reverse
cmp out/loop.forward out/loop.reverse
~~~

No reference solver simulated a trillion sites. The full fields at that
scale are mathematical distributions. The executed runs create private
tapes, form the macroscopic history and inspect the requested neighborhoods.
No new GPU runtime was used. The CPU panel parallelizes independent exact
integer and interval calculations with Rayon.

## Creator evidence

The [creation theorem](CREATOR.md) is about adaptive **distributions**. Identity for a given seed and exact accounting are separate invariants. The principal implementation is in Rust. Python remains the existing verification and governance driver.

~~~sh
python3 scripts/verify.py --creator
cargo +1.95.0 run --release --locked --offline --example creator_scale -- --packed
cargo +1.95.0 run --release --locked --offline --example creator_slice -- --huge
cargo +1.95.0 run --release --locked --offline --example creator_challenge -- --composed
~~~

For a private replay use a new filename each time. Replace "sections" with "points" or "contacts" for the other protocols. The command refuses to overwrite an existing file.

~~~sh
mkdir -p out
cargo +1.95.0 run --release --locked --offline --example creator_replay -- sections out/new.rock
cargo +1.95.0 run --release --locked --offline --example creator_replay -- forward out/new.rock >out/new.forward
cargo +1.95.0 run --release --locked --offline --example creator_replay -- reverse out/new.rock >out/new.reverse
cmp out/new.forward out/new.reverse
~~~

The [replay example](examples/creator_replay.rs) reads OS random bytes once and binds a preset, the realized contact sum when applicable, and the seed to a version and SHA-256 digest. The digest detects accidental changes. It does not authenticate a sender. The driver uses separate processes for both orders, compares the same physical payloads in canonical order and challenges each decoder with a bit change and a truncated file. The three files have lengths 7,283,137, 44,815,873 and 7,406,617 bytes for points, sections and contacts. It places them in a temporary private directory. Neither an OS generator nor the fixed 64-bit stress streams constitute a proof of independent randomness. The [statistical guarantee](CREATOR_COINS.md) requires independent input bytes and private diagnostics.

### Nine replayed tables

Both the default verification driver and the research replay regenerate each of these nine tables. The driver additionally compares the three standard deterministic scale sweeps with their fully materialized test seeds. Measured durations go to stderr and are illustrative only. The fixed deposits, counts, choices and capacities are in the tables. A capacity column on a short-key row is a calculated requirement for mathematical coverage. It is never a statement of measured resident set size.

| Tables | What is verified |
|---|---|
| [Raw](evidence/creator_scale.tsv) and [packed](evidence/creator_packed.tsv) | Parallel $10^3$ through $10^{12}$ and 2D/3D $2^{10}$ through $2^{40}$. Four paths, last live lineage, seals, bypasses, all final stores and retained ledger bytes. A zero in first_seal_tick means no zero-open tick occurred. |
| [Contact scale](evidence/creator_contact.tsv) | Actual unknown-rate calls through $2^{24}$ calls and computed budgets above that. A skipped unknown-rate row has zero calls made and “skipped” in the wet column. Supplied-rate generation ran at every size, including the full gain sweep at $2^{40}$. |
| [Sections](evidence/creator_slice.tsv) and [large slabs](evidence/creator_slice_huge.tsv) | Exact integer geometry, cross-boundary accounting, and scale costs. The first table measures through $2^{21}$ and labels larger sizes as plans. The second executes one oblique slab at each size through $2^{40}$ using jump-ahead test coefficients. At that size one whole-section statistical tape would cost 154 GB. Four would cost 598 GB. |
| [Adaptive challenge](evidence/creator_challenge.tsv) | An independently coded labeled simulator, a generator and an orientation-reversed full control. The four reads choose a last surviving ancestor from reservoir deposits, its sibling, a half-box selected by earlier answers and a location derived from the half's record. |
| [Feedback](evidence/creator_feedback.tsv) | Direct labeled contact and hydration decisions with four adaptive catalyst reads. Compares the sampled-rate and supplied-rate engines with the labeled reference, and separately tests the error of erasing fluctuations. |
| [Plane queries](evidence/creator_plane_test.tsv) | Directly labeled pixels on adaptive intersecting lines in 2D and oblique planes in 3D. Includes a deliberately stale second pixel in each pair as a control. |
| [Composed challenge](evidence/creator_composed.tsv) | Full 3D simulation from stochastic catalytic contacts through irreversible closure and four further chemistry ticks. Last live query, neighboring history, earlier rank, half-region and four individual catalysts are chosen adaptively. This comparison includes the actual section seed pathway. |

### Statistical attacks

[The main comparator](examples/creator_challenge.rs) explicitly stores labeled inlets, flips individual grant and precipitation coins, samples the finite set of grant winners without replacement, and groups adjacent ordered slots. It has its own random stream, kinetics, rank lookup and accounting. It shares the schedule specification and the policy being evaluated with the generator. It never invokes the aggregate count law for the reference. [The hydration comparator](examples/creator_feedback.rs) uses separate direct response arithmetic. Both references use floating point only for their direct nonlinear activation when testing catalytic preparation. Deployable draws, inverse tables, physical balances and replay use integers.

The [governed log](climb.tsv) froze the campaigns in rows 171, 174, 179 and 184. For two independent groups of n binary scores with equal expectation, Hoeffding bounds the chance of an absolute **count difference** above $\sqrt{n\log(204800)}$ by $2/204800$. The same bound holds for independent pairs across trials if the two arms are independent within a pair. The preset is conservative for up to 1,024 such comparisons at one percent family error. For the learned decisions, signs of empirical bin differences were fixed on 8,192 separate training trials per setting before measuring the retained 32,768. The quick smoke command uses a subset of training keys. The dependent stale-pixel arm is only a sensitivity check. All fixed-stream scores are reproducible engineering diagnostics. This calculation under independent sampling is a threshold design, with no claim that deterministic hashes satisfy a statistical hypothesis test.

| Campaign | Held-out n per setting and arm | Tested generated scores | Largest observed count gap | Rejection threshold | Controls detected |
|---|---:|---:|---:|---:|---:|
| Four-path adaptive, 5 sizes | 32,768 | 0 of 200 rejected | 452 | 633.04 | 24 of 200 |
| Individual catalysts and hydration, 5 settings | 8,192 | 0 of 100 rejected | 204 | 316.52 | 3 of 50 |
| Entire sections, 2 settings | 4,096 | 0 of 26 rejected | 85 | 223.82 | 13 of 26 |
| Contact to post-latch history, 4 settings | 4,096 | 0 of 192 rejected | 135 | 223.82 | 6 of 96 |

The first campaign used 614,400 worlds including training and the control arm. Across the four campaigns, none of 518 generated comparisons crossed its threshold. Forty-six of 372 controls did. The thresholds have poor power against small effects. No finite collection of scores here proves a bound on all policies. The constructive proof uses conditional disintegration and an adaptive coupling for that reason. The empirical controls show that the comparison responds to specific errors. In the strongest feedback setting the upstream solid tail collapsed from 1,313/4,096 to 4/4,096 under the mean-only control, well after the initial contact was over.

### Tests that need no statistical interpretation

* [Four-leaf enumeration](tests/create_exact.rs) counts every feasible grant and plug assignment on the common immediate-precipitation branch with two ordered merges. Exactly 131,569 labeled assignments fell into 67,827 table histories with maximum multiplicity 24. Every count matched the reverse factorial formula. A shared winner flag excluded from the table produces TV one half in a separate two-slot counterexample.
* [Reconstruction checks](tests/create.rs) compare every box and every live rank with a tree-order leaf scan for sizes 11, 16 and 32, test cross-axis additivity and every time prefix, force pathological cap exhaustion, and compare concurrent/reversed histories. Invariance and feasibility continue beyond the advertised budget. The TV assurance is budgeted.
* [Section checks](tests/create_slice.rs) compare all owned records with point scans on signed, degenerate and extreme normals. Two complementary half-spaces cancel every signed flow under one and six worker schedules. [Code tests](src/create/sections.rs) peel crossing supports and separately stress a sequence of rank-recycling urns.
* [Feedback checks](tests/create_feedback.rs) exercise exact first-turn rational values, monotonicity, gain margins, contact saturation, full latent count reconstruction, and matrix rank over a finite field at sizes 1–32. The exact-degree theorem concerns the ideal response and a hard sample cap.
* The numerical sampler has independent decimal log-factorial vectors, exhaustive small support checks and large/skewed draws. Review exposed an incorrect argument about omitted geometric words. [The repaired proof](CREATOR_COINS.md) charges both exceptional prefixes. Further audits required conditioning on the entire common increment and a common sample prefix for the general Bernstein-mixture equivalence. These limitations are in the statements.

The current validation runs on the local CPU. Adaptive branching, exact fixed-width wide arithmetic, small frontiers and deterministic reductions dominated the jobs. No new Colab runtime was allocated. Earlier GPU results are independently checked by CPU replay. Their coverage is separate from the Creator experiments.

## Earlier fixed-specimen validation

### Where the numbers come from

| Family | Independent challenge | Finding |
|---|---|---|
| [Transient connectors](TRANSIENT.md) | 145 configurations including prescribed sweep, feedback, bypass and intermediate liquid removal. An independent spatial solver resolves every store and line. | Seven local schedules wrong on eight segments, none on tested refinements from 16. The limiting zero-storage switch changes the downstream dose through step two by about .028. |
| [Disordered curvature](CURVATURE.md) | Spatially varying openings, residuals and reset rules. Derivative and interval checks with a second solver. | At virtual side $2^{20}$, width $2^{-36}$ and late disordered data the reader bought 2,181 digits and visited radius 13. See the [table](evidence/curvature.tsv). |
| [Past and future](HISTORY.md) | Both symmetry directions, exact determinant comparisons, separate moment sums, positive-state and rolling tests. | At unit storage the recorded common-end rolling code used 106 state bits through 32,768 steps at $2^{-44}$ tolerance. The single-message theorem targets another problem. |
| [Moving receiver](RECEIVER.md) | All $2^{18}$ binary histories, 16,384 fractional cases, 514 near-threshold trials. Separate spatial solve on 52 cases. | 69 near-ties needed full refinement. The 92-bit clock always matched the compensated reference. Four mesh clock errors remained at 4,096 cells. |
| [Acquisition](OLDEST.md) | Independent interval upper tests and necessary derivative budgets on nine lengths. Direct short-depth witnesses. Exhaustive toy integer programs. | All nine attained the finite lower price. At N of 256 changing each individual value to one flipped the clock. A second calculation recovered the same costs using 1,536-bit series arithmetic. |
| [Probability of needing more queries](RISK.md) | All two-input budgets through 18, exact adaptive tree counts, independent integration of the limiting constant, finite integer allocations up to 32,768 inputs. | The limiting ratio lies between 0.416105938607 and 0.416105938608. Enumerated two-input probabilities and sampled finite allocation costs test separate parts of the proof. |
| [Unknown areas](BUNDLE.md) | 80 width histories including 14 near-switch inputs, two matched pairs, conventional and positive spatial elimination. | 80 clocks certified. Conventional elimination reverses a decision at 32,768 half-cells. Positive elimination recovers both clocks at the finest two resolutions. |
| [Uncertain phases on irregular 3D cells](MASKS.md) | 512 full histories across 32 geometries and three widths. Reverse-order balance on two seeds. | The early partition proved 95 of 96 minimax depths. Subdividing one ambiguous case gave 96 of 96. Even central solids at an unread interface can change. |
| [Two reservoirs with uncertain moving apertures](PRECISION.md) | Two populations of $2^{30}$ binary inputs. CUDA and CPU forward enumeration. Separately derived Rust interval recursion. | All 2,048 prefix histograms matched. Maximum mass discrepancy at most $4.45\cdot10^{-16}$. This is the large enumeration. The later 3D network was not exhaustively enumerated at that scale. |
| [Two-bank network](NETWORK.md) | All 65,536 binary patterns at n equal to two, with a reversed full-domain reference. 384 additional continuous settings. | Complete event agreement. Peak relative inventory drift $3.01\cdot10^{-15}$ in the binary comparison. The second threshold produced 47 later cuts in the continuous set. |
| [Mixed, persistent and hidden decisions](evidence/histories.txt) | 6,144 settings including 3,840 with no event label in the requested answer. Each checked against the sampled input and simultaneous prefix alternatives. | 2,495 had no complete cut within the decision horizon. 1,956,466 bits paid against at least 1,320,930 necessary. A separate hidden-switch control has a limiting B jump of about 0.008762 at common gate times. |
| [Moving absorbing passages](evidence/moving_histories.txt) | 768 settings and 1,536 alternatives. The full reference also tracks local extinction. | 199,528 bits paid against at least 116,803 necessary. The uniform four-update bound is proved in [FRONT](FRONT.md). Two feeder apertures can still be open after three updates. |
| [Sparse presence queries](evidence/sparse_histories.txt) | 1,920 new cases on four sizes and five laws. Flip all 102,787 omitted presence occurrences in each alternative. | 804,432 vs 843,957 bits for the full-presence policy. Row updates fell from 1,352,690,383 to 1,145,300,327. All five groups at n equal to two used more reads. |
| [One post-seal increment](evidence/memory_histories.txt) | 288 settings and 576 endpoint checks with the full time history. Uniform schedule proven independently by comparison fields. | Expressly supplying every closure time leaves a strict gap between the possible deposits on tick four. Every additional isolated tick divides the hidden part by four. |
| [Bidirectional exchange](evidence/exchange_histories.txt) | 289 dyadic inputs and 1,536 new settings from three sizes, four rates of advance, two activation levels, two threshold pairs and 32 seeds. Check both prefix endpoints in addition to the actual input. | 661,440 bits vs at least 275,968. In the four-speed set, 696 settings retained a route. No endpoint changed a side clock there. Directed examples below were required. |
| [Paired comparison](evidence/weighted_histories.txt) | A further 1,536 settings on a separate seed range with both acquisition strategies and both endpoint checks. | 660,960 bits fell to 548,541. The lower diagnostic gives 275,968. Both policies agreed with the full comparator. 691 settings retained a route. |

These are counts of parameter settings. Seeds are deliberately reused across speeds, thresholds and solvers. The two simultaneous endpoints do not cover every completion of a rectangle in a nonmonotone law. The forward interval argument supplies that guarantee. The [network tests](tests/network.rs) and [exchange tests](tests/exchange.rs) compare binary64 reference values with up to $10^{-12}$ slack for the independent iteration, $10^{-13}$ for late increments. Event ticks are compared exactly. The recorded full references are [network](examples/network_reference.rs) and [exchange](examples/exchange_reference.rs). Numerical checks can detect implementation defects. They cannot establish a continuum theorem or prove an asymptotic by regression.

### Target the places a random test will miss

* At one site per bank, the four corners of a dyadic rectangle have gate ticks 2 and 3. A feasible interior has 2 and 2. A separate binary change at one neighboring site reverses the order of cumulative uptake between the first two ticks. [EXCHANGE](EXCHANGE.md) gives the actual inputs.
* At $\theta=23/16$, thresholds $(13/16,16)$, $x_0=0$, the two recorded $x_1$ values near 0.99463011 produce identical 38-bit transcripts. The second aperture closes at tick two or three. Gate one closes at four and gate two stays live. The unresolved disconnection changes B by roughly $4.2\cdot10^{-10}$ through tick twelve, inside the $10^{-5}$ budget. The [second boundary control](tests/exchange.rs) uses 16 bits and includes both a tick-one and a tick-two closure. The correct solver may leave these events unresolved.
* At $x=(565/2507,0)$ the first gate is at $15/32$ on tick one. The bounded reader refuses after 104 digits. Changing the first coordinate by $\pm 2^{-32}$ produces gate schedules $(2,6)$ and $(1,10)$. This illustrates why a finite digit cap cannot silently commit a likely branch.
* A different adversary has an unreported root capture that **must** be resolved to control the intrinsic trace. [HIDDEN](HIDDEN.md) uses the observable jump across an adjacent pair of feasible histories. Its fixed-parameter search family shows why a universal small ratio to the shortest certificate is impossible without a restriction on adverse alternatives.
* The long-lag regression at tick 64 and width $2^{-70}$ has zero ideal information cost. The initial implementation spent 98 digits before discovering that it could not represent a narrow enough interval. The corrected implementation makes no private query and reports arithmetic refusal. Exact public arithmetic and the implemented f64 output type have different limits.

## What accepts a result

All binary prefixes denote closed cylinders. Independent coordinates permit both expansions of dyadics. Queries start at one for shape digits. Presence, when uncertain, is digit zero and costs one bit. The callback never provides a concentration, event or precomputed sensitivity. Addresses can name two banks of side $2^{20}$, hence $2^{61}$ possible tips. Only the explored diamond is constructed. Measurements on that virtual size are local certificate costs. No run materializes all $2^{61}$ tips.

The [network implementation](src/network.rs) uses a positive row equation on a local graph. Interior links to omitted neighbors remain on the diagonal. On the right side each exterior value is bounded independently by zero and a uniform concentration ceiling. Each iteration intersects the current interval with the outward row update, at most 96 sweeps. A possibly absent row in a future inverse may have zero lower value. Unknown moving tips retain the possibility of no additional loss. Interval subtraction propagates the opening and the exact positive part clips at closure. Saturated gates expose the former contact as a sink. Once B is disconnected only its scalar solute and precursor update affect the target. The full reference retains the rest of the fluid for balance checks.

A gate is certified when its lower dose reaches threshold or its upper dose is strictly below it. Otherwise the reader must refine or refuse. The same principle applies to relevant hidden captures. The output acceptance uses the maximum full interval width across requested ticks. The reverse solve in [adjoint.rs](src/network/adjoint.rs) uses the stored diagonal enclosure for that tick, row-sum bounds and the next adjoint as load. It proposes probes and supplies lower diagnostics. No logarithm, estimated return, timing or guessed derivative can authorize an event decision.

The [exchange solver](src/network/exchange.rs) instead eliminates the satellite separately on every tick and recovers its inventory. Complementary contacts, current flow and intrinsic deposits are distinct. The Schur formula and monotonicity of $h/(4-h)$ allow interval bounds on one solve. Interval subtraction of the uncertain proposed deposit from the uncertain height then covers either order in the next solve. Direct dense forward products and [symmetry-reduced reverse products](src/network/exchange/profile.rs) agree on all 24 small profile controls.

These enclosures assume finite representable inputs in the supported range, IEEE binary64 round-to-nearest basic operations, outward neighboring floats, no fast-math reassociation, no overflow and no flush-to-zero on relied-upon tiny quantities. Geometry prefix endpoints through 52 digits are dyadic. The shape quadrature additionally needs correctly rounded square roots. A bounded reader can refuse due to width, unresolved events, precision or radius caps. Assertions check preconditions and invariant violations. The real-arithmetic theorems allow arbitrarily deep prefixes and exact comparisons.

### Acquisition policies and actual costs

* In the first network family, **observe** doubles the radius and uniformly queries twice the radius in digits. **adaptive** uses two first-column passes and can omit presences. **guided** reads local presences and prices the first unresolved decision or widest B observation using a reverse solve, marking near the maximum or jumping by a lower sensitivity estimate. **sparse** permits unread presences and uses 32 bisections of a common contribution cap. It accounts for the factor one half in a known moving height. The full-ball version of the proof has separate marking and exterior tests.
* For 36 common fast-law scaling rows, paid bits total 37,280 [uniform](evidence/uniform.tsv), 11,022 [first column](evidence/network.tsv), 9,400 [guided](evidence/guided.tsv), and 6,820 [sparse](evidence/sparse-guided.tsv). The moving variant originally regressed from 9,071 to 9,302. Correcting the known height slope reduced it to [8,223](evidence/sparse-moving.tsv). A separate below-jump hidden test left 149 presences unread with 1,871 bits purchased and a 1,183-bit lower diagnostic.
* In [memory.rs](src/network/memory.rs), all presences and the public three-digit x prefix are free. Only private z digits cost. A numerical support-function estimate guides the depth, starting at roughly $L+2\log_2 m-17$ and raising the level by two. There are at most 49 paid digits per site, radius at most 26 and ticks four through 256. Only the requested late increment is returned. The [80 measured rows](evidence/memory.tsv) do not imply the ideal strategy is a finite optimal decision tree.
* For exchange, the base policy starts near the requested number of bits plus three and advances by four. The [weighted variant](evidence/weighted.tsv) changes the starting level by the estimated support size, uses a smoothed distance correction through the last gate test reached or last connected tick, and increases the level based on failure width. Neither policy gets the future event history. The corrections are proposals. The ideal three-quarter rule in the proof bounds theoretical reads, independent of these finite heuristics.
* In the 144 paired scaling rows, [base](evidence/exchange.tsv) versus weighted changes paid bits from 176,916 to 155,020. Reads improve on 125, tie on 13 and regress on six. Row updates rise from 37,645,483 to 46,621,838. This tradeoff matters when acquisition is cheap. The policies differ on multiple choices and the comparison does not isolate one causal factor.

In the network tables the reads column counts presence queries alone. Add digits for total cost. Opened counts affirmative presences. Exchange and memory have no presence query and report total reads or paid_bits directly. Updates include reverse solves and the lower-bound diagnostics. Adjoint is a subset of updates. Front updates track separate aperture visits, including absent or sealed sites in the moving solver. The cost counters do not count scalar late recurrences, sorting, allocation, cap searches or every floating operation. The timing includes those operations. Buffer bytes are peak owned vector payload excluding stack, allocator overhead and generation of oracle answers. Diagnostic bytes are a separate allocation for marginal gains. Timing columns are nonportable.

### Why the necessary column is a lower bound

A successful transcript must also control tick one. Use a grounded restricted inverse at the largest possible tip sink to bound all first-step columns from below. For the initial laws multiply by $1/2$ as a uniform concentration lower bound, or $1/3$ with moving contacts. Before reading presence the rate range is at least one. For a true present site, after q reads including presence the minimum remaining reciprocal-rate width is $1/[2(2^q-1)]$ for $q\ge1$. It occurs at the lowest possible prefix. A moving height has width $2^{-q}$, which is at least as large. For a tip not known present by the successful reader one can relax to zero width after the first read. The successive guaranteed residual widths are represented by decreasing marginal gains. Truncating after 30 digits and allowing the best gains to be discarded first only weakens necessity.

For a second bound, keep actual presences fixed and use the full B dose on the actual event branch. Omit any not established present. The lower adjoint multiplies a uniform positive concentration floor at each participating time, obtained from the initial row-sum minimum and then the predecessor minimum plus release divided by four. For moving geometry retain only tick one because feedback reinforces its sign. Hidden cases use this extra argument only below $9\cdot10^{-7}$, where the trace forces every relevant event. At a present tip the first query alone gives no length precision. Relax the first two marginal gains from $(0,1/3)$ to $(1/6,1/6)$ and use the decreasing reciprocal-width gains thereafter. Take the maximum of the two bounds.

For the late-only measurement, the response uses one impulse at B on tick three, restricted lower adjoints and the first perturbation of at least $(37/108)2^{-d}/16$ at d digits. Use normalized tolerance $\epsilon 4^{T-3}/3$. In exchange the first dose derivative is $(K_{B,i}+K_{B,i'})(c_i+c_{i'})/2$. Both factors are minimized by globally half-open passages with grounded exterior when computing the restricted lower bound. Half-width marginal gains apply in both cases. Retain only 32 per coordinate. Compare downward sums of the smallest remaining gains to an upward budget. These diagnostics may miss many necessary bits. They are neither estimates of mean cost nor exact optima.

## Review of the finite-residence extension

Separate critics challenged the lag signs, low-storage constants, spatial discretization, large-bank bounds, conditional digit costs and order of limits. The integer certificate for 91 versus 92 survives only a small volume margin on the moving case. A reviewer caught a missing first-return allowance for long histories on one refinement path. The corrected path retains an extra input as a sentinel. A unit test starts with the first omitted impulse. Two reviews of the probability argument reproduced the constant by separate calculations through 60 and 64 offsets. One review proposed the three-shell pair, independently checked here with directed bounds and two forms of spatial elimination. Details of each adverse result, including the unstable fine mesh, remain in [the governed log](climb.tsv).

The fixed-specimen solver experiments described in this section use Rust on CPU. They use sequential arbitrary-precision refinement, narrow one-dimensional eliminations and small decision frontiers. The exhaustive replay independently reruns the older CPU census against archived GPU results. No new GPU comparison is implied.

## Adversarial review and remaining obligations

Read-only reviewers separated the moving proof, search obstruction, novelty audit, actual reference assembly, finite algorithms and profile checks. The root retained the proof and evidence decisions. Reviews caught a missing hydraulic path condition on neighboring feedback, the need for polynomial growth about **every** center, the need to minimize bounds column by column, a first-advance constant that depends on the public kinetic class, the loss of uniformity in a fixed-speed corollary and the two finite arithmetic issues above.

Independent spot checks included 420 rational network replays, exclusion of 2,277 shorter allocations in the first family and 10,130 in the moving family, 3,969 translated memory cells, and 20,481 low-depth exchange rectangles. The last proof and reference checks included independent rational elimination and high-precision spectral evaluation. These private scratch calculations were additional reviews. The checked-in Rust experiments and source-linked arguments are the reproducible evidence. No reviewer is a substitute for formal verification or external peer review.

| Remaining issue | Boundary of the result |
|---|---|
| General geometric uncertainty | Unknown placements, reacting walls or arbitrarily thin rough paths need more than a Hausdorff or volume bound. [APERTURE](APERTURE.md) and [TRANSFER](TRANSFER.md) specify the covered spatial comparisons. |
| Continuum limit | The [finite-residence extension](TRANSIENT.md) has a uniform small-storage comparison along common branches for fixed horizons, and a counterexample at an event. Time refinement, general moving domains and joint growth of horizon and resolution remain open. |
| Other feedback laws | Sign cancellation, long-range kinetic dependencies without hydraulic control, changing off-diagonal geometry without the stated contacts, reopening, unobserved remote switches and uncompensated advection are open. |
| Time and precision | Exact ties can require unbounded observations. Changing the output or oracle, including making seeds, aggregate queries or chemical states free, changes the theorem. The two-bank acquisition estimates use fixed T except the isolated scalar tail. The connector and probability results have separate long-history limits. |
| Distribution and random access | The worst-case certificates impose no prior. The sharp probability comparison separately assumes independent uniforms. They do not establish that a learned generator samples the physically correct conditional distribution or is consistent under every refinement order. Earlier replay tests concern their own finite models. |
| Performance and physics | No general linear-time implementation, measured mineral calibration, stochastic PDE confidence bound through all events, production renderer change, or infinite-zoom frame rate follows. GPU use is recorded in [PRECISION](PRECISION.md) and log row 75. |
| Originality and proof | The [claim chart](PRIOR_ART.md) identifies direct precedents and remaining candidate contributions. External peer review, formal proof checking and broader prior-art coverage remain open. |
