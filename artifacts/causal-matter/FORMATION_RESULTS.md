# How much formation can we skip?

**About a quarter of the counted work on sustained feeds, and about a fiftieth when the exterior fluid changes frequently.** Starting with an empty specimen, the same solver passed two sealed sets of sustained exposures prepared by the same independent challenge author. It took 153.59 seconds instead of 197.85 on the paired T4 tests. All 8,892 readings passed. In a separate experiment it could even answer questions about the interior at times it had skipped.

These are results on a [fixed 3D numerical model](MINERAL.md). They measure a shortcut in time. We still build the spatial grid, take ordinary steps through the initial influx, evaluate intermediate stages on the whole grid and check the error before taking credit. The theorem guarantees the requested accuracy in real arithmetic, conditional on accepting a block or restoring the ordinary path. **The amount saved is measured.** There is no guaranteed positive saving for every exposure.

[Run a new exposure](FORMATION.md) · [Reopen a saved history](CUTS.md) · [Inspect thin slices](REGIONS.md) · [Reproduce the evidence](VALIDATION.md) · [Check the claim against earlier work](PRIOR_ART.md)

## Both tests of the same solver

The question was set before the feeds were opened. Could we save 20% by the ratio of total work across all meshes on the sustained group, and also run faster? [The lock](ALLOT_PROTOCOL.md) specified a separate frequent-change group. Each group contains ten programs at 16³, 32³ and 64³. All programs contain both reagents from the first exposure. Each starts clean. The unit cube stays the same physical size when refined.

| Feed group | Runs | Original readings | Saving after charges | Ordinary time | Checked time | Time ratio |
|---|---:|---:|---:|---:|---:|---:|
| [Sustained, primary](evidence/allot_main.tsv) | 30 | 4,332 | 24.37% | 98.24 s | 75.40 s | 1.303× |
| [Sustained, replication](evidence/confirm_main.tsv) | 30 | 4,560 | 22.68% | 99.61 s | 78.19 s | 1.274× |
| Both sustained groups | 60 | 8,892 | **23.52%** | 197.85 s | 153.59 s | 1.288× |
| [Frequent changes, primary](evidence/allot_renew.tsv) | 30 | 8,664 | 2.09% | 66.80 s | 65.57 s | 1.019× |
| [Frequent changes, replication](evidence/confirm_renew.tsv) | 30 | 8,664 | 2.48% | 65.82 s | 64.44 s | 1.021× |
| Both frequent-change groups | 60 | 17,328 | **2.28%** | 132.62 s | 130.01 s | 1.020× |
| Combined | 120 | 26,220 | **14.98%** | 330.47 s | 283.60 s | 1.165× |

From the [pooled timings](evidence/growth_joined.tsv) and [individual arms](evidence/growth_summary.tsv). No protected run in these four groups rolled back. The largest absolute difference against the independently stepped reference was 0.000012402, with a largest predicted allowance of 0.001882 against a 0.01 tolerance. The largest measured balance residual was below \(5.61\times10^{-15}\). The [drop-one audit](evidence/growth_deletion.tsv) removes every size of one schedule together. The minimum sustained saving was 23.17% in the primary and 21.62% in the replication. Neither result relies on a single schedule.

## Which jobs benefit?

| Side | Sustained work saved | Sustained speed | Frequent work saved | Frequent speed |
|---|---:|---:|---:|---:|
| 16 | −0.79% | 1.001× | −1.99% | 1.005× |
| 32 | 16.19% | 1.148× | −0.69% | 0.982× |
| 64 | 23.78% | 1.297× | 2.38% | 1.022× |

The 64³ jobs account for **96.81%** of sustained ordinary work. Weight each job equally and the average saving is **12.97%** on sustained feeds and **−0.11%** on frequent feeds. The policy declines every 16³ case and pays overhead anyway. At 32³ and 64³, all 80 sustained timing pairs favored the protected method. Neither size is a limit as the mesh is refined indefinitely.

The sustained programs include five single exposures in each cohort and five with earlier feeds. The same challenge author prepared both sets before disclosure, drawing distinct seeds from a single family of connected channel geometries. Sustained exposures tend to have many active exterior contacts and substantial amounts of both reactants. Mesh refinements repeat the same programs. These are 40 distinct programs across the two conditions. Related groups and fixed cases cannot support a population success probability. A different author supplied the [outside tests](OUTSIDE.md). Those exploratory cases saved 24.48% on sparse or strongly imbalanced feeds and 10.80% on sequences of 8–12 pulses ending with sustained supply.

No accepted jump in these four groups carried its approximation through a bath replacement. The majority of the gain comes during the last sustained exposure. The [earlier controls](evidence/active_refill.tsv) and the separate rewind case 11 check the actual transfer through a change of baths. It is expensive. Neither a long calendar time nor the presence of both reagents implies that we can skip a large fraction of a schedule.

## Where the work goes

A full solve performs 109,585,395,712 cell steps across the two sustained sets. The checked solver directly executes 70,918,893,568, replacing the other **35.28%** by longer advances. Its [bill](evidence/growth_breakdown.tsv) includes another 9,573,505,792 units for stage evaluations and mixing, 692,675,072 for block operations, 2,434,029,176 for error checks and 194,413,632 for remaining setup and reporting. That leaves **83,813,517,240** charged units, a net reduction of **25,771,878,472**.

A charged unit is the agreed cost of one site in a full pass. Computational work within a pass varies. The [test protocol](ACTIVE_PROTOCOL.md) keeps expensive expressions, allocation, synchronization, transfers, ordinary steps, proposals and monitoring in the independent timing measurement. Both methods build fresh states in each timed run. Two time pairs reverse order, with the median per method pooled before division. Their respective sustained ratios are 1.288 and 1.289. Independent dense scoring, program parsing, process startup and a common warm-up on a different specimen are excluded. GPU input files include code, physical programs and predetermined cutoff markers for the activity measurement. The solver recomputes and checks those markers. No reference answers enter the prediction. Rust timings never enter GPU ratios.

## Why a jump can be checked

1. **Start with the actual physics.** Two dissolved reactants and a tracer enter only through finite exterior baths. Every interface transfers equal and opposite mass. Mineral grows or dissolves, which changes subsequent transport. We monitor the same 72 bath changes, three dissolved means and one mean fill at every exposure, with no relaxed tolerance. At maximum obstruction the diffusivity still has a positive floor.
2. **Propose an endpoint.** A few whole-domain evaluations of the original update predict the end of k steps. The [stage calculation](ALLOT.md) gives a degree of \(\lceil\sqrt{1+1.8144(k-1)}\rceil\) for k≥2. It matches two moments of the discrete map. The leading coefficient needed by this damped polynomial family for the stated fixed transport interval is about 1.81435. This calculation does not certify nonlinear reaction. It limits how much more this particular stage strategy can buy.
3. **Bound the missing path.** The [nonlinear argument](STRIDE.md) uses a quadratic through the two endpoints. It controls signed flux defects, changes in mobility and coupling between reagents and solid. A sign change of the reaction permits a split into two sets of ordinary time indices. Polynomial moment sums cover all those indices at once. The check closes an error estimate for every prefix, including the effect of the inherited discrepancy. Two measured radii below 0.0022 give a reading bound below \(0.0022\sqrt{20}<0.01\). The forecast can choose a poor step without weakening this test.
4. **Pay for mistakes.** On a failed interval restore the last ordinary checkpoint and recompute the affected measurements. Every attempted stage and check stays on the bill. The [first-block calculation](FIRST_BLOCK.md) shows why one cannot simply start taking large jumps immediately with this test. The bound can fail even with a perfect endpoint. It is a limitation of the estimator.

The proof uses the prescribed discrete equations in real arithmetic. The executables use binary64 without outward rounding. Comparing the results and checking inventory tests roundoff on these inputs. It supplies no universal machine-arithmetic enclosure or bound on the continuum limit.

## Was anything happening during the jumps?

Yes. This was checked two ways. The [ordinary reference](evidence/confirm_main_strict.tsv) measured spatially uneven change even after deducting the largest possible contribution of all locally unprofitable blocks on every 64³ sustained run. That deduction is so conservative that it often gives zero on the medium grid.

The solver can [answer for itself](ACTIVITY.md) by accumulating the mineral change over consecutive profitable intervals and paying uncertainty at their ends. That computation uses no fine reference history. We charged it independently, including 20 extra scans for volume thresholds. Every sustained 32³ and 64³ run still had positive lower bounds on both net growth and spatial variation. The median lower bound for the fraction of the 64³ specimen gaining over **one percentage point of local capacity** across those intervals was **96.20%**. The held-out fine trajectories measured a median of 96.61%. The lowest guaranteed fraction at 64³ was 14.65%, in case 503. At 32³ its lower bound was 8.49%. The corresponding median lower bound for a five-point gain was 88.18%. Count all the extra checks, including on blocks they excluded, and the [total saving](evidence/growth_merit.tsv) is still **23.07%**. No extra timing benefit is claimed for the instrumented method.

The [rewind](CUTS.md) and [slice](REGIONS.md) experiments are other optional uses of the same error estimate. They have their own charges and a smaller audit set. They answer questions about mean fill over declared regions at covered times. They cannot recover an arbitrary crystal or a microscopic boundary from its average. A [separate storage experiment](SLABS.md) kept only full coordinate layers for the eight section cases. It used 3,534 bytes to answer all 3,667,872 tested averages within 0.01. The files encode approximations to averages at covered times. They carry no additional credit for skipping work.

## Why iteration mattered

The first solution aimed at simultaneous feeds [saved 2.38%](evidence/active_blind.tsv) under frequent changes. The [second](ENDURING_RESULTS.md) saved 13.89% on sustained conditions. The [third](STRIDE_RESULTS.md) reached 19.88% and lost 4.60% under repeated changes with fourteen rollbacks. Its failure stays in the record.

The fourth lock at `a0bcfdf` preceded disclosure of the [primary programs](examples/skip/reproduce_blind.rs) at `2eb8d54`. Its result was committed at `796b173` before disclosure of the [reserved programs](examples/skip/falsify_blind.rs) at `f7882ae`. Both test sets, the fixed physical reference and the separate [measurement lock](evidence/activity_lock.sha256) are checked offline. Role separation, withheld files and source hashes give internal evidence against tuning on these cases. They do not constitute external replication.

### Was the fourth group simply easier?

Partly. We reran the previous method on the identical 30 primary jobs and crossed its scheduling rule with both stage choices. This is a retrospective control. The change of stage formula includes its damping. The [matched comparison](evidence/growth_crossed.tsv) uses the archived original dense answers and earns no timing credit.

| Interval rule | Polynomial | Charged saving | Jobs cheaper than the old method |
|---|---|---:|---:|
| Third | Third | 21.88% | baseline |
| Third | Fourth | 22.50% | 20 |
| Fourth | Third | 23.85% | 19 |
| Fourth | Fourth | 24.37% | 20 |

The old method would already have cleared the **work** threshold on these inputs. The new pair saved a further **2.48 percentage points** on the same jobs. Most of that gain came from scheduling. On these inputs every alternative passed all readings, with no discarded attempts. The larger jump from 19.88% on the third primary to 24.37% on the fourth cannot all be attributed to the changes in method.

An aggressive **unchecked** all-exposure control saved 71.90% and ran 5.98× as fast on the same sustained inputs. Its maximum observed reading error was 0.000478 or less. It has no deterministic error certificate and ran once per input. That gap is a useful research target. It is neither a safe result for new inputs nor a lower bound on the price of proof. The monitored and unmonitored methods also choose different intervals.

See the [claim audit](PRIOR_ART.md) for close work on multistep composition, stabilized integration, a posteriori error estimation and data structures. The evidence here establishes a useful computation on one interacting system. It does not establish an optimal general solver, measured geology, complete sealing, infinite zoom, or sublinear spatial work.
