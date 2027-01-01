# Growth order · experiment log

**Hypothesis** Two growth mechanisms can leave different size distributions even when each deposits the same specified mass in either order.

**Success metric** Match a direct integration of continuous allocation. Check conserved mass, the one-sphere control, and split-dose invariance. Compare the share held by the largest k spheres for every k. Seek a proof or a reproducible exception.

## Run 0 · Change the clock

For one sphere of radius 1, adding 1 to radius and adding 3 to squared radius in opposite orders yield √7 and 3. The totals differ. This is a fixed-exposure control.

I changed the independent variable to deposited volume, in units of 4π/3. A scalar root search on each pulse with the same input doses now gives the same final radius for one sphere and for a pair of equal spheres. Starting from [1, 2] with 9 units per pulse, the larger sphere takes 75.3864% after coating then diffusion and 72.5234% after the reverse. These percentages include the initial material.

The next check is whether that ordering holds at every rank, for arbitrary populations and interleavings.

## Run 1 · Two numerical routes

Implemented a bisection solve for the radius increment shared by all grains in the appropriate coordinate. The comparison integrates the normalized individual mass rates directly with fourth-order Runge–Kutta. On five unequal grains through six pulses, using 2,048 steps per pulse, the maximum absolute radius discrepancy was 4.0 × 10⁻¹⁵. All five controls passed, including split doses, a change of units and finite reaction lengths.

Agreement eliminates a likely numerical artifact. It leaves the question of more than two pulses. Test all interleavings of four pulses of each type and bound them analytically.

## Run 2 · Population ordering

The seeded audit tried all 70 interleavings of four A and four B pulses. Each type had four uneven parts in fixed internal order and every schedule kept both budgets fixed. The 481 pools included 1,024 grains in the largest run. Across 33,670 histories and 347,130 top-share checks, the largest excursion beyond either bound was 5.56 × 10⁻¹⁶ or less. The largest relative mass error after any pulse was below 2.56 × 10⁻¹⁵. Seed 1436254 reproduces the sweep.

The exchange proof in [ORDERING.md](ORDERING.md) gives a reason for both extremes. Sorting from the end makes each comparison survive just one kind of later growth. With nine small grains of radius 1 and one of radius 6, adding 900 units per law changed the largest grain's final share from 29.44% to 40.92% by reversing the order. These are model predictions.

The next test asks which population summaries can predict future growth. Seek different populations that an entire coating experiment cannot distinguish.

## Run 3 · Measuring a hidden size distribution

The populations [1, 4, 5, 8] and [2, 2, 7, 7] have the same count and first three power sums. Uniform coating preserves those equalities at any dose. Diffusion gives their mass curves the same initial slope but different curvature with respect to the squared-radius increment. At a dose of 702 the reduced areas are 188.01221629 and 188.26741313.

[INVERSE.md](INVERSE.md) shows that one such exact reading, combined with the three starting sums, identifies any four positive radii. The four-grain solver used only these aggregate data and the known dose. Its largest absolute radius error was 9.60 × 10⁻¹⁰ or less across all 715 multisets with radii drawn from the integers 1 through 10. Each probe doubled the starting mass. An additional noninteger example retained its solution across three choices of units.

Rounding the second reading to 188.267 makes the two grains of radius 2 look like grains of radii 1.9522 and 2.0487. A reading of 188.27 is already incompatible with the other exact totals. That limits the practical claim. The study stops at identification for ideal noiseless measurements. A separate physical experiment would need to bound errors from shielding, collisions and measurement noise.

## Run 4 · Let the grains screen one another

I switched diffusion to the 3D exterior Laplace problem with fixed collinear centres. Kept both mass budgets fixed. The solver matched a separate two-sphere series on 60 geometries with worst scaled flux error 5.73 × 10⁻¹⁴. The sampled three-sphere boundary residual at degree 36 stayed below 2.57 × 10⁻¹⁴.

Unit seeds at −6, 0, 6 and two doses of 15 reverse the top-share ordering. The two outer spheres together hold 69.433535% for AB and 69.935699% for BA. Refining degree 14 to 22 and steps 64 to 128 shifts the radii by less than 2 × 10⁻¹⁰. [SCREENING.md](SCREENING.md) proves the sign for generic equal seeds at weak interaction. Predicted gap ratio 1.22390341, measured 1.22389213 at separation 50,000.

Next question. Can opposite schedules match every final grain size and both material inventories on each grain even with competition? Test an asymmetric cluster and the topology of the full schedule space.

## Run 5 · Opposite histories with matching observations

The sphere construction in [COMPLEMENTS.md](COMPLEMENTS.md) guarantees matching opposite schedules for a finite list of continuous measurements. I searched for a concrete pair with three unequal grains using a damped Newton solve. Six pulses matched the two inventories on each grain. Seven also matched both phases' central ray lengths within 4.18 × 10⁻¹⁴. The final schedules were replayed at degree 24 and 224 steps per diffusion pulse.

The seven-pulse interiors disagree on 42.44223043 of 45 added volume units. Any rearrangement preserving these inventories has a ceiling of 42.46440417. At offset 2.56 the A paths through the largest grain are 2.44178644 and 0.70916090. Shifting two switches while preserving total budgets breaks the central match by 0.00414. These are direct-path calculations.

Next, use a separate numerical solver on the frozen switches. Bind the results to the Rust engine and check whether its compressed chronology resolves the hidden difference under spatial queries.

## Run 6 · Rust replay and actual layer queries

The independent boundary collocation replay at degree 20 with 128 steps reached maximum boundary error 3.41 × 10⁻¹³ or less, down from 2.98 × 10⁻¹⁰ at degree 12 with 48 steps. Largest independent inventory or diameter-path discrepancy was below 1.61 × 10⁻¹². Spatial sampling using the production layer index and seeded micro-relief matched the outer geometry throughout. Of 68,671 queried deposit points, 64,722 returned opposite material labels. The full release library suite passed 113 tests with one existing private-reference test ignored. Added test-only Rust code.

A blind review of the paired mathematical sections ranked the unlabeled ray strips, ambiguity about which grain each view shows and one wrapped unit. I labeled both ray strips and histories, linked both views to one numbered selector and shortened the difference readout. The paired view uses the seven-pulse fixture, the 0.12 mm cap, and offsets 0 and 2.56 mm on the largest grain.

Next, establish how many readings actually suffice to recover a schedule with a known limit on its number of switches. Check numerical conditioning independently of uniqueness.

## Run 7 · A sharp measurement count and a more stable scan

I derived the lower bound by applying the antipodal argument to any continuous list of readings and proved sufficiency by counting sign changes of the longer radial profile. With at most k switches and only the combined budget known, k + 1 exact A lengths at different offsets through the seed determine the whole common program. [RAYS.md](RAYS.md) gives the assumptions and proof. A second pair of actual schedules matched the first six readings to within 1.3 × 10⁻¹⁴ and separated on the seventh by 0.12982. It uses a different split between the two phase budgets.

The seven-ray inverse recovered both original seven-pulse schedules from any one of the three grains. Worst switch error 5.69 × 10⁻⁹ of dose or less. Rounding to eight decimals left the strict solver unable to resolve any of those six cases. The outside-in method recovered all six with 48 readings rounded to three decimals, worst switch error below 0.000079 of dose.

On 64 additional deterministic cases using 128 measurements with perturbation and rounding, the outside-in solver recovered every word. Maximum error was 0.00005764 in radius and 0.00006661 of dose for switches. The narrowest sampled layer was 0.0522 units. The study stops at ideal straight chords and deliberately resolved bands. Testing actual spectral separability and uncertain geometry would require an additional physical model.

All 20 Node tests passed. The original 33,670-history audit, the new six-ray construction and the noisy scan passed. Refitting both inventory-matched programs regenerated the frozen Rust fixture byte for byte.

The four Rust release integration suites added 11 passes to the 113 passing library tests. One existing library test for a private seed-43 geometry reference remained ignored. Both paired diagrams were checked at widths 736 and 320 in light and dark themes, with the beam centered and displaced by 2.56 mm. All three grain selectors and both path readings agreed with the corresponding shell calculations.

## Run 8 · Separate access, chemistry and pre-existing material

Replayed the neighboring lab's seed-142 control via a pinned read-only harness. The 560.02 versus 823.03 mm³ contrast mixes the measuring chemistry with the order of formation. A common short-reaction-length solve yields 821.55 and 1,023.82 on those frozen shapes. The supposedly changed volume includes 4,873.28 mm³ of initial solid. A checkerboard Fourier error grows by 1.788735 over five sweeps. Four colors reverse that error growth, but simple substitution misses the mass budget. [POCKET.md](POCKET.md) gives controls, limitations and input hash.

Next, replace the assumption that sealing causes a jump with a continuous access model, and ask what finite-resolution observations can still recover.

## Run 9 · The value of knowing the radius before the scan

Derived matching worst-case bounds for continuous rays, power meshes and optimal preselected sites. The ray count for calibrated rims changes from a power to a logarithm to a double logarithm as the closing exponent crosses twice the switch count. An uncalibrated moving rim costs order δ to the negative closing exponent. [PILOT.md](PILOT.md) gives the transfer to coupled state-dependent allocation when late phases share the law.

[CHECKS.md](CHECKS.md) records 601,759 comparisons, high-precision moment checks and a 65-pair test with the original diffusion solver and late access redistribution. A single rim-relative ray retained over 98.97% of each terminal change while any 64 preselected rays leave at least one below 3.04%. The earlier 20 Node tests, audit and noisy scan passed.

The smallest layers are far thinner than a typical image sample. Next, test the effect of averaging over a physical range of rays and determine the point where it changes the scaling.

## Run 10 · A detector can hide the second switch

[APERTURE.md](APERTURE.md) derives sharp contrast for a continuously movable uniform detector in squared offset. A bounded number of switches bounds the number of reversals in the Abel signal, preventing a narrow oscillatory signal from hiding in every translate of a broad averaging bin. For a quadratic clock, at a fixed bin width, worst contrast changes from order δ² at one switch to order δ³ with two or more switches.

The doublet's exact peak in a broad bin is √(8/27) times the squared-band width to power 3/2 divided by bin width. The independent integration checks agreed within 3 × 10⁻⁸ on 32 examples. A smooth bin can suppress more. A matching general lower bound for that last case remains open here. The results concern idealized measurement response, without scattering or refraction.
## Run 11 · Check the geometry in Lean

[The formal project](../../lean/growth-order/README.md) proves exact finite measurement costs for an uncertain terminal shell. The optimal design first takes additive steps across location uncertainty and then geometric steps across width uncertainty. One exact example requires 67 fixed rays or three guided rays. Lean checked the 65 computed pairs as exact dyadic inputs, including the 3.04% fixed ceiling and 98.97% guided floor. Deliberately duplicating the first two rims in a scratch copy made the kernel reject the separation claim.

For a family of two opposing layers at every admissible position, Lean derives the growth exponent from square-root chords. The upper and lower budget inequalities meet in scaling at a = 4. The formal result for general k covers the recurrence and threshold algebra. Relating all k-switch histories to that recurrence remains open in the formalization.

The guard checked 26 theorem dependencies against the standard Lean axioms. The deterministic simulation regenerated all 65 inputs byte for byte. All 20 Node tests passed. The numerical integrator, general many-layer separation, finite detectors and physical rendering remain outside this certificate.

## Run 12 · Arbitrarily many canceling layers

The baseline at 78f0d0e passed 33 theorem checks and reproduced 65 simulation pairs. The sharp quartic bound there applies only to two equal halves. I want the underlying measurement theorem for every positive switch budget, including interfering layers, and a check on its practical value.

Lean checked the cosine telescoping identity and the first k vanishing endpoint moments of the alternating k-band packet, counting the constant. A second proof uses 2b = v + b² for b = 1 − √(1−v) to bound its actual half-chord by 2k√d (m/d)^k for d ≥ m. No Taylor remainder or moment hypothesis is assumed. Next, translate this bound into a limit on arbitrary probe sets and build the converse for all signed runs.

## Run 13 · Counts in the hard direction

The proof now uses actual alternating shells in the admissible signed interval model. Their total disagreement telescopes to one rescaled dose. Lean checks a bound on the depth of any detecting ray and proves the necessary recurrence for any preselected set of real offsets and any positive threshold. The full audit passed all 43 declarations. The converse must handle the interference between multiple separated signed runs.

## Run 14 · Local recovery with interference

A weighted derivative in ray depth inserts a zero at a chosen material depth. Repeating a quantitative mean value argument proves that a small signal on an entire group of 3^k+1 rays would imply a small signed integral even after multiplying out all sign changes. A middle portion of the selected interval contradicts that bound. The case with k+1 nonempty runs uses a separated pair of intervals or a macroscopic run to save a power. The audit passed all 51 theorems. Next, prove there is always a suitable group at the right scale.

## Run 15 · A global scan

For each anchor, propose k+2 disjoint windows. At the last sufficiently thick band, a later band cannot block two of them. A separate seed cluster handles any run wider than one quarter of the recording. The change of units gives a factor √h in a window of scale h. Matching this factor against the k-th power of the normalized width recovers the same exponent as the adversary. Lean checked 60 declarations including both bounds for any class between the alternating examples and the signed interval envelope. Next, discharge both class conditions for actual pairs of binary pulse histories.

## Run 16 · The full transition

The inductive common partition charges changes to each binary program separately. Lean proves the signed run count, endpoint exceptions and realization of the alternating examples. The final theorem now bounds every successful scan from below and constructs a matching one from above, with all three rate functions explicit in inverse dose resolution. All 73 audited declarations passed, including a separate run with zero trust on imports. The 65 simulation inputs match byte for byte. The theorem has large constants in k. The practical test will use a known stack of layer radii to select a few offset probes before seeing the labels.

## Run 17 · Four offsets on textured grains

A plan chosen from known radii by exhaustive search improved the minimum separation of the ideal layers over three controls on all six stacks. It beat all three controls in only 6 of 24 views of the actual textured field at both 4,096 and 8,192 steps. At the finer resolution its worst margin was 0.0330 mm, below the 0.0669 mm of either uniform control. An independent ternary enumeration reproduced the 24 ideal margins to displayed precision. For the next pass, fit the four sites on eight evenly spaced azimuths per stack at 2,048 steps, keeping all labels unknown. Use the original views as diagnostics and judge transfer separately on eight additional directions at 11.25° plus multiples of 45°. Keep the controls and candidate set fixed.

## Run 18 · Calibrate before assigning labels

Using the existing field at eight azimuths to choose offsets raised the minimum separation from 0.1329 mm for the better uniform rule to 0.2731 mm across 48 held-out directions at 8,192 steps. It beat all three controls in 44 of 48 at both resolutions, and in 23 of 24 original views. Some winning plans had zero margin on ideal spheres. All test radii use the saturated relief multiplier of 1.35 in `front_radius`. The unattached fixture has a systematic outward displacement as well as angular variation. A mean displacement might explain the gain. Next compare a round 0.050 mm correction at the same candidate sites, and test whether templates made from calibration views can identify all 128 labelings on the held-out views. Treat that additional control as exploratory.

## Run 19 · Test recovery when the viewing angle is unknown

The extra 96 views exposed a difference between separating labels at a known angle and decoding at an unseen angle. Using the mean of eight calibration views as templates, the calibrated plan missed 24 of 12,288 labels at 8,192 steps. A simpler plan scored the same discrete offsets with a 0.050 mm outward correction to each nominal radius. It had zero misses or ties on those views and the other 72 at both resolutions. The smallest observed gap across the 168 views exceeded 0.0318 mm. A separate exhaustive calculation reproduced all six shifted designs to seven decimals. The complete Rust audit reproduced all 186 recorded rows after refactoring. The default suite passed 126 with two ignored, including a new quick 512-case regression. The opt-in chord audit passed separately. The second ignored test requires a private geometry control. The study passed all 20 JavaScript tests.

This is a diagnostic for the present fixed geometry. It still requires a template table and four path-length integrals. The nominal correction came from looking at this field. The most valuable next check for the studio would use genuinely new shapes and compare errors after a change of material or viewing direction. See [the experiment](PROBES.md).

## Run 20 · Relate separation to measurement error

Lean proves the same transition for disjoint open error intervals and a separate sufficient condition for decoding with imperfect templates. A final layer on its own has exact peak one in rescaled units, so even a continuous scan has a worst-case contrast of order $\delta^{a/2}$. The grouped scan guarantees a constant fraction of that benchmark. Both the standard audit and the run with `--trust=0` passed all 79 named results using only the three permitted axioms. The 65 input pairs replayed exactly. The finite-sample bounds, noise convention and applicability limits are collected in [the theorem guide](TRANSITION.md).
