# Opposite histories can hide inside the same measurements

Two histories start with the same grains. At **every value of cumulative deposited mass** at which one uses coating, the other uses diffusion, and vice versa. Their phases A and B are conserved labels on the new material. How much could we measure on the finished objects and still fail to distinguish the histories?

## A topological existence result

Fix total dose $M>0$. A schedule is a binary function of cumulative deposited mass on $[0,M]$. Suppose the experiment admits every such piecewise-constant schedule with at most $d$ switches. Let $F$ return $d$ real numbers, and assume it is continuous in the interval lengths, including the deletion of zero-length pulses. Splitting a pulse without changing the law has no effect.

**There exists a schedule with at most $d$ switches giving exactly the same $F$ as its pointwise complement.** The two schedules differ almost everywhere. They share their switch positions. This is existence for some common readings. It does not prescribe their values.

**Proof.** Pick $z=(z_0,\ldots,z_d)$ on the unit sphere $S^d$. Assign interval $j$ mass $M z_j^2$, in order. Use A when $z_j>0$, B when $z_j<0$, and skip zeros. Merge adjacent intervals of the same law. The map from $z$ to the observations is continuous. In particular, changing a sign passes through a pulse of zero mass. Replacing $z$ by $-z$ complements the schedule. The Borsuk–Ulam theorem says some antipodal points have identical observations. □

This is the sphere construction in the [Hobby–Rice proof by Pinkus](https://pinkus.net.technion.ac.il/files/2021/02/hr.pdf), also illustrated in [Chèze's treatment of fair division](https://arxiv.org/pdf/1703.09804#page=2). Here a measurement may depend on the entire nonlinear, interacting trajectory. A parcel's recipient changes with the earlier schedule. No fixed density on the time line is needed. The proof uses a classical theorem. We make no claim of priority for this application.

## What mass conservation buys

Use the [interacting sphere model](SCREENING.md). Let $A_i,B_i$ denote the material deposited on grain $i$ under each law. Each starts with radius $r_i$, and grows to $(r_i^3+A_i+B_i)^{1/3}$. The spheres stay apart, and capture rates vary continuously with radii. The harmonic boundary problem is smooth under small changes of these disjoint spheres. On a compact set with positive clearance its rates are locally Lipschitz, so finite flows vary continuously with duration.

All $2n$ inventories sum to $M$. Matching $2n-1$ numbers matches the last one too. Thus **at most $2n$ pulses suffice** to match both inventories on every labeled grain, hence all final radii. Summing the A inventories across grains also forces the global A budget to equal its complement, so both laws deposit $M/2$ in each history. Equal density is assumed.

Under A, the radial increment is common to every grain. Include **one additional observable**, the accumulated A thickness on any one grain. This fixes the A thickness on all grains. Matching the radii then fixes all B thicknesses as well. **At most $2n+1$ pulses suffice to match every material's path length through each centre.** Each straight central chord samples twice each radial thickness. With constant, phase-specific extinction coefficients this matches direct Beer–Lambert transmission at every wavelength. This excludes refraction, multiple scattering and interface reflection. A common cap applied afterward can hide which phase ends each program from direct surface sampling.

For the numerical specimen all schedules are admissible. At any time the sum of the radii of grains $i,j$ is bounded by $2[(r_i^3+r_j^3+M)/2]^{1/3}$ by concavity. This lies strictly below their centre separation even allowing an extra 0.12 on both radii for the common cap. A discontinuous event such as a sudden irreversible change of connectivity would require revisiting the continuity argument.

## How much internal disagreement can survive?

The theorem guarantees opposite *timing*. It does not automatically give opposite labels in space. Let $a_i,b_i$ be the two inventories agreed upon for grain $i$. The volume that can be labeled differently inside that grain is bounded by

$$D_i\le 2\min(a_i,b_i).$$

Indeed A can lose at most its entire volume or the space available under B, whichever is smaller, and it must gain the same amount elsewhere. Sum this bound over grains. It applies to **every** spatial rearrangement with the same inventories, even ones that cannot grow as concentric shells.

There is a stronger limiting result. Fix a finite list of continuous readings, including the inventories. Take nearly equal seeds with radii tending to the same positive radius, while their pairwise separations tend to infinity. The two complementary schedules guaranteed above can be chosen so the fraction of newly deposited volume with different labels tends to **one**.

To prove this, in the equal noninteracting limit every grain receives exactly $m/n$ after total dose $m$, independently of the schedule. The space of schedules with at most $d$ switches is compact after allowing zero lengths, as in the sphere construction. Continuous dependence on initial radii, pulse lengths and separation is uniform on that compact family, using the uniform flux estimate in [SCREENING.md](SCREENING.md). Thus, at every switch, on every grain and for every one of these schedules, accumulated deposits differ from $m/n$ by at most $\delta$ with $\delta\to0$. In the coordinate of deposited volume on a grain, corresponding material boundaries in the two histories are at most $2\delta$ apart. Outside the union of these boundary gaps, the histories occupy opposite phases. The possible agreement is at most $2nd\delta$ in total. The denominator $M$ is fixed. This establishes the limit even through asymmetric, interacting configurations. Large finite $d$ can require very thin bands. An unrestricted continuum of observations and a minimum realizable pulse width are outside the claim.

**Consequence for compression.** A decoder receiving identical observations must give the same answer for both objects. If the true label maps differ on a fraction $q$ of the new deposit, the sum of its two volume error fractions is at least $q$, by the triangle inequality. Its worst error is at least $q/2$. This also holds in expectation for randomized decoding. A fixed finite continuous summary can therefore face worst-case errors approaching one half if sufficiently many episodes are allowed. For a bound with a fixed maximum number of episodes, see [RAYS.md](RAYS.md).

## Constructive witness

Three centres are at $-6.6,0,7.5$ with initial radii $1,1.5,1.9$. The total new reduced volume is 45. Each phase supplies 22.5. [discover.mjs](discover.mjs) starts with trigonometric switch guesses, then solves the nonlinear residuals by damped Newton iteration with increasing integration and multipole accuracy. [The frozen data](rust-complements/complementary_growth.json) retain the input and the two radial histories. The existence proof is independent of whether this numerical search converges.

| Measurement | Six pulses | Seven pulses |
|---|---:|---:|
| Programs | ABABAB / BABABA | ABABABA / BABABAB |
| Largest per-grain inventory difference | $4.1\times10^{-13}$ or less | $1.6\times10^{-13}$ or less |
| Difference in central A chord length | $7.07\times10^{-6}$ | below $10^{-12}$ |
| New volume labeled differently | 94.30415% | 94.31607% |

For seven pulses the switch positions, as fractions of the deposited mass, are approximately 0.02336504, 0.10121373, 0.25023919, 0.47240930, 0.72472334 and 0.92470453. Use the full-precision file to reproduce the match.

Both histories give the following readings to the displayed precision.

| Grain | Final radius | A volume | B volume | Central A path |
| --- | ---: | ---: | ---: | ---: |
| Left | 2.29771710 | 4.93150423 | 6.19930214 | 1.13219753 |
| Middle | 2.56905115 | 7.22847244 | 6.35232641 | 1.13219753 |
| Right | 3.00544916 | 10.34002334 | 9.94837145 | 1.13219753 |

At offset $p$ a shell $[a,b]$ contributes a straight chord of length

$$2\left[\sqrt{\max(0,b^2-p^2)}-\sqrt{\max(0,a^2-p^2)}\right].$$

At $p=2.56$ in the right grain the A paths are **2.44178644 and 0.70916090**. The difference is easy to detect from an off-centre line. The matching observations never included this line.

Intersecting the computed shell intervals in **cubed radius** gives 42.44223043 units of spatial disagreement. The inventory bound gives 42.46440417 units, so these opposite histories achieve 99.9478% of the upper bound for **these** inventories. The fraction refers to the growth between the seeds and any common cap. The numerical residuals describe the finite solve. A rigorous error enclosure for a particular root of the untruncated equations would require further analysis.

A control moves both first switches by 0.003 of total mass, preserving the global A and B budgets. The largest inventory difference rises to 0.01341 and the central A path difference to 0.00414. Equal budgets alone do not explain the coincidence.

## Replaying this result in Paragenesis

The [Rust tests](rust-complements/complements.rs) take two independent routes. First, surface collocation enforces the harmonic boundary conditions at Chebyshev nodes. Gaussian elimination gives the fluxes, and a fixed-step integration advances the radii. This avoids the JavaScript re-expansion formulas, iterative matrix solve and cubed-radius integration. Replaying only the geometry and switch times at degree 20 and 128 steps per pulse recovers the saved boundaries to within 3.41 × 10⁻¹³.

Separately the spatial test binds the saved layers to the existing BotryoidField and Chronology, labels events by the two schedules and adds a shared outer coat of 0.12 mm. At 300,000 deterministic sample points it checks outer and previous signed distances, seed and cap agreement, and which buried event owns each point. The engine includes its ordinary surface relief. Among 68,671 samples of new material, 64,722 have different phase labels. This sampled 94.25% is distinct from the exact integration of the idealized shell intervals. Matching gross observations and centre paths was tested on the smooth model only. The engine test exercises recorded geometry and ownership under texture. It does not invoke full radiative transfer or alter the production growth law.
