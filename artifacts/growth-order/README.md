# What can one grain tell us about the history of a stone?

**[How many chords are needed?](TRANSITION.md)** Lean checks the full change of rate at $a=2k$ for any positive switch count in the common-clock model. [A four-chord experiment](PROBES.md) puts the separation criterion to work on six textured seven-layer stacks. The [formal statement](../../lean/growth-order/GrowthOrder/Transition.lean) and [verification guide](../../lean/growth-order/README.md) give the assumptions and reproducible checks.

**[Which parts have been done before?](PRIOR-ART.md)** The literature check found the two-band response in a probability paper. Following that connection led to [the exact leading coefficient at the quartic clock](QUARTIC.md). At the study threshold, a squared-depth range of $17^n$ requires between $n$ and $n+4$ rays for all translations of the two-band example.

**[Lean proofs and verification guide](../../lean/growth-order/README.md)** cover the 65-pair measurement certificate, exact ray counts for a terminal layer of uncertain width and the sampling transition for arbitrary binary histories. The guide separates the machine-checked statements from the claims that remain on paper. Run `cd ../../lean/growth-order && ./verify.sh` to audit the theorems and compare the simulated inputs.

**Two companion studies** ask [when to measure the rim](PILOT.md) and [what survives a finite detector](APERTURE.md). Under declining access, a radius reading can be worth more before choosing the other rays. On a two-switch quadratic clock the necessary number of rays to retain a constant fraction of continuous-scan contrast changes from order $\delta^{-2}$ to $\delta^{-2/3}$. See the [three-grain measurements](CHECKS.md), the [optimal design proof](DESIGN.md) and the [contrast bounds](RESOLUTION.md).

*Note:* A separate private-snapshot pocket check (`POCKET.md`) is omitted from this public release because it depends on an untracked snapshot.

Start with [the pair of hidden histories](COMPLEMENTS.md). Three unequal seeds compete for material. One sample grows by coating, diffusion, coating and so on. The other uses the opposite law during every pulse. Each grain finishes with the same radius, the same amount of each phase and the same straight path length through each phase at its centre. Yet 94.316% of their newly deposited volume carries different labels. The calculation compares corresponding locations in the two samples.

[How many rays are enough?](RAYS.md) gives a sharp measurement count for the ideal model when only the combined budget is given. If the program has at most $k$ switches, some pair can fool any $k$ continuous scalar measurements. Any $k+1$ distinct phase-specific chords passing through a single chosen seed determine the program exactly. This provides an explicit limit on continuous compression and explains why numerical stability is a separate problem.

[Why crowding matters](SCREENING.md) shows how competition can reverse the original order bounds. For separated equal seeds the amount of reversal to leading order can be predicted with a single scalar for the pulse order and a separate measure of crowding for each location.

## Where the question began

Start with a set of spherical grains far enough apart that they grow independently. Give them two supplies of material. **Coating** adds the same thickness to every grain, so each grain's share of the next bit of material is proportional to its surface area. **Diffusion** in the isolated-sphere limit adds the same increment to each squared radius, so the shares are proportional to radius. Throughout either step, the shares change as the grains grow.

A single grain given the same total mass has to finish at the same radius in either order. A population can remember the order through the division of that mass.

### Results for independent grains

1. **Order sets bounds on the distribution.** Start with nine grains of radius 1 and one of radius 6. Deposit four times the initial mass under each law. Coating first leaves 40.92% of the final mass in the largest grain. Diffusion first leaves 29.44%. Every way of splitting and interleaving those budgets lies between these extremes. The [ordering proof](ORDERING.md) works at once for the largest grain, the largest two, and so on. It extends to two competing power laws for sharing a resource.
2. **What a simulator can forget depends on what happens next.** The populations [1, 4, 5, 8] and [2, 2, 7, 7] match in count, total radius, area and mass. Those totals stay identical through any amount of coating. Measure their areas after the same diffusion dose and they separate. The [identification proof](INVERSE.md) shows how many exact readings suffice to identify an arbitrary finite population. A [solver for four grains](recover.mjs) illustrates both recovery and sensitivity to rounding.

All results assume spherical grains with positive radii, equal density, a shared bath, no contact, and no births or losses. The two original results above exclude mutual screening. The new experiments include it by solving for the total uptake on each sphere and distributing that uptake uniformly over its surface. This preserves exact concentric layers in the ideal model. The separate Paragenesis check includes surface texture. These are mathematical experiments, with no claim of experimental mineralogy or research priority.

## Reproduce

Run from this directory with a recent Node.js installation and Python 3.10 or newer. No package installation is required.

```sh
node --test test.mjs *.test.mjs
node audit.mjs
node noisy-scan.mjs
node ray-collision.mjs
node discover.mjs
python3 resolution.py
node pilot.mjs
python3 aperture.py
```

[model.js](model.js) solves a single scalar equation per pulse. [test.mjs](test.mjs) compares it with direct integration of the continuous allocation law. [audit.mjs](audit.mjs) prints the fixed seed, the interleaving sweep and two worked examples. [inverse.test.mjs](inverse.test.mjs) exhausts the integer four-grain cases from 1 to 10 and checks sensitivity to rounding. [FINDINGS.md](FINDINGS.md) records the numerical observations.

[discover.mjs](discover.mjs) solves both complementary programs from geometry and writes JSON to standard output. [ray-collision.mjs](ray-collision.mjs) independently finds a second pair that agrees on six particular rays. [noisy-scan.mjs](noisy-scan.mjs) tests the outside-in algorithm on 64 additional cases. See [rays.mjs](rays.mjs) for both inverses and [the frozen fixture](rust-complements/complementary_growth.json) for the two seven-pulse layer stacks.

### Optional Rust verification

From the study directory run

The standalone Rust collocation and probe modules are archived in [rust-complements/](rust-complements/) along with the frozen fixture [complementary_growth.json](rust-complements/complementary_growth.json).

[The test module](rust-complements/complements.rs) independently recomputes the shell boundaries by collocation and checks the engine's existing spatial layer queries. It has no effect on production rendering.
