# How many measurements does a growth history need?

**Under the assumptions below, the sharp answer for at most $k$ switches is $k+1$ continuous real numbers. Any $k+1$ distinct ray offsets inside the original seed of one grain suffice in exact arithmetic.** This remains true when the grains take material from each other through their shared diffusion field.

This is about recovering a binary, common growth program in a known model. It gives no universal recovery result for a natural rock with unknown dynamics.

## What is known

- The initial state, centre locations, two deterministic laws A and B, and **total** deposited mass $M$ are known. Either law may come first. The number of switches is at most $k$. The individual A and B totals are unknown. Allow every such schedule. Identify schedules that differ only at isolated instants.
- Each law advances a selected spherical grain strictly whenever positive mass is deposited. A and B leave distinct, persistent material labels in concentric layers. The grain can be coupled to any number of others. The evolution is causal and unique for each prescribed schedule. Observations vary continuously as switch times vary, including when a pulse disappears.
- The sensor returns the **length in A**, in one selected grain. A line has known perpendicular distance $p$ from its centre. This could model an ideal calibrated contrast measurement with only A contributing. Seed, other grains and any cap are excluded. A single generic brightness value with unknown scattering does not supply this observable.
- The measurement count treats each real output as a scalar. No final radius, terminal phase or switch location is given to the inverse. A discontinuous stored word is outside the class of continuous measurements. If both budgets are fixed separately, the upper bound still holds. The lower bound below uses the larger schedule class.

## Why fewer can fail

Take any continuous list of $k$ measurements. The [antipodal construction](COMPLEMENTS.md) gives a complementary pair of programs with at most $k$ switches sharing every one of the measurements. Give any redundant outputs value zero if there are fewer than $k$. Thus no such list distinguishes every allowed schedule. The lower bound concerns the entire measurement map, including any adaptive choices that preserve continuity.

## Why one extra ray is enough

**1. One grain records the common program.** Let $R_0$ denote its seed radius. Its radial indicator $u(r)$ is one in phase A and zero everywhere else. Beyond its possibly unknown final radius use zero. If two schedules differ, there is a first positive interval where they differ. Their states at its beginning coincide. Both increase this grain's radius strictly over that interval, so the two labels differ over a common radial interval of positive length. With persistent layers this cannot be erased. Hence the entire A indicator determines the program. Even the length of a final B pulse is fixed by the known total dose once the prefix is known.

**2. The difference has few sign changes.** Consider two candidate profiles. Label the one with the larger final radius $u$ and the other $v$. In $R_0<r<R_{\rm larger}$, $u-v>0$ requires the longer profile to be A, and $u-v<0$ requires it to be B. Ignore zero intervals. Each change of sign requires a switch of the longer profile. There are at most $k$. This is why we can leave the final radius unmeasured.

**3. Chord kernels separate the sign changes.** For $0\le p<R_0$, changing variables to $x=r^2$ and $a=p^2$ gives the A length

$$L(p)=2\int_{R_0}^{\infty}u(r)\frac{r}{\sqrt{r^2-p^2}}\,dr
=\int_{R_0^2}^{\infty}u(\sqrt{x})(x-a)^{-1/2}\,dx.$$

For $m$ distinct $a_j$ any nontrivial combination of $(x-a_j)^\lambda$ with $\lambda<0$ has at most $m-1$ zeros counted with multiplicity on $x>\max a_j$. To see this, discard zero coefficients and divide by the first power $(x-a_1)^\lambda$. Differentiate. Removing the common nonzero factor $\lambda(x-a_1)^{-\lambda-1}$ leaves at most $m-1$ shifted powers of exponent $\lambda-1$ with coefficients multiplied by $a_j-a_1$. Induction from a single term and Rolle's theorem give the bound. This is the same Chebyshev-system idea as in the [population inverse](INVERSE.md).

Suppose all $k+1$ lengths agree. Put $H(x)=u(\sqrt x)-v(\sqrt x)$. Then the integral of $H$ against each kernel vanishes. If $H$ were nonzero with $s\le k$ sign changes, choose $s+1$ of the kernels. Some nontrivial linear combination vanishes at one chosen point of each sign transition, by $s$ homogeneous conditions on $s+1$ coefficients. By the zero bound those zeros are simple, with no others. Choose its sign to agree with $H$ on the first nonzero interval. Its product with $H$ is nonnegative and positive on a set of positive length, a contradiction. Thus the profiles and schedules coincide. □

The proof establishes uniqueness and the minimum count for the specified class. It does not establish good conditioning, finite-bit recovery or a universally convergent numerical method. The ingredients include the classical [Hobby–Rice construction](https://pinkus.net.technion.ac.il/files/2021/02/hr.pdf) and the Abel transform. [Deutsch, Notea and Pal](https://doi.org/10.1364/AO.28.003183) studied piecewise constant radial reconstruction. We have not established priority for the sharp statement here.

## Two different numerical tests

**Six measurements can collide.** [ray-collision.mjs](ray-collision.mjs) solves for a second pair of schedules on the three-grain geometry. It uses only the first six offsets in the following list, expressed as fractions of the initial radius of the largest grain.

$$0,\quad 0.4,\quad 0.7,\quad 0.86,\quad 0.955,\quad 0.99,\quad 0.9999.$$

At an independent refinement of the spatial degree and time subdivision the first six A readings agree within $1.3\times 10^{-14}$. The seventh differs by 0.12982. This pair has a common total dose and different A totals. The separate [inventory-matched pair](COMPLEMENTS.md) has equal budgets and matching central rays. Those are different constructions.

**Seven measurements can identify.** [rays.mjs](rays.mjs) fits the A boundaries without assuming an outer radius. The alternating ends of the A intervals are unknown. A partial chord to each boundary is $2\sqrt{r_j^2-p^2}$. Its derivative gives the switch Jacobian. A damped Newton method with continuation tries candidate counts and verifies all supplied lengths. To recover the schedule, replay the laws until this grain hits each recovered boundary. For B use the chosen grain's radius as clock, integrating

$$\frac{dr_j}{dr_i}=\frac{q_j/r_j^2}{q_i/r_i^2}.$$

This recovers the mass at every switch across the **whole** cluster. If the last visible A boundary leaves appreciable unused mass, the rest is B. The solver uses a numerical cutoff for that tail. Extremely thin pulses can be missed.

Starting with just the known model and seven A lengths from **one** grain, the tests recover both seven-pulse inventory-matched programs separately from each of the three grains. The worst error in any switch, expressed as a fraction of the total dose, is below $5.7\times10^{-9}$. On rounding these readings to eight decimals the strict solver returned unresolved for all six runs. This measures the limit of the strict numerical solver. Other estimators can make different use of rounded data.

## Changing the scan makes the practical difference

Use more rays and sample from the **outside inward**. At an offset $p$ a previously unseen A boundary $r$ contributes a signed new chord $2\sqrt{r^2-p^2}$. The outermost edge contributes positively. Each successive edge alternates sign. Subtract the predicted signal from already recovered edges. If a single edge has appeared and the signed residual in its expected direction is $e$, set

$$\widehat r=\sqrt{p^2+(e/2)^2}.$$

Why does this work well? Near the tangent the chord changes rapidly with radius. After a boundary is found, its contribution error can only decrease as $p$ goes inward. Indeed the absolute difference between the two square roots at the true and estimated radii has constant numerator after rationalizing and an increasing denominator.

The procedure in `peel` uses a conservative guard. If the measurement error is bounded by $\eta$ and $j$ edges have already been detected correctly, the current residual error is at most $G=2^j\eta$. A signal $e>G$ gives radius bounds by substituting $e-G$ and $e+G$ into the same expression. The new error contributes at most $G$ on subsequent inward rays, doubling the next guard. This induction assumes a sample that clears the guard after every new boundary **before crossing the next one**. For instance a true new chord longer than $2G$ at such a sample suffices. No guarantee applies to unresolved pairs, an arbitrarily thin terminal B tail or a phase-dependent nonconcentric warp.

With 48 outside-in readings rounded to 0.001 units all six single-grain cases recover the correct words and every switch position within 0.000079 of the total dose. [noisy-scan.mjs](noisy-scan.mjs) adds 64 seeded tests with varied starts, centres, budgets and up to seven pulses. Each measures one grain at 128 offsets with uniform perturbations up to 0.0005 followed by rounding to 0.001. All 64 words are recovered. The worst switch error is below 0.000067 of total dose. The thinnest tested layer is about 0.052 units. These are synthetic straight-ray tests. Neither the sample set nor its finite error range models all physical scanners.
