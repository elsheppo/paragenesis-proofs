# What isolation erases and what survives it

Consider the [independently chosen law](MINERAL.md). Closing every exterior contact is an experiment with the valves, not an assumption that a precipitate is perfectly impermeable. Work on an arbitrary even mesh of the fixed cube, in exact arithmetic. Let brackets denote a volume mean. Define

~~~text
d = a − b,   s = (a + b)/2,    φ(d) = sqrt(0.0225 + d²/4)
U = <s + m>,  d₀ = <d>,  c = φ(d₀),  C = 0.25.
~~~

**Theorem.** After isolation for unbounded physical time the fluid concentrations converge to constants. The solid converges cellwise. Its mean converges to clamp(U−c, 0, C). At and below the lower threshold every grain dissolves. At and above the upper threshold every cell ends full. Between the thresholds, every solid profile in [0,C] with that mean is stationary once s=c and d=d₀ uniformly. The accessible subset from an initially clean cube is a separate question.

There is a finite-time bound for the entire remaining variation of the solid, even for imbalanced reagents. At any checkpoint set

~~~text
F = <|s−φ(d)|> + <φ(d)> − φ(<d>).
Sum over all later steps of <|Δm|> ≤ F.
~~~

**Proof.** Each closed transport step P is symmetric, nonnegative and doubly stochastic. Both solutes use the same P even though it changes with the deposit. Let q=s−φ(d). After transport q* = Pq + J where J = Pφ(d)−φ(Pd) ≥ 0 by convexity. The possible increase of the first term of F is at most the mean Jensen gap. The second term decreases by exactly that gap. Reaction leaves d unchanged. Since ab−0.0225 = (s+φ(d))q, it moves q* toward zero by the signed extent Δm without crossing zero, using the step bound in MINERAL. F therefore drops by at least <|Δm|>. Sum and use F ≥ 0. A finite sum of absolute changes gives convergence of m at every cell.

Here is why the liquid actually mixes. A closed step is I−δL, with L the weighted Neumann grid Laplacian. Its nonconstant eigenvalues lie between 0.0015 × 4n² sin²(π/(2n)) and 12n² by comparison with the cosine modes of the unit cube. The first bound exceeds 0.006 (use sin x ≥ 2x/π). Since δ ≤ 1/(10n²+256), the mean-free step norm is at most 1−0.006δ. Multiplication drives mean-free d and tracer to zero. For s, each reaction adds a mean-free forcing bounded in norm by a constant for the fixed mesh times <|Δm|>. The forcing is summable. Splitting at any finite prefix, the prefix decays and the tail is arbitrarily small. Thus s becomes uniform too. Conservation fixes both limiting liquid concentrations given the limiting mean solid. If limiting s exceeds c, any cell with spare capacity would gain a strictly positive extent per unit time in the limit, contradicting convergence. The analogous argument below c forces complete dissolution. Equality leaves all profiles stationary. This proves the threshold statement.

The same argument applies to sufficiently regular global continuum solutions in the invariant bounded nonnegative range, 0 ≤ m ≤ C and D ≥ 0.0015, with no-flux walls. In the equation for q the Jensen term is D φ″(d)|∇d|². Its integral cancels the loss of the mean of φ(d) in the absolute-value inequality (regularize the absolute value and pass to the limit). The space-time integral of |R| is finite. Hence m converges in L¹ and almost everywhere by Fubini. Liquid convergence here is in L². The variance inequality for s uses the Neumann Poincaré inequality and a forcing bounded by twice the uniform bound on |s−<s>| times the spatial integral of |R|. The variance tends to zero by the same early/late split. The other two diffusing fields have no forcing. Boundedness and continuity of the rate on this compact range then give an L¹ limit for R, necessarily zero by integrability in time. This argument assumes a solution. It supplies neither existence nor a numerical convergence rate.

## Equal inventory does not determine exterior transport

Here is a stationary witness independent of the observed finite preparations. Take a=b=0.15 and zero initial tracer and use the very same heterogeneous g, with 0.15 ≤ g ≤ 1. Put maximum solid in half of the cube and leave the rest clear. Compare a slab normal to x with a slab normal to y. All scalar inventories and the entire histogram of cell states agree.

Use opposite x faces at unit tracer contrast with film resistance 1/8 per face. The other faces reflect. For the first slab the conductance is at most 1/(2/8 + 0.5/0.01 + 0.5) < 0.01971. For the second slab it is at least 0.5/(2/8 + 1/0.15) > 0.07228. For the first inequality increase g everywhere to one and solve the series problem. For the second delete the obstructed half and reduce the remaining g to 0.15. Both comparisons follow by minimizing bulk gradient energy plus the film terms at fixed external potentials. The same bounds hold for every even finite volume mesh with half cells in series. Thus even the distribution of local states misses spatial arrangement.

Exact full capacity cannot be reached in finitely many Euler steps from clean because each step leaves a positive fraction of any remaining capacity. The slab comparison concerns admissible equilibria. This is a steady maintained-bath readout. It is the limit of finite allowed experiments, by renewing baths more frequently over a fixed interval and then lengthening that interval. For a fixed mesh the bath concentration moves by ≤40 times the renewal interval. The specimen updates are convex and their boundary forcing is bounded, so over any finite interval shorter renewals and timesteps converge to the clamped linear system. The homogeneous error decays by positive definiteness of the Robin form. Therefore finite experiments also distinguish the states. The argument is about limiting flux per unit time. It makes no 1% claim for the mass collected by one short exposure.

## From an actual rinse to every later waiting time

In the [surface experiment](examples/imprint.rs), a=b throughout. After the last rinse let E = Σᵢ |aᵢ−0.15|, a sum without volume weights. Under reflection, or with baths initially at 0.15, the sum including baths in cell-volume units cannot increase by transport. Discarding spent baths cannot increase it either. Reaction spends exactly |Δmᵢ| from this budget. At any step of a saturated tracer probe with or without a preceding wait, every solid value is within E of its checkpoint. This controls the *entire future*, not a chosen wait duration.

For the diffusivity law, |∂ log D / ∂m| ≤ 30 (maximize 3×0.99r² / [0.25(0.01+0.99r³)] for 0 ≤ r ≤ 1). Two such continuations differ by at most 2E in each m. Harmonic averaging and series resistance preserve the ratio bound. Hence corresponding face conductances satisfy |g−g′| ≤ η√(gg′) with η = 2 sinh(30E).

Use the same time partition for both probes. The initial tracer remains zero for every closed wait, so normalized flux equals one minus spent bath concentration by conservation. For completeness, use the volume-weighted norm on cells and all attached baths. Any tracer step is P=I−δL self-adjoint in that norm, with δλmax ≤ 1.8 by the maximum outgoing rate. Therefore

~~~text
||x||² − ||Px||² ≥ 0.2 δ <x,Lx>.
~~~

Here the last brackets are an inner product. In a telescoped difference between two ordered products of tracer steps, pair the forward state x of one evolution with a backward test vector y of the other. The one-step bilinear error is at most δη√(<x,Lx><y,L′y>) by edgewise Cauchy–Schwarz. Sum using Cauchy–Schwarz in time and the two energy losses. The discrepancy is at most 5η times the two starting norms. For all 24 baths initially labeled with unit tracer and no interior tracer, the initial norm is √(24×0.05). One final bath concentration has dual norm 1/√0.05. Thus the change of any normalized reading caused by *any* closed wait is at most

~~~text
10 √24 sinh(30E).
~~~

The estimate concerns the exact discrete law starting from a given checkpoint. Floating-point construction of experimental checkpoints, residuals and readouts is numerical evidence, not an interval enclosure. A gap greater than twice the readout tolerance plus the two drift bounds separates a pair of preparations at every subsequent closed waiting time under this model.
