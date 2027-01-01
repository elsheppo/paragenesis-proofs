# A fluid solver for mutually inconsistent growth histories

## The observations

In the [reactor](INTERACTION.md) two communicating reservoirs can lose one passage or both. A random Voronoi cell has a known volume, face geometry, capacity and response interval. The initial phase of a cell may be private. The observer pays one unit to determine a specified binary initial phase. Before asking, it may explore both possibilities at computational cost. No fixed assignment to unread bits is assumed. The output is the first post-step tick with no path of fluid sites between the two public terminal sets (T+1 if none) and the entire cumulative right-region capture curve in intervals of full width at most ε. All examples begin connected. We never infer a global cut from the nominal lane labels.

The input is the public simple supergraph including all possible fluid cells, one undirected edge per face. The private solid mask changes the **physical transport domain** and future solid-fluid interfaces. Cell positions, face areas and coefficients on the supergraph are fixed. It would be wrong to call this a moving continuous surface. [APERTURE.md](APERTURE.md) has a separate continuous-space model.

A real input fixes one geometry and one response per site. Use a unit tick, per-site volume V, precursor P, dissolved solute C, precursor release λ, bath h with feed coefficient F, and total reactive coefficient K. On the fluid set of each realization solve

$$
[V(1+\lambda)+L_P]P'=VP,\qquad
[V+F+K+L]C'=VC+Fh+\lambda VP'.
$$

Diagonal quantities denote diagonal matrices. L uses the diffusion edges between surviving fluid sites, and the precursor conductances are stored 0.42 times those edges. K is the per-site kinetic response times the sum of active grain face activities. Transfer $KC'$ into accumulated uptake. On first reaching capacity, freeze the full uptake including overshoot, immobilize $V(P'+C')$ separately, and assign the winning pre-step neighboring grain. The site is solid from then on. Neighboring deposit can enter or leave an unread patch. Summing both balances cancels internal fluxes. The change of all four pools equals $\sum F(h-C')$ over the active set. A component that loses all feed retains inventory and continues releasing and depositing. Changing its supply history before disconnection can alter future mineralization.

## The conditional row theorem

[Implementation](src/masks.rs). Use a set of possible phases at each cell. For any possibly fluid site i, time-dependent concentration and live uptake intervals need to hold **only in worlds in which i remains active**. Irreversibility implies those worlds were active previously. Earlier frozen deposits and trapped inventories are stored in separate hulls.

For a trial field x, write the row residual as
$$
F_i^a(x)=d_i x_i-b_i+\sum_j f_{ij}^{a}(x),\qquad
f_{ij}^{a}\in\{g_{ij}(x_i-x_j),\,0,\,k_{ij} x_i\}
$$
for respectively a fluid, inert or grain neighbor. The base diagonal d excludes the grain sinks and is strictly positive. A precursor has zero grain sink and no bath term. Include the previous conditional concentration, current precursor and feed in the right side interval. Admissible alternatives only are used. Independent alternatives between rows and a new choice at each tick **enlarge** the true set. In particular a face cannot simultaneously conduct and absorb in the same row.

On each connected component of the possibly fluid graph define
$$
\delta_+(x)=\max_i [ -\inf_a F_i^a(x)]_+/d_i,\qquad
\delta_-(x)=\max_i [ \sup_a F_i^a(x)]_+/d_i.
$$
For separate trial fields u,v, every actual solution at active sites lies in
$[\max(0,u-\delta_-(u)),v+\delta_+(v)]$.
Indeed, adding a constant cancels across every actual edge, and increases a residual by at least d times the shift. The corrected upper trial is a supersolution on the **actual** graph. A positive maximum of the true solution minus this upper field would contradict the positive base diagonal. The reverse argument gives the lower enclosure. This works even with differing matrix sizes across worlds. Componentwise shifts prevent a disconnected component from sharing numerical residual error.

For fixed row sets the operators $x_i-\inf_a F_i^a(x)/\Lambda_i$ and $x_i-\sup_a F_i^a(x)/\Lambda_i$ are monotone contractions in max norm for $\Lambda_i$ at least the largest possible full diagonal. The factor is at most $1-\min_i d_i/\Lambda_i<1$. Each optimizing row can be selected at the fixed point for compact row sets. Thus the limits are exact simultaneous extrema in the independent-row relaxation. This part is a [robust Bellman recursion](https://people.eecs.berkeley.edu/~elghaoui/Pubs/RobMDP_OR2005.pdf#page=6). Calculating its fixed point exactly still cannot recover physical correlations.

For each possible new capture add the overshoot interval restricted to at least capacity to the frozen hull, join the present liquid inventory to the trapped hull, and retain all feasible strongest pre-step grain identities, including ties. For survivors cap their upper live dose at capacity. Remove fluid only if even the lower dose reaches capacity. This preserves inclusion by induction. A path in the forced fluid set proves continued connectivity. Absence of a path in the possible set proves disconnection. In between, the result is undecided. At each step sum unconditional site hulls for the right-hand uptake, counting prior frozen sites.

The trial solver uses overrelaxation, then a damped update for difficult switches. Stopping early affects the size of the bound. The signed final residual is evaluated outward, separately on positive and negative terms. A positive sum of m face rates and a final product have relative error bounded by $(m+1)u/(1-(m+1)u)$ using unit roundoff u. The code inflates each term by more than this bound. The real balance law takes stored face activities, geometry, feed and conductances as data. Require finite binary64, normal nonzero rate products, no overflow, no reassociation, correctly rounded basic operations and the simple graph generated by World. The claim concerns exact solutions of this discrete law. It does not certify errors in geometric construction or every floating iteration of a different solver.

## Why refusal cannot prove a lower bound

Consider a three-site path with unit base diagonals and edges, source $(1,0,0)$, a unit sink at 2 and a middle site that can be wall or fluid. The true terminal concentration is 0 or $1/13$. The relaxed upper fixed point $(1,3/8,1/8)$ lets row 0 see wall while row 2 sees fluid. Threshold $1/10$ cannot be attained although the relaxed upper crosses it. A single fluid site in one row cannot be treated as proof that the same site is solid in another.

## Attainable witnesses and exact finite query costs

[Decision compiler](src/decisions.rs). Partition the public product of b independent binary coordinates into disjoint subcubes. Simulate each box for a cut interval and a box for all real coordinates. Stop subdivision early if a box suffices, or go to singletons. Subdivision does **not** observe the actual private bits. It is counterfactual simulation. Every subcube consistent with a transcript contains a real input extending that transcript. This last premise is necessary, including for the lower bound.

For each transcript, the hull of all compatible boxes gives a sufficient stopping test. Conversely a disjoint pair of cut intervals, or two compatible cells whose lower and upper mass endpoints in one coordinate differ by more than ε in the separating direction, implies that two real worlds need different reports. Absence of this witness does not establish sufficiency. Compute two trees by using the sufficient test or the absence of a forced conflict as their respective stopping rules. For nonterminal transcripts take one plus the minimum over uninspected bits of the larger child's cost. Induction on remaining bits sandwiches the true deterministic minimax depth. An upper leaf without a certificate at full depth means numerical refusal. Coincidence proves the optimum for the stated inputs. With exact arithmetic and exact singleton outcomes the two tests are equivalent, because a cut and coordinate intervals can be reported jointly precisely when the coordinate ranges fit. Near numerical equality we round the sufficient width upward and necessary gap downward.

This is finite decision-tree computation. In the worst case there are $2^{b+1}-1$ simulation boxes and $3^b$ transcripts. The current scan per transcript costs $O(b+T\cdot\#\text{leaves})$. An enclosure costs $O(Ts(V+E))$ for s sweeps on a bounded-degree graph with V sites and E edges. The audit version retains $O(TV+E)$ records per active solve. The certificate may save private observations while spending **more** computation than simulating one known world. This approach serves as a reference for the non-enumerative theorems.

## Evidence

- [First attempt](evidence/masks-first.tsv) and [stabilized attempt](evidence/masks.tsv). Seeds 70090–70121, 52 ticks. Group 0 is known, group 1 varies two upstream cells, group 2 varies two central passage cells. A nominal cut 53 means none within the horizon. The old crossing statistic counted either endpoint in the patch. The current one requires exactly one endpoint. The worst residual correction dropped below $2\cdot10^{-11}$. The raw relaxation still certified zero remote cases at width 0.05 even though 23 were possible. Splitting the two public alternatives recovered all 23 with zero actual reads. Central changes shifted the cut in 7 of 32 seeds and changed growth across the interface on every seed. Do not use a numerical improvement as evidence of tighter physical correlation.
- [Predeclared second set](evidence/competition.tsv). Seeds 90017–90048, two central and two upstream bits, 512 physically advanced worlds at 60 ticks. Every world disconnected. At 16 seeds at least two worlds differed in cut. All seeds retained significant deposition after isolation. The early partition proved exact minimax depth on 95 of 96 seed/precision pairs. At seed 90035 and width 0.05 the certified depths were 2 to 3. Full subdivision closed the gap at 2. The complete certificate matched independent brute decision recursion in all 96 cases.

| Full width | Minimax depths 0 / 1 / 2 / 3 / 4 across seeds | Full policy reads over 512 inputs | Early cover total solves | Full cover total solves | Crossings at unread sites in the full policy |
|---|---|---:|---:|---:|---:|
| 5 | 15 / 4 / 3 / 5 / 5 | 494 | 592 | 992 | 694 |
| 0.5 | 0 / 0 / 13 / 3 / 16 | 1234 | 678 | 992 | 36 |
| 0.05 | 0 / 0 / 2 / 3 / 27 | 1436 | 766 | 992 | 0 |

Each row has 2048 possible private reads. Totals count policy paths under equal weighting, without optimizing mean cost. Solves count visited boxes per precision without cache reuse between precisions. A direct enumeration of singleton worlds would cost 512 solves. Unread crossings are event counts. A changed event is counted relative to the unobstructed run, not as a symmetric difference.

[Tests](tests/masks.rs) compare conditional fields and inventories to within $10^{-8}$ for iterative reference error and discrete phases and cuts exactly. A separate [reverse-order coupled solve](tests/independent.rs) reassembles faces and balances on all 32 worlds of seeds 90018 and 90035, sharing geometry and kinetic laws. Max field discrepancy was below $4.2\cdot10^{-12}$. The checks include simultaneous kinetic intervals, adjacent representable thresholds, missing-route outcomes and duplicate-face rejection. Run both with cargo +1.95.0 test --release --locked --offline --test masks --test independent -- --include-ignored --test-threads=1 --nocapture. Use the named ensemble and competition filters separately for tables. Time columns are machine-dependent.
