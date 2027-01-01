# Transport, enclosure and independent chemistry checks

In the [interacting experiment](INTERACTION.md) a closed fissure can leave a chemically active downstream volume. Implicit diffusion must preserve finite inventories there even while the upstream bath changes. [The solver](src/flux.rs) handles one species and a fixed fluid mask at a time. [The independent checks](tests/independent.rs) reconstruct both species and the evolving front.

## Discrete balance

For each fluid cell the equation is

$$
(Ax)_i=d_i x_i + \sum_{j\sim i} g_{ij}(x_i-x_j)=b_i.
$$

Supply each undirected interface once. The conductance on an orthogonal Voronoi face is diffusivity times face area divided by generator separation. Parallel edges add, zero conductances drop out and removing a cell removes all its edges. Removed cells return zero. Surface uptake and reservoir exchange enter the diagonal and source. An isolated fluid cell still has a valid balance.

For unit ticks, volume $V$, precursor $p$, dissolved mineral $c$, release rate $k$, wall uptake coefficient $a$, inlet conductance $F$ and bath concentration $B$, the reactor uses

| Field | $d$ | $b$ | Diffusivity |
|---|---|---|---|
| $p_t$ | $V(1+k)$ | $V p_{t-1}$ | $0.42 D$ |
| $c_t$ | $V+F+a$ | $V c_{t-1}+F B_t+V k p_t$ | $D$ |

Sum the two equations over a connected component. Each interior flux cancels with its opposite. Release transfers precursor into solution. Reservoir exchange adds $F(B_t-c_t)$ and precipitation captures $a c_t$. At the end of the tick a newly blocked cell traps its remaining $V(p_t+c_t)$. Tracking only the newly precipitated mass there would lose part of the initial inventory.

## Numerical solve and isolation

With $g\ge0$ and $d>0$, the quadratic form is the sum of $d_i x_i^2$ and one $g_{ij}(x_i-x_j)^2$ per face. The matrix is positive definite. At a negative minimum, $Ax$ has a negative entry, so $A^{-1}$ preserves order. Also $A\mathbf 1=d$.

The solver filters the edge list on each mask change and groups components while preserving site order within each. Each component has independent warm starts, right-hand-side scaling, reductions, convergence tests and corrections. Removing the upstream component entirely reproduces a downstream solve bit for bit when its node ordering, edges, starting values and floating-point environment agree. A zero source gives exact zero even with stale warm starts. Signed sources work with `solve`. Enclosing a solution requires nonnegative sources.

Preconditioned conjugate gradients uses the strictly upper conductance matrix $U$ and

$$
M=(P-U^T)P^{-1}(P-U),\qquad
P_i=e_i+\sum_{j>i} g_{ij},\qquad
e_i=d_i+\sum_{j<i} g_{ij}e_j/P_j.
$$

Every pivot is positive. This choice gives $M\mathbf 1=d$ and retains the original sparsity in both triangular passes. Matrix application accumulates each interior flux once with opposite signs. Storage and each iteration scale linearly with nodes plus edges. The iteration count depends on the problem.

`solve` checks the recomputed relative Euclidean residual in each scaled component after projecting nonnegative solutions. A missed tolerance triggers a restart. Nonconvergence fails explicitly. The return value is the largest iteration count. `last_relative` reports the largest checked ratio before rescaling and interval correction. Singletons use direct division. Final floating-point rounding and coefficient uncertainty matter for threshold events.

## A posteriori bound for a threshold decision

`bound` takes one specified endpoint system and a requested side. For $s=+1$ on the upper side and $s=-1$ on the lower side, use the returned, unscaled trial vector $u$ to compute

$$
r^+\ge s(b-Au),\qquad
\delta=\max(0,\max_i r^+_i/d_i).
$$

The inequalities $s(b-Au)\le\delta d$ and $A^{-1}\ge0$ imply $s(x-u)\le\delta\mathbf 1$. Each component gets its own shift. The bound is intersected with the range of $b_i/d_i$ over the component and nonnegativity. The code rounds outward at each subtraction, fused multiply-add, division and final translation. Multiplication by a sign is exact. This residual certificate also works with a deliberately loose iterative tolerance.

`enclose` accepts componentwise intervals in the form `[min, max]`. For nonnegative loads, increasing a diagonal coefficient decreases the solution. Thus the corners $(d_{\max}, b_{\min})$ and $(d_{\min}, b_{\max})$ bound all concentrations. The guarantee applies to the real discrete equations with the supplied floating-point conductances, fixed active mask and enclosed diagonal and source. It assumes ordinary IEEE binary64 arithmetic, including subnormals, and representable outputs. The caller must bound coefficient assembly, chemistry updates and threshold arithmetic separately. Uncertainty in face geometry, topology or the time discretization lies outside this guarantee.

## Two stochastic cross-checks

**One operator.** `Solver::probe` rebuilds bidirectional adjacency from the input edges. At site $i$ draw in proportion to $d_i$ and the incident conductances. The diagonal choice stops with payoff $b_i/d_i$. An edge choice moves to its neighbor. Conditioning on the first step gives the nodal balance above. The reported normal interval uses the sample standard error. A second, bounded 95% interval uses the reachable payoff range $R$ and half-width $R\sqrt{\log(40)/(2N)}$. This is a fixed-sample Hoeffding bound under ideal independent draws. The implementation uses reproducible pseudorandom streams. An excessive path length fails the check without returning a truncated estimate.

**Moving history.** The independent spacetime walk reads the event geometry, surface law, initial fields and bath. It reads no intermediate concentration field. Pick initial envelope values $H^p_0$ and $H^c_0$ covering both initial fields and the dissolved bath. Advance

$$
H^p_t=H^p_{t-1}/(1+k),\qquad H^c_t=H^c_{t-1}+k H^p_t.
$$

Divide each field by its envelope. In a dissolved row the neighbor weights stay $g$, a wall choice returns zero, and an inlet choice returns $B_t/H^c_t$. The storage weight $V$ splits between the previous dissolved tick with fraction $H^c_{t-1}/H^c_t$ and precursor at the same tick with the remaining fraction $kH^p_t/H^c_t$. In a precursor row the neighbor weights are $0.42 g$ and the previous-tick weight is $V(1+k)$. At time zero return the normalized initial field. Multiply the final payoff by the starting envelope. Conditioning on the first transition recovers both discrete equations. This cross-check is conditional on the event geometry. The independent time integrator tests that geometry's evolution.

## Replication and observed controls

Run from this package.

```sh
cargo +1.95.0 test --release --locked --offline --lib flux:: -- --include-ignored --test-threads=1 --nocapture
cargo +1.95.0 test --release --locked --offline --test independent -- --test-threads=1 --nocapture
```

* On 50 irregular dense-reference problems the peak concentration discrepancy was $9.89\times10^{-13}$. A disconnected source of $10^{-200}$ retained its own scale. A 50-step changing island replay matched a compact remapping bitwise.
* A reflecting cube with one three-axis cosine mode gave maximum errors $0.005071$, $0.001368$ and $0.0003484$ at 6, 12 and 24 cells per side against the spatially continuous backward-Euler solution. This tests spatial convergence at a fixed time step. A linear field on 819 jittered Voronoi cells over three seeds had peak error below $3.4\times10^{-12}$.
* Exact determinants checked 9,216 individual values across all 64 corners of 48 small systems with tolerances 0.22 and $10^{-12}$. Raw endpoint solves missed 216 inequalities. Outward correction missed zero.
* Four one-operator probes on a nearly closed slab used 65,536 walks each. All four were within 1.44 sample standard errors. Plugging the last opening made the downstream reachable payoff range exactly zero.
* The independent integrator rebuilds directed face rows, relaxes both species in reverse site order, collects simultaneous captures and floods from B to detect isolation. It shares the geometry, front law, capacities and depth-eight surface responses. Across 12 distinct cases, including a high-density unsealed control, all event lists and global cut times agreed. Peak field discrepancy was below $10^{-11}$. Peak normalized inventory drift in the sealed downstream region was below $10^{-12}$.
* Seed 1 lost its final route at tick 49. Removing each of grains 1 through 6 changed 54, 153, 90, 124, 139 and 99 baseline events respectively in surviving grains. Two step changes one tick apart isolated the effect of one bath sample. After tick 1 the maximum change in cumulative B precipitation was 4.44536. After tick 49 the change was zero. For both late interventions, all 630 downstream cells matched the baseline bitwise for both species over the remaining 21 ticks, including captured and trapped inventories at the end.
* At the most reactive B sites eight ticks before and after that cut, 16,384 spacetime walks per probe differed from the deterministic field by 0.840 and 0.190 sample standard errors. At the later probe, 1,611 walks reached bath inputs from the connected past. None reached a bath input after closure.
* An additional test freezes the 70-tick domain history and varies three rates over $[0.05,0.95]$ at sites 844, 500 and 621. Site 621 lies on the last witnessed route and solidifies at tick 49. All eight corners solved by independent relaxation lay within the mixed-corner bounds at every prefix. Maximum slack at the two extremal corners was $1.56\times10^{-7}$. A simultaneous increase of all three rates between interior points changed cumulative B precipitation by $-0.18766$ at tick 48, $-0.08986$ at tick 50 and $+2.75079$ at tick 70. The signed adjoint contributions agreed in sum to within $2.3\times10^{-12}$. This checks a prescribed front sequence. A free evolution with those large rate changes can follow a different sequence.

These checks concern a moving finite-volume model. They leave the microscopic kinetics, spatial resolution and geological calibration as separate questions.
