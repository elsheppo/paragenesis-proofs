# Creating a rock from its law

**Can the first view of a microscopic passage arrive after the consequences of its death have already been recorded?** Yes, for a class of finite-state reacting systems with shared reservoirs and disjoint hierarchical junctions. The key is to sample the **counts of complete local reaction events** as part of the history. They retain enough information to place the individual reactions later. A concentration curve and a seal time by themselves need not do this.

The [earlier work](POPULATION.md) asks how much must be learned about a fixed specimen. Here every physical realization starts fresh. The result is a generative algorithm for a specified discrete law. It leaves the continuum moving-boundary problem open.

| Question | Result |
|---|---|
| What happens to the ungenerated majority? | Their entire random contributions to supply, trapping, transit and solid formation enter the ledger at birth. Ordered inlet histories are placed by the conditional inverse below. |
| What can an adaptive investigator see? | Points, survivor ranks, reservoirs, histories and all time rewinds. [Whole boxes and tilted cuts](SECTIONS.md) have a separate area-dependent seed. Repeated reads and shared locations agree exactly. |
| Can feedback force linear work? | [Fresh-contact theorem](FEEDBACK.md) gives a matching upper and lower bound through a nonlinear transition. Giving the numerical law to the generator removes that information cost. [Closed systems](CLOSED.md) have separate entropy and computation limits. |
| How close is the implementation? | A [finite arithmetic proof](CREATOR_COINS.md) covers independent input bytes. [Labeled falsification tests](VALIDATION.md) include 614,400 full, generated and control worlds in the first campaign. Empirical tests cannot certify the small TV bounds. |
| What is the research claim? | [The comparison with prior work](PRIOR_ART.md) distinguishes known sampling tools from the specific physical composition and bounds. |

## The creation theorem

Consider the following class. Counts comprise the private ledger L. It can contain more information than a viewing interface returns. Let m be the number of labeled sites. The event alphabet and inlet state set are finite. A state may include a bounded residence register, aperture or permeability class, inventories and irreversible flags. At each step use either one inlet per slot or combine ordered children of congruent subtrees in disjoint pairs. All parents in a layer have the same rule. Arbitrary m is allowed in the parallel case. In the spatial case use $m=2^d$, splitting cyclically along two or three axes. Predetermined unary layers may also occur between joins in the mathematical construction.

1. Initially, conditional on the histogram of states **and all initial common state**, their placements are uniform. Sample that histogram in $r_0$ scalar count draws. Initial reservoir stores are fixed by that histogram and any separately sampled common state.
2. Given previous tables, shared stores and counts of ordered inlet types, obtain the next event table and store update in at most $r$ count draws plus bounded bookkeeping per color. The event table records ordered input colors, one output color, grants, transfers and any reaction labels needed for local reconstruction. **Conditional on the entire ledger increment, all common state and the labeled past**, assigning outcomes within each input type is uniform over matching assignments. Subsequent decisions see only committed tables, public schedule, common stores and current inlet states. In particular, choosing a feedback regime by a discontinuous global threshold is allowed.
3. All records satisfy an additive integer balance, including any signed edge transfers. The stores have at most polynomially many values per register in m and the horizon, and their updates take the same bounded arithmetic. The initial law, allocations, deposits and inverse splits are samplable by rational binomial and multicolor hypergeometric counts, or by kernels with explicit comparable costs and TV budgets. There is no free oracle that samples a whole interacting layer. The numerical kernels and their cap fallbacks must preserve the support of feasible records on every reachable prefix.

More precisely write J for the current histogram of ordered inputs, $\ell$ for the whole increment including the new shared state, and y for the event assignment. The required one-step factorization is
$$
 P(\ell,y\mid\text{labeled past})=
 \kappa_t(\ell\mid L_{<t},J)
 \frac{\mathbf1\{y\text{ compatible}\}}{\prod_i J_i!/\prod_e N_e!}.
$$
No omitted common coin can affect a later step except through the displayed state. **A failure case** is two identical slots with one uniformly assigned grant, fixed event counts, and a common flag that records whether the first slot won. Assignment given the event histogram alone is uniform. An inverse ignoring the flag contradicts it half the time. A spatially independent reaction is insufficient if the receipt leaks its location.

A useful sufficient forward kernel first allocates a random **finite** common grant total, then distributes it uniformly or by a sequence of type-count draws and finally takes per-color multinomials. Pairing costs at most $s-1+(s-1)^2$ scalar urns for s inlet states. The construction allows arbitrary dependence over time through the ledger, competition without replacement and correlated ordered descendant histories. It does require symmetry of the current frontier before the next grouping. Exchangeability of every individual site conditional on the full future is neither used nor true.

**Claim.** In ideal arithmetic the algorithm samples the same law on the full labeled space-time world as the microscopic simulator, including arbitrary overlaps. With finite independent seed bytes one can select precision and caps so that
$$
 \sup_{\pi\in\Pi_B} d_{\rm TV}\big(P^\pi_{\rm full},P^\pi_{\rm lazy}\big)\le\varepsilon .
$$
The transcript includes the policy's queries, observations and stopping decision. The same policy and policy coins are used in both experiments. It may compute without restriction from earlier physical answers. Private randomness, implementation diagnostics, memory use and timing are excluded before any decision. B is the number of root-to-node paths for the compact scheme or the number of whole operations for [the geometric scheme](SECTIONS.md). The macro ledger can be exposed in its entirety for the basic transport model. The distinct catalyst experiment in [FEEDBACK](FEEDBACK.md) keeps its unobserved catalyst count private.

For every valid seed and any read order, including reads beyond B, all physical answers are consistent with one complete assignment. The same seed, law, format, budget and any realized external contact statistic give identical integer matter and history. Conservation holds per split even in the cap fallback. Statistical error and exact consistency are separate statements.

### Forward construction

At a unary layer the inlet histogram is already available. Before a binary layer, conditional on all past tables and common randomness, the current state assignments are uniform over the current slots with their counts. This follows by permuting **whole congruent subtrees**, which preserves all past event counts, inlet ordering within each event and likelihoods. The future pairing need not be invariant under the permutation. It has yet to happen.

Draw the multicolor contents of the left positions without replacement. The right positions contain the remainder. For each left color draw a row of its right partners from that remainder without replacement. The last row is forced. These are the exact ordered pair counts of a uniform labeling on the fixed spatial pairs. Generate grant and reaction counts by the specified kernel. Record every event count, the resulting outlet counts and common store evolution. The likelihood of each new labeled assignment with the same table and labeled inputs is identical. This proves by induction that the table and store process has exactly the full macro law. All sealed structures contributed before their positions were requested.

### Why the reverse step is a conditional sampler

Fix one feasible ledger. All compatible labeled histories have the same probability. Indeed the initial labeling, common count kernels and all within-type assignment probabilities depend on the tables alone on this fiber. There is a second requirement. The number of possible earlier histories must be independent of the positions of a given assignment of outputs.

For an output color a at a layer, write $n_a$ for the number of its slots and $N_e$ for the number of each event producing it. Given labeled output slots, the number of event placements is
$$
 \prod_a \frac{n_a!}{\prod_{e:\,o(e)=a}N_e!}.
$$
Every event placement **forces** the ordered input states on disjoint child slots. By induction from the initial layer, earlier completion counts depend only on the histogram of those inputs, which the table already fixes. The product above is independent of output placement. This proves the reverse law, including when several different ways of dying all give the same output.

Split a requested region in two. In a parallel bank first sample the left terminal states by an urn. At a binary root first peel any single-slot unary suffix, whose records are forced. The top merge event already fixes both required child outputs. Remove that event. For each earlier table in reverse order, within each output color draw the event counts allocated to the required left slots by a multicolor urn. Assign the exact complement to the right. The new required counts are the ordered inlets of the allocated records. Recursing into either child now has the same counting proof. The parent took care of the shared constraints before the children use their private streams. This is why independent resampling of two child histories with matching boundary values would be unsound.

Randomness can be assigned to the whole inverse tree before any visit. Each node receives a fixed private sequence. The conditional calculation just proved that the fully expanded result has the full law. Lazy visits merely expose parts of it. The [finite version](CREATOR_COINS.md) replaces the unbounded family of sequences by random polynomials of bounded degree and proves indistinguishability even for adaptive visits. Approximate local kernels need only be coupled on first use. Rereads make no additional decisions. If a separate transport approximation is used, its own uniformly valid kernel TV charges must also be added. An error estimate in average flux alone is insufficient.

### Work, storage and error

Let H count all local layers, including unary-only schedules, and P the post-chemistry steps. Let E bound the number of event colors, s the number of states, and R the number of shared store registers. For clarity suppose r includes random pairing and bounds scalar draws at each physical or post step. A spatial split examines at most H tables. With $d=\lceil\log_2 m\rceil$,
$$
 N_0\le r_0+r(H+P),\qquad N_1\le d(s-1+HE)
$$
bound formation and a root-to-leaf query in count draws. Per event and store bookkeeping gives $O((E+R)(H+P))$ words in L, $O(dHE)$ additional integer operations per point and $O(dHE)$ transient words under a simple depth-first traversal. The point path itself can be streamed or retained. A rank descent follows only one child at each split by subtracting the left live count. To return a live descendant, each live output must have a live input, as it does here. Otherwise the locator can return the outlet owner. Recovering k rare survivors costs at most k descents. A parallel interval needs at most $2d+1$ prefix paths. Whole cross-axis sections have their own bounds.

For the basic finite scheme put $C_i=32(N_i+40)$ for nonzero $N_i$, zero otherwise. A private seed of $W=3(C_0+BC_1)$ 64-bit words suffices on the implemented domain. Reading and storing the seed costs $O(W)$ beyond L. With a trial costing at most $F$ word operations for integer log arithmetic and radius search, formation costs $O(W+C_0 F+(E+R)(H+P))$ and one path costs $O(C_1(F+B)+dHE)$. The B factor pays for polynomial evaluation. Its numerical TV charge is at most
$$
 8W/2^{64}+(m+1)e^{-73}+4\cdot10^{-15}(N_0+B N_1).
$$
[Packed mode](CREATOR_COINS.md#4-packed-refinement) reduces the seed and has a different explicit cap. The double use of the letter B for a downstream store and for the investigator budget is resolved by writing the store in lowercase b below.

For arbitrary sizes, take word precision proportional to $\log(m+2)+\log((W+N_0+BN_1+1)/\varepsilon)$, count and rate lengths and the log of the time horizon. First take caps $C_i=O(N_i+\log((m+1)/\varepsilon))$ with sufficiently large constants in the same geometric-tail proof. Thus W is determined before precision. Use a field larger than all addresses, enough comparison precision for error $\varepsilon/[3(N_0+BN_1)]$ per count and seed and cap budgets $\varepsilon/3$ each. The [arithmetic construction](CREATOR_COINS.md) has polynomial bit cost in these lengths. For a fixed alphabet and polylogarithmic B, horizons, register counts, rate lengths and forward costs including any ledger scans the point construction is polylogarithmic in m and inverse error. This assumes a polylogarithmic forward kernel. The code has fixed machine limits. Arbitrarily small error requires greater precision. For complete planar sections replace the path budget by the surface bound, still sublinear for fixed B and dimension.

## The implemented law

[Physical forward pass](src/create/fluid.rs) and [conditional inverse](src/create/spatial.rs) use $1\le m\le2^{40}$, one to 128 unary pulses and zero to 128 post steps. Spatial mode requires a power of two and two or three axes. The layer schedule has all unary pulses first and then d ordered joins in spatial mode. A parent combines adjacent regions. The root-to-leaf axes cycle x, y, z or x, y. Disable joins for arbitrary parallel m.

* Start every site with one mobile packet and an independent extra packet with probability half by default. If W sites received an extra, $a=2m-W$, $b=0$ and mobile mineral is $m+W$. All solid and trapped stores start empty. Total mineral is always $3m$.
* A state is zero for a sealed route, one or two for a conducting route holding that many packets. Permeability is a binary gate. A pair $(l,r)$ is ordered. In a unary pulse $r=0$. An all-dead group stays dead. With D active groups draw $g=\min(D,\mathrm{Bin}(a,D/(2a+D)))$ for $D>0$, zero otherwise. Award one packet from a to each of g uniformly selected active groups. Denote a group's award by v.
* With rich flag $[4b\ge D]$ calculated before discharge, the conditional seal probability is
$$
 \frac{5+l+r+2v+[l=0<r]+[l>0,r>0]+[4b\ge D]}{16}.
$$
  Thus a right-hand bypass and a left-hand bypass can have different fates. Individual outcomes are independent after fixing ordered inputs and the **joint** allocation. Failure to seal leaves $1+v$ mobile and discharges $l+r-1$ to b. A plug takes one solid packet and traps $l+r+v-1$. The previous local inventory changes the next discharge and hazard. This is a finite residence register. It does not inherit the continuum approximation result of [HISTORY](HISTORY.md).
* Add discharges to b and precipitate an independent binomial half of the new b. At the scheduled end latch the graph. Each subsequent tick precipitates a binomial quarter of remaining a and half of remaining b. If all routes died earlier, the remaining fluid chemistry continues. If a route is still open at latch its local inventory freezes. Use the first zero-live tick to identify actual isolation. The parallel survivor example still has one open route at latch.

The event record stores $(l,r,v,\mathrm{plug})$. There are at most 36 array entries including unused codes. A spatial join may bypass a dead child but cannot reopen its edge. Rewind is evaluation of stored prefixes, with no reverse integration. A returned survivor is the first live descendant in tree order of the ranked outlet. Its point can differ from the outlet's event owner, given by the enclosing block's lower central coordinate.

At every active event $l+r+v=\mathrm{out}+\mathrm{solid}+\mathrm{trapped}+\mathrm{discharge}$. For a cut, count only events owned by it. At each join add signed influx equal to owned inlet mass minus the box's previous mobile mass. Then exactly
$$
 \mathrm{initial}+\mathrm{grants}+\mathrm{net~influx}
 =\mathrm{mobile}+\mathrm{solid}+\mathrm{trapped}+\mathrm{discharged}.
$$
For complementary cuts the signed terms cancel. In the full ledger subtract grants from a, add discharges to b and account for each precipitate once. All checks use integer arithmetic.

For u pulses and h joins the tighter implementation bounds are
$$
 N_0=1+12u+36h+6P,\quad
 N_1=\begin{cases}d(2+6u)&h=0,\\6ud+15d(d-1)&h=d>0.\end{cases}
$$
There are at most three count chunks per reservoir. A join needs at most six scalar draws to pair inlets, eight to allocate grants across types and sixteen to sample plugs. A unary pulse needs at most two allocation and four plug draws. The inverse uses at most $(5-1)+2(2-1)=6$ nontrivial splits for a unary table or $(17-1)+2(8-1)=30$ for a binary table. Dropping the top join each time gives the triangular sum.

## What ran

[Raw measurements](evidence/creator_scale.tsv) include a parallel trillion-site run with one live passage after 40 pulses. Its rank descent found leaf 314351564256. The [packed 3D run](evidence/creator_packed.tsv) at $2^{40}$ had 478,040,732,191 cumulative sibling bypasses and no remaining route at tick 35. The first last-live lineage at tick 34 led to (15635, 2586, 1464). Its ledger occupied 16,424 bytes by the measured Rust layout including header and vector capacities. Four independent-path input capacity was 7,283,088 bytes with numerical bound below $3.86\cdot10^{-10}$ for independent bytes. The stored reproducibility rows use deterministic test keys. They represent different worlds for the raw and packed formats.

[Verification and commands](VALIDATION.md) include cold-start replay, exact box checks, full-reference critics and negative controls. The model is a hierarchy of consuming binary gates. A route used by two separate parents, geometry-specific coupling across a face, a spatially varying rate absent from the state, or an unresolved continuous age profile breaks a hypothesis. A common reservoir can carry feedback across the entire specimen. There is currently no proof for an arbitrary three-dimensional diffusion network with loops, moving rough interfaces or continuum reaction kinetics.
