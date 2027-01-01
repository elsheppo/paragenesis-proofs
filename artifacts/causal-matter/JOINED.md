# One local crossing can force a volume of chemical samples

**Hide the pressure gauge. Hide the pump setting. Read just one face
of one pore in the first epoch.** In this example, matching that binary
observation can require a number of fresh chemical samples proportional
to the volume. Below the connectivity threshold, an entire adaptive
replay of the same kind of rock can be generated locally.

Both statements apply to the **same** reacting lattice and controller.
Two hypotheses do real work. A pressure controller changes the duration
of diffusion throughout the sample, and the generator must learn a
reaction probability from independent contacts. A known numerical rate
or a pump that never responds to the wash would require a different proof.

## One set of edges

Use the reflecting square or cubic lattice with m=n^d, Δ=2d. Draw the
permanent conductances c_e uniformly and independently on [1/2,1].
Use those very same numbers twice.

1. A pressure wash traverses exactly the edges with c_e ≥ 1−p/2. Their
   fast-channel indicators are independent Bernoulli(p). The exterior is
   wired for the wash only, as in [WASH](WASH.md). The center component
   C reacts. On each of its sites, one extra unit of precursor becomes
   solid with probability u and becomes trapped otherwise. Outside C it
   remains precursor. Marks are independent of conductances, loads,
   thresholds and films. The engine knows p. It has no access to u except
   fresh iid Bernoulli(u) samples. No realized specimen is supplied.
2. A strict majority of solid marks triggers the long diffusion step,
   z=1. Otherwise take a short step, z=3Δ. Keep that setting for the
   episode. Remove the wiring. All interior edges now carry ordinary
   diffusion with conductance c_e/z until blocked. Use the
   [permanent-conductivity law](QUENCHED.md), including the finite
   reservoir, return-driven grants, film storage and irreversible plugs.

The first step is a nonlocal feedback law specified as part of the
experiment. No instantaneous equilibration of every mineral is inferred
from percolation. The extra wash account is immobile. At all times the
total inventory plus stock equals 65m plus the initial stock. The wash
does not otherwise change the initial dissolved loads or plug thresholds.

## Transition for a bounded observer

Let p_c be the infinite-lattice bond percolation threshold. Fix a horizon
T and point budget B ≥ 1. At fixed p away from p_c the following hold.

* For efficiently computable p < p_c and any TV allowance ε > 0,
  birth, ledger and individual query costs are polylogarithmic in m
  and 1/ε. This includes the private seed and all contact draws. The
  guarantee covers the full adaptive observation contract, even with
  the public grant history and the wash marks at the queried addresses.
* For p > p_c let b = θ(p)²/2, with θ the infinite-cluster probability.
  Put κ₂=16/4096 and κ₃=49/4096. For every fixed ε < κ_d b/4, uniformly
  matching the law over u requires Θ_p(m) worst-case expected contacts,
  even if the **only** requested output is the binary event below at
  one preassigned lattice face. Count birth plus that answer if the
  simulator defers it. The lower holds without restrictions on internal
  randomness, spatial jumps, arithmetic, or preprocessing independent
  of u. Adding order invariance and exact conservation cannot evade it.

No statement is made at p=p_c. These are contact and construction bounds,
not matching arithmetic bounds above the transition.

## Why a local observer can detect the long step

Fix the full conductance field, including all subthreshold conductances.
Fix an interior edge e from i to j. The observer asks whether the
absolute first-epoch integer transfer across e is at least six in 2D
or four in 3D. The first grant is a uniform shift and cancels from
the potential difference. Write X for the independent uniform integer
loads from 0 through 63 before the shift. Initially every edge is live.

**Short step.** The exact inverse is stochastic. The drop has magnitude
at most 63, so |F_e| ≤ 63 c_e/(3Δ). In 2D this is at most 5.25. In
3D it is strictly below 3.5 almost surely, since c_e < 1 almost surely.
Consequently the measured bit is zero. A tempting five-packet threshold
in 2D fails. On the reflecting 4×4 grid with all conductances one,
loads 63 on the left two columns and zero on the right two, the
horizontal middle crossing is 441/97 > 4.5 at z=12. Solving the
four-column tridiagonal system gives this value. Continuity gives
a positive-measure neighborhood. A two-pore estimate would miss it.

**Long step.** Write R=(I+L_c)⁻¹ and v=Rb_e. The maximum principle
gives v_i>0>v_j. Indeed v sums to zero and is nonzero. A positive
maximum must occur at the positive source and a negative minimum
at the negative source. By Cauchy–Schwarz in the positive matrix
I+L_c and its inverse,

    c_e (v_i−v_j) ≥ 4c_e / [b_eᵀ(I+L_c)b_e]
                  ≥ 4c_e / (2Δ + 4c_e) ≥ 1/(Δ+1).

Each endpoint has at most Δ−1 other edges. This calculation allows
all bypasses and all cycles. Center the loads by subtracting 31.5.
In 2D require X_i ≥ 60 and X_j ≤ 3. The two endpoints contribute at
least 28.5/5 = 5.7 to F_e. In 3D require X_i ≥ 57 and X_j ≤ 6. They
contribute at least 25.5/7 > 3.5. The remaining centered contribution
is independent of these endpoint loads and symmetric about zero. With
probability at least half it is nonnegative. Reverse the hot and cold
conditions for the opposite sign. Summing the two disjoint events
gives the uniform success probabilities κ_d claimed above.

**Transfer of the information bound.** Use the rates
u±=1/2 ± a/√m with a=√(log(4)/(2b)) from WASH. Given all c, let V±(c)
be the two long-step probabilities. The difference is nonnegative for
every geometry. Its expectation is at least b/2 for large m by the
wired component argument and Hoeffding's inequality. Let H(c) be the
probability of the observed event under a forced long step. The local
loads are independent of the contact marks, so the difference of the
two true face-event probabilities is

    𝔼[H(c)(V₊(c)−V₋(c))] ≥ κ_d b/2.

There is no assumption that seeing a long step leaves c unbiased.
By the stopped relative entropy argument in [WASH](WASH.md), for
m ≥ 16a² and ε < κ_d b/4 the expected contact count under u₊ obeys

    𝔼₊ N ≥ m (κ_d b/2 − 2ε)² / (8a²).

A full generator needs at most m reagent draws. Every other operation
uses laws independent of u. This gives the matching order in contacts.

**A fixed larger read budget improves the tolerance.** For k ≤ B place k prescribed
edges with disjoint radius-48 neighborhoods of their endpoint pairs in
a sufficiently large sample. Observe the OR of their transfer events.
Conditional on all c, retain the endpoint conditions and ask that the
rest of the centered contribution from each neighborhood have the
favorable sign. The resulting sufficient events use independent load
sets. In the long step the absolute omitted contribution to each drop
is at most 63(6/7)^48 by the geometric walk expansion of R. This is
smaller than both endpoint margins. Thus replace κ_d by
1−(1−κ_d)^k in the lower bound, still with fixed k as m grows. This
does not assume the full readings are independent.

## Which part of the transition comes from lateral paths?

There is a useful control with the **same controller, loads, reaction
rate and mobility distribution**. Keep every slow edge for diffusion.
For the fast wash alone restrict the candidate edges to any predetermined
spanning tree of the nearest-neighbor grid. Assume membership in that
tree is locally computable and independent of the sampled conductances.
Even a winding tree has at most (2r+1)^d vertices at intrinsic distance
r from the center. As long as the first wired boundary has not been
reached, each vertex has just one possible path from the center.
The probability of an open tree path of length r is at most

    (2r+1)^d p^r.

For fixed p < 1 this is exponentially small for large r. The probability
of even touching the exterior manifold is at most this bound at the
nearest boundary distance. Paying the entire volume on that event still
gives bounded expected contacts. A logarithmic hard cutoff for TV error ε
also follows. Conductivity slicing and all slow transfers work as before.
The argument extends to any preselected spanning forest with the same
geometric growth bound. It would fail for a tree picked **after** seeing
the open cluster, or one with exponentially many vertices per shell.

Thus for fixed p_c < p < 1, restoring the lateral fast paths alone changes
this control from a bounded expected number of reagent draws to a linear
requirement. A global controller is part of both systems. It cannot by
itself explain that difference. This comparison uses the actual grid
embedding and a unique path in the control. No restricted class of
generators was imposed on the lower bound. The [paired control](BYPASS.md)
isolates this change in Rust at sides 8, 16 and 32.

## A quantitative test against hidden tree symmetry

Consider the true face from i to j across a box cut. Take another
positive-axis face from i′ to j′ in the left box, with congruent local
surroundings and disjoint radius-48 neighborhoods of the two pairs.
Interchange the two left site records at i and i′, keeping the records
in the right box and the directional labels fixed. Does this preserve
the law? It cannot, even before any outlet return is recorded.

For either setting of z, the same quadratic-form argument gives
(c_e/z)b_eᵀR b_e ≥ 1/(z+Δ). Even for the short setting the signed
endpoint contributions in the prescribed hot-to-cold event exceed
one packet in both dimensions. Subtracting the radius-48 tail still
leaves more than half a packet. Given the conductivities and controller,
the two disjoint load neighborhoods independently suffice for a positive
or negative transfer, each sign with probability at least κ_d/2.
In particular the probability of opposite signs is at least κ_d²/2.
The controller depends on no raw load.

The true sender and receiver at i,j always agree. After the swap the
signed transfer reported at i disagrees with the receipt at j with
probability at least κ_d²/2. Thus the two-point laws are separated in
TV by that much. Any generator exactly invariant under that swap is
at least κ_d²/4 from the target on **some** two-address query, by the
triangle inequality applied to the original and swapped pairs. This
is a symmetry obstruction, independent of the sample-access lower
bound. It does not exclude using a tree as a data index.

## How to generate below the transition

Use a single capped pressure search. Stop before expanding a vertex at
radius R₀, cancel the whole wash on overflow, leave the extra precursor
unchanged and use the short step. Choose R₀ using [WASH](WASH.md),
paying its single δ_wash. Use the complete search on small boxes. Keep
the selected contact coordinates and marks in canonical order. For
fixed subcritical p the necessary R₀ is O_p(log(1/ε)). Use a diffusion
window with TJ ≥ R₀, or the whole box. Charge one further address in
the private field for the wash, although its center coincides with the
outlet. Input layout, radius and precision are fixed before examining c.

There is one amendment to the [history proof](QUENCHED.md). Fix the
auxiliary contact outcomes before slicing. Each conductivity line may
initially split at its fast-channel threshold. On either interval every
other fast bit, the contacted set, every contact result and z are fixed.
Hence B₀ ≤ 2E, even if losing the bond disconnects the entire bed.
Use the worst constants at z=1 on every subsequent branch, including
q, λ, D, M=96 and A=48E. Replace C_T there by

    C′_T = 6λ(2E+A) Σ_{j=0}^{T−1}(1+λD)^j.

When p·2^95 is integral, downward mobility rounding at spacing 2^−96
preserves fast status almost surely. Otherwise charge the probability
of any classification mismatch separately, at most 2E times the rounding
mesh for a common exact cutoff. Approximating the cutoff itself to ξ
costs at most another 2Eξ. Growing precision logarithmically suffices.

For the implemented p=wide/256, with N and W computed using the enlarged
read budget in QUENCHED, the resulting unconditional bound for h_J ≤ 1/4 is

    sup_π TV ≤ min(1, δ_wash + C′_T h_J + 2dN δ_face
                         + 4.34·10^(−19)(W+3cN)).

First couple the pressure cap, then use the global margin argument,
then the local film and adaptive tape comparisons without conditioning
later steps on earlier successes. The search need logically inspect
only geometry before making contacts. The added ledger and search cost
at most O((2R₀+1)^d) sites plus address and dictionary costs. All
balances and the same-seed order guarantee hold outside the accuracy
budget as well. The implementation inherits the finite precision and
window limits of QUENCHED. In particular arbitrary requested precision
on long, weakly damped episodes needs a wider implementation.

## Rust challenge

The [example](examples/loop_joined.rs) runs a breadth-first search on
demand. Its full comparator constructs every bond, forms the wired
component by union-find, regenerates the canonical sorted reagent
sequence and encloses every transfer by the full interval solver.
Both consume a common field and the same independent-of-position contact
sequence for this paired check. The long and short solvers read identical
private arrays. Changing z cannot redraw the geometry.

In the [paired experiment](evidence/loop_joined.tsv) the observer uses
the central x-directed face just before the outlet. The rate pair is
1/2 ± 1/√m rounded inward to 32 bits, distinct from the conservative pair
used for the theorem. Keys are shared across settings. The paired panel uses deterministic TestCoins streams to create
the field and seed the contact sequence. The contacts_total column
sums the size of C once per pair because the two rates use the same
contact uniforms. Each row has
1,024 pairs. All monitored histories, marks and reservoir records matched
the full comparator. The **unsigned threshold bit** is monotone across
these two coupled rates because it is always zero in the short mode.
Consequently its flip fraction equals the empirical TV distance of
the two binary marginals. The change fraction for the signed transfer
only upper-bounds the empirical TV between those two signed marginals.
A binary readout cannot increase the marginal TV.

| Sample | Fast probability | Changed bit | Changed signed transfer | Different final seal at observed site |
|---|---|---|---|---|
| 12² | 1/16 | 50 | 145 | 13 |
| 12² | 3/4 | 295 | 877 | 77 |
| 6³ | 1/16 | 51 | 130 | 8 |
| 6³ | 3/4 | 358 | 852 | 82 |

These are finite examples of amplification. The two-point information
bound supplies the asymptotic statement. An initial harness incorrectly
compared 29 available bits to a 32-bit threshold, pinning both votes high.
[Row 211](climb.tsv) records its rejection. The repaired challenge uses
the low 32 bits. The negative control at five packets was also rejected
before reporting the six-packet result.

A separate [10¹²-site planar draw](evidence/loop_joined_scale.tsv) used
p=1/16, R₀=16, T=2, J=280 and one remote point in addition to the pressure
and outlet budget. It contacted two sites and selected the short step.
The point's first inward count was −1 and its final solid inventory was
38. Repeating that address reproduced both epochs. The code filled
271,434,456 bytes of coefficients from deterministic test keys, with a
separate raw byte buffer and workspaces. For independent private bytes
and fresh contacts the bound is below 6.09·10^−6 even allowing the long
step. The test harness also records the chosen pulse duration and contact
count as diagnostics. None is part of the single-face lower-bound
observation.

The separate unit test forces three extreme settings on a 5³ sample.
The capped all-wide case makes zero calls and retains all extra precursor.
The full all-narrow and all-wide searches make one and 125 calls.
Summing every individual inventory plus the external stock checks the
balance through all three chemical epochs.
