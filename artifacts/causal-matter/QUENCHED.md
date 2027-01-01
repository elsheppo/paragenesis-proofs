# Deterministic transfers on a random rock that remembers its past

**Draw the conductivity of each throat once. Keep it until that throat
closes.** The full system now has neither a finite propagation radius
nor fresh randomization of a face decision. One implicit diffusion solve
responds to every still-connected pore. The same throat influences the next
dose, which neighbors plug and what its own gradient will be tomorrow.

There is a quantitative way to handle this dependence. If we vary one
conductivity and freeze the past, the current through that throat is
monotone. If we allow the past to change, it need not be. In the
[3D sweep](evidence/loop_axes.tsv) 260 of 1,152 single-throat sweeps
showed both increases and decreases in the second pulse's signed transfer.
The proof below counts the pieces of the past on which monotonicity still
holds. It bounds their **average number across conductivity directions**
without enumerating the histories. This removes a factor of the volume
at every epoch after the first from a direct worst-case branching bound.

## Law and observations

Use [the implicit model](IMPLICIT.md), including the exact finite stock,
wall films, outlet, grants, dissolved load, plug thresholds and post-seal
trapping. Let E be the number of candidate undirected edges, Δ the maximum
degree bound (2d in the box), and z ≥ 1. Choose a canonical orientation
of each edge f with signed incidence vector b_f, positive at its low-coordinate
end. Draw independent c_f uniform on [1/2,1], independently of the other
inputs. In each epoch let x be the pre-solve load and H the live edges.
Solve and transfer simultaneously by

    L_c = Σ_{f∈H} c_f b_f b_fᵀ,      R = (I + L_c/z)⁻¹,
    u = R x,        F_f = (c_f/z) b_fᵀu,        a_f = floor(F_f + 1/2).

An inactive edge has zero transfer. A negative integer sends mass in the
opposite direction. Even on an exact tie the orientation is canonical.
The face never spends two different rounded values. This is nearest-packet
transport. The grant and precipitation decisions can be discontinuous.

The observer can request the exact discrete outlet ledger and at most B
distinct point histories, their shared faces, times, loops, neighboring
cuts within the budget and any postprocessing. Neither the conductivities
nor u are disclosed as real numbers. The plane extension uses the
[separate surface budget](LOOPS.md#private-seed-and-adaptive-transcript).
The current fixed-mobility Rust API implements points.

## A bound on the probability of a changed decision

The following lemma is independent of the lattice. It applies to a finite
bounded-degree graph of candidate edges with an arbitrary discrete update
rule. After fixing all nonconductance inputs, the previous **rounded**
decisions must determine x and H at the next epoch, with oscillation
max(x)−min(x) ≤ M. There can be additional discrete outputs computed
from those decisions. No exact potential or bare conductivity may silently
alter the next state. The volume or cost of computing a global update is
a separate issue. For the implemented law M = 96 suffices for every epoch.

Write

    λ = 4(1+2/z),      D = (M/z)(1+2Δ/z),      A = M E/(2z),
    G_T = Σ_{j=0}^{T−1} (1+λD)^j,     C_T = 6λ(E+A)G_T.

**Lemma.** For 0 < h ≤ 1/4, the probability that any live current on
any of T successive exact solves lies within h of a half-integer is at
most min(1, C_T h). This bound is uniform over the update rule above.
At fixed M, Δ and z it grows at most linearly with edge count and
exponentially with time. The probability is over the *original* independent
conductivities. Conditioning a particular throat on a realized history
can concentrate its law in an arbitrarily short interval.

### 1. Sensitivity while the past is fixed

On a frozen branch R is symmetric, nonnegative and stochastic. Indeed
P = I−L_c/Δ is stochastic and symmetric, and R is a geometric average of
powers of P. Thus |b_eᵀu| ≤ M. Differentiation on this branch gives

    ∂_e F_f = 1{e=f} b_fᵀu/z − (c_f/z) (b_fᵀR b_e)(b_eᵀu/z)

for active edges. Inactive variables have zero derivative. For any vector v,

    Σ_{e∈H} |b_eᵀv| ≤ Δ ||v||₁.

Apply this to R b_f, whose one-norm is at most two. It follows that
Σ_e |∂_e F_f| ≤ D, **with no factor E**. This also bounds the Lipschitz
constant in the maximum norm on the fixed-branch extension.

Vary just c_e. With e removed from the current graph, put
R₀ = (I + L_{−e}/z)⁻¹. Direct substitution in the linear equation gives

    R = R₀ − c_e (R₀b_e)(R₀b_e)ᵀ / (z + c_e b_eᵀR₀b_e).

Consequently every current is fractional linear, either monotone or
constant, on this interval. For its **own** axis, with
r = b_fᵀR₀b_f/z ∈ [0,2/z],

    F_f = (b_fᵀR₀x/z) c_f / (1+r c_f).

Its derivative in magnitude is at most M/z. Within h of a half-integer
the magnitude is at least 1/λ since |F_f| ≥ 1/4 and the derivative
has magnitude |F_f|/[c_f(1+r c_f)]. The self-axis response cannot be
identically a half-integer on a positive-length interval.

### 2. How many histories must a slice cross?

Fix all conductivities except c_e. After epoch t partition the c_e line
into positive-length open intervals of constant previous decisions.
Begin with one interval. Retain the old endpoints. Inside each interval
split at the distinct crossings of half-integers by nonconstant current
functions. Every step has finitely many such points. Constant ties make
no cuts. Ignore singleton endpoints in integrals over continuous uniforms.
This construction counts intervals even if a later state forgets an
earlier difference.

Let B_t be the sum over the E axes of the expected numbers of intervals
after t epochs, averaging over the other coordinates on each axis.
Thus B₀ = E. Let S_t(h) be the sum over f of the probabilities of a
live near-threshold current at epoch t. For this probability slice along
the **own** axis f. A previous interval I meets at most
1+2h+(M/z)|I| half-integer bands by monotonicity and the upper derivative
bound. The preimage in that interval of each such band has length at most
2hλ. Integrating with density two and summing the lengths |I| = 1/2
on each axis gives

    S_t(h) ≤ 4hλ [(1+2h) B_{t−1} + A].                         (1)

The key second calculation slices along **all** axes. A new interior
cut on axis e made by current f contributes 2h to

    ∫ 1{f live and near a half-integer} |∂_e F_f| dc_e

for all sufficiently small h, on the particular fixed slice. This is
ordinary substitution on a monotone branch, from one side of the band
to the other. Coincident cuts only increase the sum relative to the
number of new endpoints. Old endpoints cost nothing additional.
The factor becomes 4h with the uniform density. The necessary small h
may depend on the slice. Apply Fatou's lemma to these nonnegative
normalized integrals, then interchange the finite sums and use step 1.

    B_t − B_{t−1}
      ≤ liminf_{h↓0} (4h)⁻¹ 𝔼 Σ_f 1{live and near} Σ_e |∂_e F_f|
      ≤ λ D (B_{t−1} + A).                                   (2)

Thus B_t + A ≤ (E+A)(1+λD)^t. Substitute in (1), use 1+2h ≤ 3/2
and sum over t. This proves the lemma. Fixing all auxiliary inputs
could have selected any of the admissible update rules, so averaging
over them preserves the bound. This argument counts all feasible
branches on each line. Counting just the comparisons on the realized
path would not justify (2).

### 3. What generalizes

A discrete history can prescribe a different multiplier b in [0,1] for
each edge and each epoch before the solve. Replace c_e by b c_e in that
branch, allowing partial narrowing, complete blockage and reopening.
The same upper bounds on the derivatives still apply. A live
self-axis derivative near a half-integer still has magnitude
|F_e|/[c_e(1+r b c_e)]. Thus the lemma continues to hold. The coefficients
may also be nonidentical independent affine functions of uniform
[1/2,1] variables, taking values in [1/2,1] with slopes in [s,1]
for fixed s>0. Replace λ by λ/s. Local low-cost simulation additionally
requires locally computable multipliers and grants as below. The Rust
experiments use binary irreversible plugging and unit slopes.

## From the lemma to a lazy generator

Use the [same residue tape and outlet calculation](IMPLICIT.md#the-constructive-theorem).
For the continuous calculation q = Δ/(Δ+z). Approximate each c_e downward
on the grid of step 1/Q, where Q = 2^96 in Rust. To avoid overloading
notation here Q denotes this new precision, independent of the 48-bit
word size in the older solver. On that quantized graph set v₀ = 0. Use
J iterations of

    v_{j+1,i} = floor_Q((z x_i + Δ v_{j,i}
                   + Σ_{k∼i} floor_Q(c_{ik} (v_{j,k}−v_{j,i}))) / (z+Δ)).

Sum over live neighbors. Here floor_Q floors to multiples of 1/Q
even for negative differences. Use the same nearest-integer rule on the
resulting current. Assume integer z in this finite arithmetic rule.
For general fixed rational z ≥ 1 compare rational numerators
directly at the final rounding step. For the stated packet law put

    h_J = [M q^J + 2/(Q(1−q))]/z + D/Q.

The first J terms of the geometric inverse omit a nonnegative tail bounded
by M q^J for 0 ≤ x ≤ M. Inner and outer floors introduce at most 2/Q
per iteration, all errors downward. The potential difference incurs
one interval width, giving the first bracket. The last term follows
by integrating the derivative bound on the **frozen** extension from the
true to the grid conductivities. Intermediate conductivities need not
produce that history. Flooring the last current numerator to one grid
unit before integer rounding does not change the rounded value since
z is an integer and Q is even.

First give every site independent inputs and use exact film opportunity
words in both processes. On the complement of the lemma's event at h_J,
induct on the epochs. Identical rounded decisions up to now give the same
graph, load, film states, stock and grant. Every live current is farther
than h_J from its threshold, hence this epoch agrees too. This is a
simultaneous statement for **all discrete transfers in the lattice** with
iid inputs. It does not require selecting an edge before seeing the past.

The next two comparisons do not condition on the success of that
coupling. Work entirely with the finite-depth process. Radius TJ suffices
because the first iterate uses only x and a face uses two endpoint
potentials. The outlet is computed at birth. Its grants are fed into
later windows. Every dormant or active film has one receiving owner.
Change the exact films to their four-mode words at first logical use
within these windows, then use the private field code. These last two
steps only concern the observed dependencies. They do not pay a
volume factor. For the Rust point contract set

    w = min(n, 2TJ+1),     k = min(B+1, ceil(n/w)^d),
    N = min(m, k w^d),     c = ceil((12+120d+48dT)/180),
    W = 3 c k w^d.

**Adaptive theorem.** With independent private bytes, 2 ≤ T ≤ 8 and
the sizes supported in [IMPLICIT](IMPLICIT.md), for h_J ≤ 1/4,

    sup_{π∈Π_B} TV(full^π, lazy^π)
      ≤ min(1, C_T h_J + 2d N δ_face + 4.34·10^(−19)(W + 3cN)).

Use the trivial bound one for larger margins. The implementation
substitutes dm for E in C_T. See [the film and finite field proofs](LOOPS.md)
for δ_face and the adaptive rank calculation. In each direction the
first two 48-bit blocks supply the 95 independent bits of the rounded
conductance. The other epoch blocks are allocated and charged but unused.
No fresh uniform is added at a transfer. The final finite-seed statement
is for B addresses, even though the intermediate margin event was global.

For fixed d, z the margin part costs J and log₂ Q of order
O(T + log(m/ε)). For example, let K = max(1,C_T), take J at least
log(6KM/(zε))/log(1/q) and Q at least
6K(2/[z(1−q)]+D)/ε, rounding up and requiring h_J ≤ 1/4. Split remaining
error between the arbitrary-precision film and private input constructions
of LOOPS. The constants use M=96 independently of T. Birth costs W private
words, T outlet records and one window. Each point needs
O(w^d(c k + dTJ)) word operations and O(w^d(c+dT)) scratch words with
bounded d. Precision and addressing cost polynomially many bit operations
per word as detailed in LOOPS. Thus even polylogarithmic T and B still
give polylogarithmic birth and point work in m and 1/ε at fixed damping.
One can replace B point windows by the thickened planes in LOOPS at a
surface cost. An arbitrary global reaction functional without a cheap
way to compute it is outside this work bound.

## Exact conservation even on an unlucky seed

At the start x ≤ 63+24. On any later live site assume 2Δ+2 ≤ x ≤ 96.
The unfloored J-term update after face exchange equals its partial
solution plus q^J P^J x. This follows by telescoping on the weighted
graph and is a convex average of live inputs. At the implemented Q,
the effect of potential floors on any site's net exchange is below one
packet by 2Δ/[zQ(1−q)] < 1. Rounding adds at most Δ/2. By integrality
the pre-film stock lies between 2Δ+2−Δ/2 and 96+Δ/2 ≤ 99.
At most Δ films charge, leaving a positive stock. The outlet keeps
at most 50 and every other open pore keeps at most 66. The next grant
is at most 24 and at most six film packets can be released, proving the
induction. Plugs can only remove mobile material. The exact solve has
the same bound without the flooring term. The finite grants stay funded
by the old reserve rule. Every debit, credit, deposit and trapping event
therefore uses nonnegative integer accounts. Any two independently
recomputed windows agree on both sides of their common face, including
exact ties, regardless of depth or query order.

The [local solver](src/loops/implicit/quenched.rs) splits both fixed-point
operands into two base-2^48 limbs. The signed high product uses arithmetic
right shifts and 128-bit intermediates. A separate bit-serial test
checks 20,000 signed products. Another test changes all subsequent
candidate rounding words after the two initial blocks. Every pore and
live edge must remain identical over eight epochs.

## Can a local measurement inherit a linear formation cost?

[One local face](JOINED.md) connects this deterministic law to a capillary
test on **the same conductivities**. A single controller changes the length
of a diffusion step based on the chemistry of a connected region. Below
threshold the combined construction remains local. Above threshold, even
an observer who cannot read the controller can force linear sample cost
by looking at a single, specified transfer. This last result requires
sample-only access to the reaction probability.

## What the code actually challenged

* The [dense reference](src/loops/implicit/oracle.rs) uses the leading
  59 fractional random bits of each mobility to enclose it in an interval
  of width 2^−60. Each live-neighbor equation is
  (z x_i + Σ c_{ik}u_k)/(z+Σ c_{ik}). Use the smallest numerator with the
  largest denominator for a lower endpoint and conversely for the upper,
  rounding outward at 2^−48. Alternating Gauss-Seidel sweeps preserve
  inclusion even if an endpoint stops improving. The solver accepts only
  after both extreme signed drops with the correct extremal weights round
  identically. It aborts on a straddle. This certifies a whole mobility
  bin for this comparator's initial state and film words, independently
  of the local high-product arithmetic.
* The [depth sweep](evidence/loop_quenched.tsv) used 1,024 trials for
  each of six 2D and 3D settings. Every setting uses the same stream
  keys. Of 6,144 comparisons at depth one, 5,913 changed the monitored
  square history, 1,024 changed a monitored seal and 285 changed at
  least one grant. At depth 32 those counts were 102, three and two.
  None of the monitored records differed at 64 or 128. The 4,619,942
  enclosed reference decisions are counted once across depths.
  A separate [test](tests/loops.rs) checks genuinely compressed windows
  against full 280² and 68³ solves, including both orientations on a
  square across tile boundaries. Another sums every site, even in a
  deliberately inaccurate solve where the theorem gives only TV ≤ 1.
* The [conductivity sweep](examples/loop_axes.rs) varies each edge of
  eight 4×4 and eight 4×4×4 samples over 64 positions, keeping all
  other variables fixed. These 86,016 full solves count only changes
  caught on the grid. The [table](evidence/loop_axes.tsv) gives a
  lower bound on the number of runs on these particular slices.
  At epoch one the edge's own signed transfer is monotone in every sweep.
  At epoch two it is nonmonotone in 55/192 planar and 260/1,152 cubic
  sweeps. In 3D there were 198 adjacent position pairs in which the set
  of closed sites differed at that time. An interval with no sampled
  position can be missed completely. The lemma supplies the upper bound.
* The [scale run](evidence/loop_static_scale.tsv) fills actual private
  arrays with deterministic test bytes, solves the outlet, then reads
  four remote addresses in both orders. At side 10,000 in 3D it uses
  1,463,340,000 coefficient bytes in addition to scratch, z=18, T=2
  and J=36. It records six gross crossings along the square's four
  faces, one bonus and no seal at those four sites. At side 1,000,000
  in 2D, z=12, T=4 and J=50 it uses 77,184,480 bytes and three of
  the four sites seal. The bounds for **independent** input bytes are
  below 1.38·10^−5 and 1.71·10^−8 respectively. These numbers come
  from the theorem. [An integer calculation](LOOP_BOUNDS.md) independently
  reproduces both upper bounds. Neither sample is a trillion-site comparison.

The fixed precision can be inadequate. For instance for a trillion sites
in 3D with z=1 and T=4, increasing J alone cannot make the bound useful.
The term D/Q multiplied by C_T already exceeds one. This is a failure
of this certificate at the chosen precision. It does not prove a physical
impossibility. The [prior-art comparison](PRIOR_ART.md#permanent-conductivities-and-history-changes)
distinguishes the crossing recursion from results about fixed networks.
