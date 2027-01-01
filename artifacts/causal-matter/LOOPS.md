# Creating a reacting lattice with lateral loops

A million sites, a billion sites and a trillion sites took the **same 12,375,016
bytes of private field data** for the same sampled 12 movement rounds and
eight point histories. All three paid for the reactions at two physical ports.
At the largest size, those ports returned 29 packets over six pulses and the
chamber released three extra doses across the lattice. See the [raw
measurements](evidence/loop_scale.tsv). Other clocks cost different amounts.
The private seed, the physical ledger, temporary working storage and the
observer's answer are separate costs.

The key move is to commit **the random inputs of a single spatial process**.
There is no assumption that neighboring boxes are conditionally independent
given a few visible flux totals. Their overlapping dependencies are recomputed
from the same inputs. One latent assignment settles every future disagreement
about what crossed a shared face.

The [permanent conductivity theorem](QUENCHED.md) goes further. It
allows instantaneous dependence across an entire component and
deterministic packet rounding. The [combined law](JOINED.md) uses
that same conductance field for a capillary test with a sharp change
in the cost of learning the chemistry.

## What is proved

Fix a reflecting box of side n in d = 2 or 3, m = n^d. Take T chemical epochs,
a geometric pump clock, the contact stage in [WASH](WASH.md), and the
reactive law below. Let B bound the number of distinct point addresses.
Return arbitrarily many old times at these addresses, the macro history,
directed transfers in either direction, any loops through the addresses and
arbitrary functions of these answers. A second contract replaces B point
addresses by B entire plane sections, with all their times. A loop of k
previously unseen sites costs k point addresses unless covered by the plane
contract. A box balance uses only its inner face sites or at most 2d planes.
No contract counts a volume of independently resolved pixels as one bit.

For fixed efficiently computable subcritical capillary probability p and fixed T and B, at any
positive tolerance ε there is a private-seed implementation with

* polylogarithmic birth work, private bits, and work per point in m and 1/ε,
* a macro ledger of O(T + R^d) words for two ports and pressure radius R,
* exact replay and exact mineral conservation for **all** addresses and seeds,
  even outside the statistical budget,
* total variation at most ε for the **whole adaptive transcript**, uniformly
  over policies with that budget, including computationally unbounded policies.

For the plane contract multiply the leading private storage and initialization
by at most a surface factor O(n^(d−1)) with polynomial factors in the radius
given below. Work to report a section includes its size. All asymptotic
statements allow word precision to grow. The shipped fixed-width instance has
an explicit error floor, not an arbitrary-precision promise. The result also
holds for polylogarithmically many epochs and point addresses with corresponding
polynomial factors. The threshold in [WASH](WASH.md) concerns the fast pressure
stage only. **Every narrow interior edge still passes pulse flow until sealed**.

This is a finite-time theorem for stochastic batch transport. Common pump times
and directed coalescence are physical assumptions. It does not solve a general
continuously moving diffusion PDE. The reduction needs screened space-time
dependence and a sparse set of explicit long-range actions. No theorem here
covers the exact sum of an arbitrary nonlinear statistic over all hidden sites.

## Reference law

The following description specifies a generator even if all sites are visited
from the beginning. The [dense implementation](src/loops/reference.rs) uses
union-find, a gather pass, explicit future release buckets and full snapshots.
The [local implementation](src/loops/pulse.rs) scatters flows and replays a
window. Both use integer mass.

1. Each site initially has one immobile precursor. For each positive coordinate
   direction draw a wide-pore bit with probability p, including a blind stub
   at the positive external edge. Only actual interior bonds conduct.
   Run the central pressure wash with the wired outside manifold. Keep the
   electrode vote, the contacted set and its irreversible marks. Remove the
   manifold. A site's plugging threshold is 3 plus an independent uniform
   integer from 0 through 15 plus its number of positive-direction wide bits.
   A successful wash deposit counts toward that threshold. Two fixed ports
   at opposing quartiles on the central line never plug.
2. The stock starts at (2T + L)m − 1, with L = 1 for the original experiment
   or ceil(T/2) for rechargeable films. Reserve two packets per site per
   remaining epoch including this one. Send two per site plus a third if the
   excess covers m and the previous two ports together returned at least
   two packets for a high vote or five for a low vote. Previous returns
   start at zero. No predictor of future flow enters this rule.
3. Release due wall packets into their owner. At a plugged site trap all
   arrivals including the new grant. Else they join the mobile batch.
   The geometry stays fixed throughout a pulse. Each epoch has an independent
   common duration K with Pr(K=k) = 2^(−k), k ≥ 1. Each movement round,
   each site independently chooses one of four equiprobable planar directions
   or one of six cubic directions plus two holds, each slot equally likely.
   Send the whole mobile batch along the arrow. An outside or plugged target
   causes a hold. Simultaneous arrivals coalesce. Debit and credit each actual
   crossing once at its full amount, even when opposite streams cancel in net.
4. A vacant receiving face removes one packet on its first nonzero arrival
   and stores it **at the receiving site**. The packet cannot move again
   during this epoch. In the original model that face cannot charge again.
   In the rechargeable model a discharged face is immediately available
   for a new arrival. Section [Temporal receipt](#temporal-receipt) below
   specifies both laws. At epoch end a port returns its remaining mobile
   load to the stock. At every other site the load becomes solid. A site
   reaching its threshold closes permanently. Continue to account for its
   films and further trapped matter. The history includes throughputs and
   committed release dates, with dates beyond T censored to T+1 in the
   rechargeable model. No future random schedules or phase labels are exposed.

There is a simple falsification of subtree symmetry. Let a site a immediately
left of a site b across the middle cut. In the first movement round
a sends two packets to b with probability q = 1/4 or 1/8. The two receipts
agree almost surely. Swap a with an interior cousin c on the left while
retaining oriented face labels. Conditional on K₁ = 1 the probability of
disagreement is 2q(1−q), since the two outgoing arrows are independent.
Even without exposing the clock the mismatch has probability at least
q(1−q). Removing the seam instead gives zero crossings. A four-edge
plaquette can carry a simultaneous directed circulation of two packets per
edge with probability at least q⁴/2. The graph contains loops through x, y
and z. The transfer rule can merge two nonzero masses into one, changing
the multiset of local states. This rules out the earlier within-class permutations for these kinetic
states. A different representation with growing latent state is possible.

## Screening and the birth construction

For a frozen set of open sites let P be the symmetric attempted-move kernel,
including reflection. An isolated tagged packet before any film capture
has endpoint kernel for the **uninterrupted** excursion

    sum_{k≥1} 2^(−k) P^k = (P/2) (I − P/2)^−1.

The probability of reaching graph distance r ≥ 1 is at most 2^(1−r).
A capture can shorten a flight. This killed Green kernel does not by itself
control closure cascades, and the paths of several solute packets are
dependent. Instead charge **every** movement and reaction round. If total
duration h exceeds H, replace the clock globally by one step per epoch.
The probability of replacement is exactly

    δ_clock = 2^(−H) sum_{j=0}^{T−1} binom(H,j).

Indeed h is the index of the T-th zero in fair bits. Taking H at least
4T and 8 log(1/η) suffices for probability at most η by Hoeffding.
For the pressure wash use the single capped search in [WASH](WASH.md),
with hard error δ_wash. For the explicit radius estimate use
r = min(R, floor((n−1)/2)) when R ≤ floor(n/2) and cap the path-count
bound at one. For R > floor(n/2) use the complete wired search and zero
error. This accounts for the nearer positive face when n is even.

**Locality lemma.** Fix the pressure ledger, clock and past grants. At the end
of round j, the state at x, including every incoming and outgoing receipt,
depends only on inputs at max-norm distance at most j. This follows by
induction. Each incoming edge has one donor, each accept decision uses
pre-round state, and the reaction and discharge maps have radius zero.
A local box with h extra layers and reflecting artificial walls therefore
agrees throughout its requested center. An erroneous transfer involving
the exterior can affect the outermost layer after one step and can travel
at most h−1 more. A plug never changes an earlier movement.

At birth, run the wash and two windows around the ports, applying the grant
decided by the previous ledger. Each center's true return follows from
locality. Record only that center's credit, even when the windows overlap.
The next grant is thus the exact full-box grant by induction. Retain the
ledger and private seed. Reconstruct any requested window by feeding it
the committed grants. Pumps outside the window have no further effect.
This is forward reuse of the joint draw of inputs and observations. It
samples the conditional law given the ledger when the private randomness
is retained with it. It is **not** a sampler given an arbitrary edited
ledger, or a uniform conditional-TV claim for rare ledger values.

**Conservation.** At every site and settled epoch,

    solid + trapped + precursor + occupied films + returned + sent
        = 1 + cumulative grants per site + received.

During movement add the mobile inventory on the left. Equality follows
operation by operation. Summing over a box cancels the two signed receipts
of every internal face. Its retained inventory is its initial and delivered
budget plus net inward flow on the boundary less port withdrawals.
[World::balance](src/loops/pulse.rs) evaluates exactly that statement.
Subdivision cancels sibling transfers identically, in any order. The root
plus the stock equals m plus initial stock. Thus even an unexpanded child
has a well-defined budget. Separate totals of unseen solid and dissolved
matter need further work. There is no projection that guesses them.

The argument applies verbatim to bounded-radius synchronous local kernels
with random-access independent local inputs, coalescence, history and irreversible
changes. More general quenched fields need their own sampling and cost bounds. Replace h by the sum of all dependency radii. Additional global
drives must factor through a charged collection of local measurements and
the old ledger. Expose all decisions in time order. A newly selected port
costs one more cone, even when chosen adaptively. A dense instantaneous
feedback from unmeasured sites cannot be inserted as a free scalar.

## Committing shared faces at birth

To store explicit exchange across a fixed coarse partition, reserve its
B₀ supporting planes **in addition** to the B future sections in the plane
code below. A plane normal to axis j with β = 2i−1 contains the closed cells
centered at i−1 and i along that axis. Replace B by B₀+B before buying the
tape. A later isolated point can also be charged as one plane through it.
A site already on a reserved plane costs no further plane. Perform the
birth calculation first, then run the boundary balance at every epoch.
For each of F rectangular shared interfaces keep T signed cumulative
sums or the two directional sums. Computing individual face histories
and grouping them costs at most O(T B₀ n^(d−1)) point replays on a regular
partition of bounded overlap. Additional retained ledger space is O(FT)
words. A fixed partition thus costs surface times polylogarithmic work.
The same rank and coupling arguments apply to the expanded contract.

A [worked example](PARTITION.md) commits one partition of a 128³ world
and later uses its final receipt to choose a point. The cheaper trillion-site
point experiments commit only the pump and wash ledger. Their other
exchanges are implicit in the tape. A few sums alone cannot independently
seed two neighboring volumes with the correct law.

## Temporal receipt

The unit-passage kernel is the same spatial continuum with backward Euler
time as in [HISTORY](HISTORY.md). Define

    r_j = 1 / (1 + π²(2j+1)²),    C = tanh(1/2) = sum_j 4r_j,
    ρ = sum_j (4r_j/C) δ_{r_j},   m_i = sum_j 4r_j(1−r_j)r_j^i.

An emptying opportunity succeeds with probability 1−r given phase r. A
single charge drawn from ρ has release probability m_i/C at lag i+1.
For a rechargeable oriented face choose one phase for its life and use
independent trials conditional on it at the T−1 subsequent epoch starts.
Two hold opportunities on the same face have covariance Var_ρ(r) > 0.
A held packet's survival selects slower modes. This is a stipulated random
wall law whose first response is the normalized common impulse. It does
not model the entire two-ended linear continuum, nor inherit a universal
92-bit guarantee. Both sides commit the same crossing and only the receiving
side owns the packet.

**Positive compression lemma.** Let a = T−1. A k-node positive Gaussian
quadrature of ρ gives the **exact distribution of the entire opportunity
word** if a < 2k. In general the TV error is at most

    2^(2k−1) binom(a,2k) c_k / C,
    c_k = ((2k)!)² / (2 (4k)! (4k+1)!).

For any event on the word its conditional probability is a degree-a
Bernstein polynomial with coefficients in [0,1], obtained by averaging
the event over words with the same number of failures. The derivative
of order 2k is bounded by a!/(a−2k)! times 2^(2k−1) by finite differences.
Interpolate value and first derivative at the k nodes. The Hermite
remainder is bounded by this derivative divided by (2k)! times the
squared monic orthogonal polynomial. The quadrature is exact on the
interpolant and the remainder vanishes at the nodes. To bound the norm,
write r = z/(1+z), where the unnormalized measure in z is
dη/(1+z) with η from HISTORY. For its degree-k monic orthogonal polynomial
Q_k **for η**, the candidate (1−r)^k Q_k(r/(1−r)) has leading coefficient
of magnitude at least one by positivity of the roots. Its squared
ρ-norm is at most c_k/C by the polynomial norm identity in HISTORY.
Normalize the leading coefficient and use minimality. Equivalently the
quadrature nodes are the zeros of the monic ρ-polynomial. Polynomial
division and orthogonality give exactness to 2k−1, and integrating squares
of the cardinal polynomials gives positive weights. This proof covers
events that depend on the full sequence of recharges and branch decisions.
For a fixed tolerance one may always take ceil(T/2) nodes. The factorial
term comes from spatial diffusion, not a universal mixing exponent.

**Converse for a fixed number of persistent phases.** Let h_k be the
minimum squared monic norm at ρ. Take any competing mixture with k hold
probabilities x_i and conditionally independent trials. If a ≥ 2k,
test the first 2k binary hold indicators Y with the bounded statistic

    product_{i=1}^k (Y_{2i−1}−x_i)(Y_{2i}−x_i).

Its expectation vanishes under the competitor. Under ρ it is the
integrated square of the monic product and hence at least h_k.
Its range lies in [−1,1], so TV ≥ h_k/2. Since the HISTORY measure
μ has density C(1−r) relative to ρ, h_k ≥ d_k/C with d_k comparable
to c_k by [HISTORY](HISTORY.md). At a = 2k the Gaussian rule has
even-parity probability error exactly 2^(2k−1)h_k by expanding
(1+(1−2r)^(2k))/2 and subtracting the monic square. Thus for
2k ≤ a ≤ A₀k at fixed A₀ the best log TV is −4k log k + O_{A₀}(k).
This is a latent-word result. Idle or sealed stores can hide errors.
General hidden Markov models are outside the competing family.

**Finite certificate.** [film.rs](src/loops/film.rs) uses four dyadic modes,
without trusting their numerical derivation. Write Q = 2^62 and A = CURRENT.
The [unit certificate](NINETY_TWO.md) gives aggregate error ≤197/Q in C
and m₀ through m₁₇ together. The j-th raw survival moment is
1 − (sum_{i<j} m_i)/C. Its error from using the tabulated ratio is ≤197/A.
The integral check multiplies each of four positive weights by its node
j times rounding down at Q. Each node < 0.1 makes cumulative truncation
< 10/9 units per weight. The worst difference from the floored target
ratio through degree 15 is ≤16 units. Including target rounding gives
uniform error ≤197/A + 24/Q. Expanding each word probability as
r^f (1−r)^(a−f) and summing absolute errors gives half of 3^a times this
bound. The 60-bit arithmetic partition floors three initial weights and
one split per live prefix. At most 3 + 4(2^a−1) unit intervals can be
lost in a coupling. Thus the per-face charge used in the code is

    δ_face = 3^a (197/A + 24/Q)/2 + 4·2^a / 2^60.

The independent reference samples j with proposal mass
1/((j+1)(j+2)) and accepts with probability 2(j+1)(j+2)r_j/C. This is
at most one (largest at zero), and gives exactly ρ with ideal uniforms.
The stress comparator uses floating arithmetic. The theorem compares
against the mathematical law.

For single-use stores the original 18 probabilities are normalized by
A and all residual mass assigned to lag 19. Normalized aggregate prefix
error costs ≤197/A, the omitted tail ≤3/(A−197), and rounding 18 CDF
boundaries costs ≤18·2^(−60), altogether <1.10·10^(−16) per oriented
face. The proof never applies a norm estimate on expected concentration
to a discontinuous plug threshold.

## Private seed and adaptive transcript

Condition first on the capped clock, independent of all sites. A site
consumes 4 threshold bits, 8d geometry bits, 120d film bits and 3h movement
bits. Let c = ceil((4 + 128d + 3h)/180). Three independent field elements
per column provide 180 low bits. The [point code](src/loops.rs) uses

    w = min(n, 2 max(h,R)+1),   k = min(B+3, ceil(n/w)^d),
    W = 3 c k w^d    private field words.

Give every coordinate residue modulo w its own independent polynomials
of degree less than k over the prime field P = 2^61−1. The evaluation
point is one plus the mixed-radix quotient tile index. One h-window
contains at most one location of each residue. The wash including its
queried bond owners lies in one R-window, unless the whole box fits.
When pressure reaches the shell we stop before expanding it. Even with
two pumps, any union of B point histories therefore consults at most k
distinct labels per polynomial. Vandermonde rank gives independent
uniform values on every such union. The tile is an address, never a wall.

**Plane code.** A closed cell with integer center x intersects the plane
2 v·x = β if |2 v·x − β| ≤ ||v||₁. Thicken by h in max norm.
Along any lattice line parallel to the largest component of v the thick
slab contains at most J = d(2h+1)+1 sites. The last one covers exact ties.
The [sectional field](src/loops/sections.rs) sums independent degree < k
polynomials, one per axial line and output coordinate, evaluated at the
position along that line plus one, where now

    k = BJ + 2(2h+1) + 2R+1,
    W = 3 c min(m, d k n^(d−1)).

Use a dense independent seed if smaller. To see full rank on any supported
union, assign each slab to its largest axis and the three birth windows
to any axis. Write k_j for the total widths assigned to j. For any
nonempty subset F of this union, |F| ≤ sum_j k_j |π_j F|, where π_j drops
coordinate j. A nonzero row relation with support F would require every
occupied line in **each** direction to contain strictly more than k
members by Vandermonde. Then |π_j F| < |F|/k for every j, a contradiction.
This is the [section argument](SECTIONS.md) applied to dependency slabs
on the physical lattice. The result covers arbitrary normals, overlapping
cuts, different times, and cuts deliberately chosen at a tie.

**Adaptivity.** Fix the observer's coins. Expose primitive variables privately
as they are first needed, retaining old values on a repeat. For every realized
prefix the decisions of the sampler and observer are determined by previously
exposed values. Its next fresh evaluations have the same conditional law as
fresh independent field elements because the union, including those evaluations,
has full rank. Equivalently fix any full path and compare its probability
on its fixed support. There is no exponential union bound over possible paths.
Randomized policies follow by mixing. Workspaces, private field values, seed
including Field::site, and timing diagnostics are excluded from the transcript. Contact marks are
separate fresh draws, recorded in canonical order, counted in the ledger.
The statistical proof assumes independent uniform seed bytes and genuine
contacts. Short test keys and OS smoke tests do not establish that assumption.

Let V = min(m,(2h+1)^d), U = min(m,(2R+1)^d). For points put
N = min(m,(B+2)V), for planes N = min(m,2V+BJ n^(d−1)). Reducing one
uniform 64-bit coefficient modulo P costs <8/2^64 TV. Taking 60 low
bits costs <1/P per exposed field result. Hence the implemented bound is

    sup_policy TV ≤ min(1, δ_clock + δ_wash +
       max_{T≤h≤H} [ 4.34·10^(−19) (W + 3c min(m,N+U)) + 2d N δ_face ]).

First couple clock and pressure to their single global caps. Couple
the coefficients, expose the field by the rank argument, and couple
fresh low words. To charge the temporal approximation, expose only
geometry in the pressure search, then reveal complete latent film words
on first use in a pump or query window. Each new word is independent
before exposure. A discrepancy can affect arbitrarily many later decisions
but is charged once. Deterministic observation cannot increase TV.
The maximum over h matters because the coefficient plan can get smaller
when the number of quotient tiles drops.

**Work.** For two ports, the stored physical ledger has T grants and return
pairs plus at most U tags and coordinates. The private tape costs 16+8W
bytes. A point costs O(V (dc k + H + T + log(2+U))) word operations in
the reference implementation with bounded d, including Horner evaluation,
history lookup and replay. Use k = 1 in the dense plane case.
Birth costs O(W) plus two such points and O(U (dc k + log(2+U))) for
wash exploration. A query needs O(V) cells of workspace at fixed precision.
A rectangular patch can replay the union halo once. Plane enumeration
takes O(n^(d−1) + output size) plus the point work per report. A retained
box balance needs only boundary windows, with O(d) faces.

For unbounded m, use a binary extension field with enough bits for distinct
labels, uniform bit strings as coefficients, and precision high enough for
the desired TV budget. A field of degree a power of two can be constructed
recursively by adjoining a root of X²+X+b for trace-one b, found by testing
basis vectors using repeated squaring. The trace polynomial is nonzero of
degree below the field size, and X²+X maps onto the trace-zero subspace
by kernel size two. All field operations and construction cost polynomial
time in the bit length. For films, one exact alternative precomputes the
T+1 survival moments to O(T + log(dN/ε)) bits plus guard bits using the
positive interval series and division from NINETY_TWO. Binomial expansion
then gives prefix masses. A prefix interval's left endpoint is a sum of
at most T preceding sibling masses, each needing only O(T) terms.
Round conditional splits on sufficiently many bits, clamping to the
parent interval. More explicitly the unnormalized left-child target
can be rounded separately to an integer quota at each visited prefix
and clamped to the available parent count. At each split, the additional
unmatched probability beyond the parent's error is at most twice the
local quota error. There are fewer than 2^T prefixes, so
O(T + log(dN/ε)) bits with a sufficiently large constant suffice even
without a positive quadrature. Only one path is evaluated. All factors
remain polynomial in T, B, log m and log(1/ε) at fixed subcritical p.
For uncensored single-use dates lump the tail after M at M+1. Its
probability is E_ρ r^M < 10^(−M). Choose M ≥ log₁₀(6dN/ε) and approximate
its M CDF entries to error ε/(6MdN) each. Approximate p to
O(ε/(d(N+U))) and charge each of the at most d(N+U) encountered wide
bits. Allocate a fixed fraction of the budget to each source, tightening
the constants as needed. The interval series in NINETY_TWO uses rational
coefficients. At target precision b, O(b+M) Taylor terms suffice since
the norm of the j-th term is bounded by 2^(−j)/(2j)!. The constant
dominance of the denominator also holds for all degrees by summing this
bound (its entire nonconstant norm is below 0.3). Formal division to M
terms is polynomial with exact rational intermediates. This proves the
asymptotic assertion independently of machine constants.

## Boundaries and reproduction

In the original stock model the surplus above future base grants is
m−1 plus cumulative returns minus m per bonus. For fixed T and movement cap H
only the two bounded port cones can return packets. Thus a second bonus is
impossible for sufficiently large m in the capped process. The original
geometric clock has positive probability of an arbitrarily long first
pulse. In three dimensions a coordinated realization can direct every site toward one port
along decreasing distances, with the port holding. At most m−1 packets
charge films en route. At least m+1 arrive, enough to fund two bonuses
when T ≥ 3 and the next ports hold. The rechargeable experiment pays for
multiple decisions explicitly. A high-gain pressure signal and a small
number of outlets are permitted. A single unknown marginal rate can make
birth linear above the capillary threshold. See [WASH](WASH.md) for the
access assumptions and [VALIDATION](VALIDATION.md) for evidence and
[PRIOR_ART](PRIOR_ART.md) for precursors.
