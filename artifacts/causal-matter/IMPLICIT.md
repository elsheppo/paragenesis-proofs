# A lazy history even when one solve reaches the entire rock

The [pulse model](LOOPS.md) has random finite propagation. Here the exact
reference has **no radius bounded independently of n even in the first epoch**. A concentration
change at any site of a live component changes the exact implicit solution at
every other site in that component. We allow the observer to measure integer
face transfers, matter, plug times, wall receipts and reservoir history.
The intermediate real potential is private. This choice is substantive.

The follow-up [permanent conductivity result](QUENCHED.md) removes
the independent face-rounding draws by using fixed continuous disorder
and a bound on the number of possible history changes. Its probability
argument differs from the first-exposure argument below.

## The law

On a square or cubic box let d be dimension, D = 2d, m = n^d. Take
T epochs, z > 0, and L the unweighted Laplacian of all surviving edges.
Sites start open with independent uniform integers 0 through 63 dissolved and the
balance of 64 in immobile precursor. The loads are independent of all
threshold, phase and rounding draws. Independent uniform plugging thresholds
are 8 through 71. A single outlet at the center stays open. Each oriented
receiving face has the rechargeable one-packet film with independent phase
ρ from [the temporal lemma](LOOPS.md#temporal-receipt).

Let g = 2D+2. The initial stock is (gT + 10 ceil(T/2))m. Initially the
previous return is zero. At each epoch reserve g packets per site for
each remaining epoch, including this one. Grant g per site plus ten if
yesterday's return reached 20 and the excess stock covers 10m. Charge
the full amount. Release any films due at this time. At sealed sites all
new material is trapped. Else add it to the dissolved load x.

On the live graph the **full law** solves one backward Euler step

    (I + L/z) u = x,             F_ij = (u_i − u_j)/z.

Orient every face once, toward the larger coordinate. For every live face
and epoch take a fresh independent uniform U in [0,1). Transfer

    f_ij = floor(F_ij + U_ij)

packets in the signed direction. Simultaneously debit i and credit j.
Put one packet from any nonzero arrival into its vacant receiving film.
Of the free remainder y, a port returns floor(y/2) to the stock.
Every other site deposits ceil(y/3). At threshold it closes irreversibly,
trapping the remaining liquid and deleting all incident edges. Continue
the same release and trapping rule in later epochs. Thus threshold crossings and
the next solve both depend on the preceding transfers. This stochastic
rounding is part of the physical **reference** used here. The results
would not follow by silently adding noise to deterministic measurements.

The [implementation](src/loops/implicit.rs) uses integer z from 1 to 3D,
1 ≤ T ≤ 8 and Q = 2^48. The fixed-width bounds assume a 64-bit host,
4 ≤ n ≤ 10^6, m ≤ 2^44, 1 ≤ B ≤ 2^44, 1 ≤ J ≤ 1024 and w^d ≤ 2^32−1,
with enough storage for the chosen plan. Iteration depth J is an accuracy parameter independent
of the physical epochs. The domain is reflecting. Geometry changes between
implicit solves. Both intra-box and inter-box faces have identical rules.

## The constructive theorem

Set P = I − L/D on open sites, which reflects blocked steps, q = D/(D+z).
Let M bound every pre-solve concentration. In the code M = 64+(24+4d)T.
The capped generator starts each epoch's calculation at v₀ = 0 and uses

    v_{j+1} = floor_Q((1−q)x + qP v_j),     j = 0,…,J−1.

Here floor_Q rounds down to the grid of multiples of 1/Q. Use v_J
instead of u in the signed flux formula and round U down to that same
grid. Define

    a_J = (M q^J + 2/(Q(1−q)))/z,
    w = min(n, 2TJ+1),   k = min(B+1, ceil(n/w)^d),
    N = min(m,k w^d),    c = ceil((12+120d+48dT)/180),
    W = 3 c k w^d.

For any adaptive observer of at most B point histories, including the
complete outlet ledger, all times, loops and any postprocessing of these
addresses, the law implemented from independent bytes satisfies

    sup_policy TV ≤ min(1,
       dTN(2a_J + 2/Q) + 2dN δ_face + 4.34·10^(−19) (W+3cN)).

The face term is for films and is given in [LOOPS](LOOPS.md). The last
term is the same finite-field penalty. A separate method for planes is
to substitute halo TJ in the section proof there, charging the sites of
the thickened slabs. The current implicit Rust API implements point
histories. The complete plane API is exercised in the pulse engine.

Birth uses W private words, T physical ledger records, and one outlet
window. A point including all its previous states needs one window of
at most w^d sites. Each costs O(w^d (ck + dTJ)) word operations, counting
Horner evaluation and the actual fixed-width solver. Workspace is
O(w^d (c+d+T d)) words in addition to the seed. The mixture and all
face directions are charged. No global factorization or training set is used. If w = n or the
budget saturates the field, this implementation can allocate a volume.

For fixed d and positive rational z and bounded or polylogarithmic B,T, this gives polylog
point and birth cost in m and 1/ε with suitably increased precision.
For instance, for the analytic truncation part, J at least

    ceil(log(max(1,8 d T m M / (z ε))) / log(1/q))

suffices by N ≤ m, with at least one iteration. Take Q a power of two
larger than 16dTm(1+1/[z(1−q)])/ε and allocate the remaining error to
the film and the finite tape as in LOOPS. The tighter numerical check
uses the local N. As z becomes small this sufficient radius grows.
A deterioration of this upper bound alone is **not** a lower bound.

### Why a finite radius suffices in law

The resolvent is (1−q) times the sum of q^r P^r for r ≥ 0. All terms
are nonnegative. The tail on x lies in [0,Mq^J] entrywise. On an open
connected component every pair has a finite positive-probability path,
so the exact inverse has positive entries throughout. Floor errors in
the partial sum accumulate to at most 1/(Q(1−q)) by contraction.

A computed face knows both endpoint potentials to depth J. Each needs
current data within J−1 since iteration one uses only x. The owner's
reaction and incident faces therefore use radius at most J. This includes
all edges needed to know the reflecting self loops. Induct through time,
first at the outlet, then for every requested site using the committed
grant sequence. A halo of TJ is exact for this **one truncated global
process**. Overlaps cannot assign different transfers. At depth one even
a grossly inaccurate result is still one conservative world.

Compare the finite-tape generator first to an iid-input truncated process
using the residue proof in LOOPS. The outlet costs one additional window.
Now couple that iid process to the infinite-support equation. Drive all
query choices using the **truncated** transcript. Do not condition on
previous successes of the comparison or on the full answer. Reveal only
logical dependencies, irrespective of when the implementation physically
prefetches a block.

For a new target, expose successively the earlier states needed out to
distance J(T−t) at epoch t and all incident edge decisions needed to
obtain those states. Compute the truncated pre-round flux before revealing
the fresh uniform for that edge and epoch. Reuse any decision already
exposed, including shared dependencies with the outlet. A fresh uniform
stays independent of every previous logical exposure and of the current
truncated pre-round flux. Flag the edge if that flux plus U lies within
a_J + 1/Q of an integer. Conditional on the past of this revealing
procedure its probability is at most 2a_J+2/Q, for either sign of flux.
The private field may fetch bits ahead of time. Its statistical replacement
by independent site variables was completed before this step.

If no flags or film discrepancies occurred, prove agreement **afterward**
by induction on physical time. Previous local states and the grant agree
on each required dependency set. Whatever the exact states outside it,
the first J terms agree with the local unfloored partial solve. Each
exact tail is between zero and Mq^J, so their difference is at most
Mq^J in magnitude. Add both floor allowances. This gives a_J on the
flux, hence identical signed transfer at every unflagged decision.
Consequently film occupation, abrupt closures and even a discontinuous
reservoir decision agree. There were at most dTN distinct face choices
and 2dN film words. A union bound on first exposures proves the claim.
This argument permits an adversary to chase the largest previously
observed gradient. It fails if an observer gets the exact real potential,
the private noise or uncharged global side information.

### Conservation and positivity for every seed

Let v* be the J-term partial solution before flooring. The key identity is

    x − L v*/z = v* + q^J P^J x.

It follows by telescoping the geometric series. This is a convex
combination of stochastic averages and retains the minimum and maximum
bounds of the open-site input. The same conclusion holds for the full
implicit step. For the finite implementation, flooring changes the
left side by at most D/(z Q(1−q)) < 1, since the potential errors all
have the same sign. Simultaneous integer transfer adds an error strictly
below D. At most D films take one packet each. As x ≥ 2D+2, the free
inventory is positive for **every** seed. Before film capture, integrality
bounds the new maximum by max(x)+D. Adding the next dose and at most D
releases justifies M above. Even the largest fixed-point numerator is
bounded by 24·352·2^48 < 2^62. Intermediate signed changes are accumulated
before application. Sequentially spending the outgoing flows could overdraw
a site with large simultaneous inflow.

Each transfer is used once with opposite signs. Film charging and discharge,
precipitation, closure, trapping and port credit are exact changes of
account. At any settled epoch each site's inventory plus cumulative outward
transfers and returns equals 64 plus grants and inward transfers. Thus
every split, including a cut through a loop, cancels identically.
The sum plus stock is invariant even on seeds for which the approximation
changes a closure.

## Independent refutation

The [reference](src/loops/implicit/oracle.rs) solves the entire box by
alternating monotone Gauss-Seidel interval sweeps, starting at zero and
the maximum load. It divides by z plus **actual** open degree, rounding
each lower endpoint down and upper endpoint up. Positivity of the update
preserves inclusion after every individual site. For a stopping width
of 32 grid units it then checks that *both extremes* of each face drop
give the same integer. A straddle aborts. This certifies every accepted
reference transfer for the supplied discrete dithers, without assuming
a particular floating-point residual implies correct rounding.

The [depth sweep](evidence/loop_implicit.tsv) uses common inputs and
deliberately small full boxes to isolate truncation error. Each setting
has 4,096 draws. Across six settings 18,492,248 reference transfers
were resolved. The same reference is reused across depths. Four-site
histories changed on 24,052 of 24,576 cases at depth one and on one at
depth 64. At depth 128 all monitored seams, grants, closures and ledgers
agreed. There is no theorem of exactness at 128. In a potential flow
the graph has cycles, but a strictly downhill directed circulation is
impossible. The last column sums cumulative sends along the oriented
square at the four epoch ends. It is a repeated-observation statistic,
not transported mass around a closed streamline.

A separate [test](tests/loops.rs) checks narrow windows across residue
tiles against full 380² and 70³ interval solves, including the corner and
outlet. The depth sweep checks both directions of every square edge.

The [large cases](evidence/loop_green.tsv) allocate actual field coefficient
arrays using deterministic test bytes for repeatability. They check port
feedback, a remote square, all its site balances, one direction on each shared edge and reversed reads.
The 10,000³ test used depth 24 for two epochs, z = 18 and four addresses.
Its analytic bound with **independent** bytes is below 1.70·10^(−6).
The arrays took 438,083,040 bytes in addition to scratch memory. The
million-by-million test used five epochs, depth 48, z = 4 and a separate
138,816,600-byte field. Its bound is below 4.79·10^(−6). Neither number
measures observed TV. Neither run expands a trillion-site reference.
