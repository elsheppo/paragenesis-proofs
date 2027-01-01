# How much can one inlet reveal?

The question “must a generator pay for the whole rock?” has different
answers for different instruments. Here is a lower bound with **no hidden
specimen, unknown rate, spatial anonymity or restriction on the decoder**.
It charges independent random bits needed for a committed exact reading.
A second result below trades reads against sensitivity for a binary assay.
[WASH](WASH.md) gives a one-bit bound without that sensitivity restriction
when the reagent rate is accessible only through fresh contacts.

## One voltage with a known law

Use the same Bernoulli capillary graph in d = 2,3. Implement the exterior
manifold by additional always-present edges between neighboring boundary
sites. They form a connected shell. Parallel bonds are allowed. This
changes no pressure connectivity and keeps the maximum degree bounded.
Let E ≤ 2dm be the number of candidate edges including the shell, and o the
central inlet. After pressure propagation every activated site independently
gets a fair binary deposit X_i, with the complementary precursor trapped.
Use zero elsewhere. Take p dyadic or with accessible binary digits. All rates, the family of conductances and the law of
the newly generated geometry are known to the creator.

Add a passive linear readout to the wash. Each node is coupled with unit
conductance to its local reference X_i, and with conductances g_e in [1,2]
to its live neighbors. The reading is

    Y = e_oᵀ (I + L_g)^−1 X.

This could equally be the potential of an auxiliary, one-step implicit
diffusion measurement. It draws no mineral. Its current balance at each
site is exactly Kirchhoff's law. A read of the calibrated real Y is a
different observer contract from a read of the discrete transfers in
[IMPLICIT](IMPLICIT.md).

**Theorem.** There is a fixed, uniformly specified profile such that, for
every edge realization, a single exact Y separates all 2^|C| possible
markings of the inlet component. Below p_c the law has an exact generator
of bounded expected exploration size and expected polylogarithmic symbolic
description cost. Above p_c and for sufficiently small fixed TV error
any generator needs Ω(m) independent random bits in expectation to answer
even this one query. If the answer is determined at birth by persistent
private bits, the cost is already present at birth.

### Proof of injectivity for every geometry

Order the candidate edges canonically from 1 to E and set

    g_i = exp(2^−i).

This profile needs no table of unknown parameters. Take any two assignments
differing inside C and form their difference vector v. The numerator

    F(g) = e_oᵀ adj(I+L_g) v

is an integer polynomial with degree at most one in each variable. Each
edge modifies the matrix by a rank-one outer product. Any determinant
minor taking two columns from that update vanishes. The polynomial is
nonzero. Keep only a shortest path from o to the nearest nonzero difference,
setting other conductances to zero in the polynomial test. All interior
differences vanish by minimality. The inverse entry to the endpoint is
strictly positive by the nonnegative walk expansion, so the path value
is nonzero. This argument also handles a difference at o.

Put t = exp(2^−E). Distinct square-free monomials become distinct integer
powers of t by uniqueness of finite binary expansions. A nonzero integer
polynomial cannot vanish at t since t raised to 2^E is the transcendental
number e. The denominator is positive. This proves injectivity even for
a completely specified medium. Symbolic evaluation may keep t or each
indexed edge in expression form. There is no claim of numerical conditioning
for this particular profile.

### A distributional lower bound even when geometry stays hidden

Above p_c put b = θ(p)²/2 as in WASH. The event G that the inlet
component has at least bm sites has probability at least b. Conditional
on **any** geometry in G, a set of K possible voltages receives probability
at most K·2^(−bm). The same bound holds conditional on G by averaging.
The observer does not need to know the graph. If a simulator has s private
bits determining its answer, TV ≥ b(1−2^(s−bm)) for s ≤ bm. Consequently

    s ≥ bm + log₂(1−ε/b)              for ε < b.

A stronger averaging argument charges paid private randomness even when
the algorithm spends far less on the easy realizations. Write K = |C|
and T_b for the paid number of fair bits. The possible outputs after at most
l bits have size at most 2^l. Their complement has target probability
at least E[(1−2^(l−K))_+]. Summing the resulting tail bounds for
l = 0,…,m−1 gives

    E T_b ≥ E K − 1 − mε ≥ (θ²−ε)m − 1.

The bound includes any random preprocessing. With a variable-length fair-bit
source, all runs reading at most l bits at birth and query together have
at most 2^l outputs, even for adaptive requests for fresh bits. Thus the
probability of using more than l = floor(bm/2) bits is at least
b(1−2^(l−bm))−ε. The expected cost is linear. This is a bit lower bound,
or Ω(m/log m) words of logarithmic size. It does not require order invariance
or conservation, so it applies also when both are imposed.

Below p_c explore just C and its incident bonds, then generate its labels.
The exponential radius tail bounds every fixed moment of the explored
size uniformly in n, including the rare exterior connection. Store a
symbolic sparse solve, or form a polynomial-size arithmetic circuit by
Gaussian elimination with positive pivots. Edge identifiers need O(log m)
bits each. This is the cost of the single electrode, not a promise of
cheap exact enumeration of arbitrary cuts. A hard sublinear cap at
fixed error η on exploration and symbolic output follows by censoring
the same rare event as WASH. For a hard coin limit too, use η/2 on the
shell. Given a bound J on bond draws round p to ceil(log₂(2J/η)) bits.
This costs at most another η/2 on all adaptive exposures together.

### Finite precision existence

Even O(m) fractional bits suffice for **some** public profile. This second
statement charges access to a known medium separately. It does not give
a uniform short formula for that profile.

Draw candidate conductances independently and uniformly in [1,2]. For any nonzero
integer multiaffine polynomial F,

    E |F|^(−1/2) ≤ 4^E.

To see this, write F = A x + B using a variable in a nonconstant
monomial. The integral over a length-one interval is at most
4 |A|^(−1/2), uniformly in B. Iterate on nonzero A using Tonelli,
ending with a nonzero integer. Constants already satisfy the bound.
For all subgraphs and differences there are at most 2^E 3^m relevant
polynomials. Hence the probability that some nonzero one is smaller
than δ in magnitude is at most 8^E 3^m sqrt(δ). Taking
δ = (2·8^E 3^m)^−2 gives at least one profile avoiding all these events.
Since det(I+L_g) ≤ exp(tr L_g) ≤ exp(4E), the minimum within-geometry
voltage gap is at least Δ = δ exp(−4E). Every output bin of width
< Δ is injective on each component's assignments. We can even round
the public weights to mesh < Δ/(8E). Both inverses have nonnegative
entries and row sums one. The resolvent identity bounds each voltage
shift by twice E times the weight perturbation in maximum norm. The
new gap is at least Δ/2.

This argument may use a public O(m²)-bit table of parameters. The
uniform, exact-real result above avoids that advice. Neither argument
forces a short digital answer to carry m bits. A full resolved plane
has its own simpler area lower bound. On a fixed plane with A sites
the expected number contacted is ≥θ²A by the same association proof.
With probability ≥b at least bA marks are visible. The support argument
gives Ω(A) bits even for a single scan with known fair chemistry.

### Every precision on one medium

There is a sharper interpolation. Fix the supercritical p and bounded
degree bound D₀. There is one public profile per box such that, **at
every sufficiently large L-bit fractional precision**, any generator
within ε < θ²/2 needs Ω_p(min(m,L)) private bits in expectation.
The profile can be supplied as O(m²) dyadic advice bits. For this single
reading the upper order in random bits follows by sampling the known
output distribution on at most 2^L bins (a lookup table can be costly)
or by generating all O(m) bonds and marks. For fixed positive ε one may round
the output CDF to a grid with O(L+log(1/ε)) random bits. For the
alternative using all bonds, sampling Bernoulli(p) by binary comparison
costs bounded expected random bits per bond. This matching statement
charges randomness, not the time or memory of computing the probabilities.

**Proof.** For 1 ≤ q ≤ m fix a geometry, take a deterministic connected
prefix A of r = min(K,q) vertices containing the center, and hold all
labels outside A fixed. Use the first r vertices of a breadth-first
exploration, retaining every physical edge. Let I be the set of live
edges touching A, with |I| ≤ D₀q. Let M = Id + L_g and let M₀ be the
same matrix with just these edges removed. Then

    1 ≤ det M / det M₀ ≤ exp(4|I|)

since M₀ dominates the identity. The trace of
M₀^(−1/2)(M−M₀)M₀^(−1/2) is at most 4|I|. Use det(Id + A) ≤ exp(tr A)
for this positive update. For any nonzero difference v
supported on A, (det M/det M₀) e_oᵀ M^−1 v is multiaffine in I for
fixed external weights. It has **some** coefficient of magnitude at
least one. Keep only a shortest path inside A to a nearest difference,
setting all other edges in I to zero. The untouched exterior determinant
cancels. The nonzero specialized polynomial is an integer cofactor
on that isolated path.

We can integrate toward any chosen coefficient, including a constant.
In addition to the linear bound above,

    ∫₁² |ax+b|^(−1/2) dx ≤ 8 |b|^(−1/2).

For |a| ≤ |b|/4 use the reverse triangle inequality, otherwise use
the linear bound. Thus the negative half moment is at most 8^|I|.
With independent uniform public weights, conditional on the geometry
and external weights, the probability that any gap for the r variable
labels is below δ is at most

    3^q (8 exp(2))^(D₀q) sqrt(δ).

The fixed outside labels cancel from every difference. Choose an integer
C₀ large enough that δ_q = 2^(−C₀ q) makes this ≤ exp(−4q). Averaging
over the geometry and applying Markov bounds the chance over profiles
that the geometry failure probability exceeds exp(−2q) by exp(−2q).
Summing over all positive q gives less than one. A single profile works
for every q. Round the weights at mesh less than δ_m/(8E) to preserve
at least half of each good gap.

Take q = min(m, floor((L−2)/C₀)). Conditional on a good geometry and
the external labels, the reading still separates 2^r equiprobable
assignments after quantization. Sum the private-bit tail bound through
q−1 and discard bad geometries at cost at most q exp(−2q). Since
E min(K,q) ≥ q E K/m, the result is

    E T_b ≥ q(θ² − ε − exp(−2q)) − 1.

The public profile is fixed independently of the random bed. There is no
assumption that the geometry is revealed. At low fixed precision this
formula is compatible with cheap creation even on a connected giant.

### Exhaustive check and an attempted refutation

[loop_meter](examples/loop_meter.rs) computes exact Cramer numerators
for every one of the 4,096 interior edge masks of a 3×3 square with a
permanent boundary ring. The determinant computation uses signed row
subsets. The largest entry is at most 1,664 in units of 1/128, so even
9! times the ninth power fits signed 128 bits. Quantization uses repeated
doubling and clamps the right endpoint into the top bin. Labels outside
C are never counted. The [table](evidence/loop_meter.tsv) pools 1,966,592
component labelings per profile. With equal weights, 912 graphs have
collisions even at exact precision. A small rational heterogeneous profile
distinguishes **all** labelings within every graph, though two graphs
still have collisions at 24 fractional bits. At 8 bits all 3,840 graphs
connected to the ring have collisions, as required by cardinality.
This exhaustive result is specific to that finite profile and does not
numerically test transcendence.

## A known-rate binary reading with bounded influence

Consider two replicate washes on one bed with known fair reaction marks.
Let S be contacted solid count minus contacted trapped count. Compare
two replicates with H = S₁−S₂ and report the single bit Y = 1{H ≥ √(bm)}.
This calibrated deadband is part of the instrument. Here b can be any
fixed positive constant when running the subcritical comparison.
For the supercritical proof use the b above.

Allow unlimited common preparation G (including geometry), absolute
coordinates and nonlocal adaptive reads. Conditional on G the replicates
use the same rule on independent arrays of private random words.
Equivalently it suffices that the two signed counts have the same
conditional mean and the remaining words are independent. Count distinct
private reads N across all subsequent preprocessing and this first
response. The electrode must be correct for the *generated* marks on
every seed. Suppose resampling any one private word changes H by at
most h. This last restriction is substantial. Direct independent contact
labels give h = 2, while a single global quantile can change an entire bed.

**Claim.** For p above threshold and ε < b/24,

    E N ≥ 4 b m (b/24 − ε) / h².

Given k ≥ bm activated sites, the true H is a sum of 2k fair signs with
second moment 2k and fourth moment at most 3(2k)². Paley–Zygmund on H²
at half its mean followed by symmetry gives Pr(Y=1) ≥ 1/24 conditionally.
The generator must have success probability α ≥ b/24−ε. Reveal G then
the private words in the algorithm's actual first-touch order. The
martingale of conditional means of generated H starts at zero, with each
fresh increment having conditional variance at most h²/4. This follows
by holding the other independent words fixed and using the range bound.
After stopping, E M_N² ≤ h² E N/4 by orthogonality (or truncation and
bounded convergence). Since Y is measurable then,

    √(bm) α ≤ E[Y H] = E[Y M_N] ≤ sqrt(α E M_N²).

This proves the claim. Without a uniform edit limit the same proof gives
E sum_{i touched} (H − H^{(i)})² ≥ 2bm α, where each comparison resamples
just word i independently. Indeed the variance of a conditional mean is
half the expected squared difference between independent replacements,
bounded by the corresponding second moment of the difference in H by
Jensen. First-touch selection is made before that word is known.

**Matching private-read tradeoff.** For h ≥ 2 and fixed positive ε, given the
component size k for free, O_ε(1+k/h²) private reads per electrode suffice.
Here we count probes, not arithmetic for computing binomial quantiles.
Direct contact labels suffice for bounded h. Otherwise use l independent
fair bits in separate words for W ∼ Bin(l,1/2) and one independent uniform jitter V.
With F_l the CDF, the randomized rank

    U = F_l(W−1) + V Pr(W)

is uniform by partition into the atoms' intervals. Invert the Bin(k,1/2)
CDF at U, convert the count to a signed count and clip to the central
parity interval of radius C_ε√k (rounded out). Hoeffding bounds clipping
probability by ε/4 for a suitable C_ε. Replacing V by a dyadic uniform of
at least 4(k+1)/ε levels in one O(log((k+1)/ε))-bit word adds ≤ ε/4 TV
to the **inverted count** by counting boundaries conditional on W. An independent uniform ordering of the sites assigns exactly that
many solid labels. The ordering need not be accessed to give the electrode
answer. Its words have zero influence on H. Two replicas cost at most ε
in joint marking TV.

Changing one bit or the jitter shifts U by at most twice the maximum
l-binomial atom, O(1/√l). Every central k-binomial atom in the clipped
band has mass at least c_ε/√k by the central binomial coefficient estimate
and multiplying successive ratios (each step at distance j costs
O((j+1)/k) in log mass for j ≤ C_ε√k, with finitely many small k handled
separately). Thus the signed change is at most 2+C′_ε√(k/l).
For h ≥ 4 take l = ceil(4(C′_ε)² k/h²), reverting to direct bits if
l ≥ k. The uniform ordering is only a latent assignment for this
read-cost statement. It gives no cheap arbitrary-site decoder by itself.
Below p_c direct growth and two labels per activated site have bounded
expected work. At fixed bounded h above p_c the order is linear. A
rate-known global sampler is allowed to escape through large influence.

Unrestricted one-bit answers with a known law do not admit a general
linear private-seed lower bound just from long correlations. Even for
many queries, if the number of addresses and answer alphabet are polynomial
in m and B is fixed, a nonuniform table can approximate all depth-B
transcripts with O_{B,ε}(log m) seed bits. Sample polynomially many
complete worlds. There are only polynomially many fixed paths of
length B. Hoeffding and a union bound approximate their probabilities
to ε divided by the maximum leaf count. A deterministic policy selects
a subset of those paths, randomized policies are mixtures. The stored
worlds can be ruinously expensive. This explains why precision, access,
preprocessing and physical validity have been named in the lower bounds.
