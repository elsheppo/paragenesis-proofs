# A short measurement whose cost tracks diffusion length

A calibrated inlet sees the average of random local reactions after
one implicit diffusion step. If fresh contacts are the only way to learn
the reaction probability, the worst-case expected contact count in three
dimensions scales cubically with diffusion length up to the volume of
the sample. This holds for a fixed read budget and fixed positive TV
tolerance at most 0.1. This gives a crossover
for the same law and the same one-bit measurement on both sides.
It does not rely on a connectivity switch or an exact analog answer.

The [source audit](PRIOR_ART.md#finite-screening-length-and-a-hard-decision)
covers graph filtering, periodic approximations and anti-concentration.
The unknown-rate access assumption is essential in both versions below.

## Physical experiment and access

Take a periodic square or cube of side n ≥ 4, m = n^d sites, d in {2,3}.
Take n and the screening length ℓ to be powers of two, 1 ≤ ℓ ≤ n.
Write L for the unweighted graph Laplacian. A fresh contact converts one
unit of precursor at site i into either solid X_i = 1 or trapped matter
X_i = 0. The X_i are iid Bernoulli(p). The system knows the entire
law except p in [0,1], which is available through **fresh independent contacts**.
No hidden labeled input or presampled bed exists.

The pressure signal from these marks follows one passive backward Euler
step on the very same cyclic grid, with diffusivity times time step ℓ².
Write K_n for the origin row of (Id + ℓ² L)^−1. It is nonnegative and sums
to one by the killed-walk expansion. The readout is a one-bit latch

    S = ℓ^d,      b = 2^floor(log₂(S)/2),
    Y = 1{ K_n X + U ≥ 1/2 },      U uniform on [−1/(8b),1/(8b)].

This noise scale is chosen to resolve the fluctuation scale of the
measurement. It is a physical restriction. An instrument with fixed
noise as ℓ grows can hide the transition. The signal is nonconsuming.
The latch releases a finite stock of m additional units as a uniform
irreversible coat if high and otherwise keeps the stock. Each site's
record at the end is (solid, trapped, reserve share) =
(X_i+Y, 1−X_i, 1−Y). Local accounts sum to two, even outside the
statistical guarantee. The outlet bit and up to B adaptively chosen
site records are visible. The hidden real pressure, dithers and generator
diagnostics are excluded. The inlet is a separate, simpler benchmark
for the price of the global decision in a loopy network.

**Theorem.** For fixed B and 0 < ε ≤ 1/10 the minimax expected number of
fresh contacts to create this transcript within TV ε is

    Θ_{d,B,ε}(S) = Θ_{d,B,ε}(min(m,ℓ^d)).

The mathematical result also allows ℓ ≥ n with S = m and the same saturated instrument.
The upper construction has O_{d,B,ε}(S log(2S)) real arithmetic by FFT,
O_{d,B,ε}(S) spatial storage plus a small private seed, and O(B) field
operations per requested label. The lower holds for the latch alone,
even with unbounded arithmetic, internal randomness and absolute
addresses. At fixed length the contact cost is bounded independently of volume.
The word model includes enough bits to address the entire sample.
At length comparable to side it is linear in volume. If p is supplied
numerically, the contact lower bound disappears. The fast construction
uses an approximate pressure response. It maintains exact mineral budgets
and order, with no claim of exact original pressure on every seed.

## Why the scale is a volume

For centered Fourier indices k on a side-n torus,

    ||K_n||₂² = n^(−d) sum_k (1 + 4ℓ² sum_j sin²(π k_j/n))^(−2).

For 1 ≤ ℓ ≤ n let A = n/ℓ. The modes with max norm ≤ A contribute
at most (3A)^d before dividing by m. At positive integer radius r there
are at most 26 r^(d−1) modes. Use sin(π|k_j|/n) ≥ 2|k_j|/n.
For r > A bound the summand by A⁴/(256 r⁴). The remaining sum is at most
(26/256) A⁴ sum_{r>A} r^(d−5) ≤ (26/256) A^d for integer A, by integration.
Thus ||K_n||₂² ≤ 28/S. The cube of modes of max norm at most
floor(A/(4π√d)) has at least a constant times A^d members each with
a summand bounded below. This gives the reverse order. For ℓ ≥ n keep
the zero mode and use monotonicity for the upper bound. The effective
number of statistically averaged marks 1/||K_n||₂² is comparable to S.
The summable shell tail uses d < 4.

## Lower bound with one bit

Suppose S ≥ 1,024. Take rates p± = 1/2 ± 8/√S. The pressure mean is
p± and variance is at most 7/S. The noise magnitude is at most 1/(4√S).
By Chebyshev each wrong-side probability is ≤ 7/(8−1/4)² < 1/8.
The two latch laws differ by at least 3/4. Any simulator with error
ε on both rates separates them by at least 3/4−2ε. By the stopped KL
argument in [WASH](WASH.md), one draw costs at most 16·8²/S nats, so

    E_+[contacts] ≥ 2(3/4−2ε)² S / (16·8²).

For smaller S compare p = 0 and 1. The two true bits are deterministic
opposites. The probability of any contact must be at least 1−2ε by a
common-randomness coupling, sufficient on this bounded range.
No sensor output tape can avoid the lower bound by reordering contacts.
If the chamber is allowed to defer its grant, count birth plus the
first latch-dependent answer.

## A positive small-torus approximation

Compute the actual positive Green row K_a on a smaller periodic box of
side a ≥ max(4,ℓ), a power of two at most n. Embed it in the central
cube of the full torus, zero elsewhere, calling this probability row H.
This is a surrogate for **one passive reading**. The physical network
still contains all bonds. The local computation does not invent a
separate physical wrapping flow to report to an adjacent observer.

If a = n there is no approximation. Otherwise write J = a/2 and

    t = acosh(1 + 1/(2dℓ²)),
    R_J(x) = T_J(1 − x/(2d)) / T_J(1 + 1/(2dℓ²)),
    P(x) = (1 − R_J(x)) / (1 + ℓ²x).

T_J is the Chebyshev polynomial. The numerator vanishes at −1/ℓ²,
so P has degree J−1. On [0,4d] we have |R_J| ≤ 1/cosh(Jt).
The origin rows of P(L) on both tori **agree exactly after embedding**.
A polynomial of degree J−1 uses at most J−1 nearest-neighbor moves,
insufficient to hit either wrap identification in centered coordinates.
For each torus, the difference of its inverse and this polynomial is
the product of the inverse with R_J(L). Its origin-row norm is at most
the inverse row norm divided by cosh(Jt), by symmetry and the spectral
interval. Therefore

    √S ||K_n − H||₂ ≤ 2√28 / cosh(Jt).

The signed polynomial is only a proof device. Both endpoint kernels
are positive and have identical total mass. For every p their pressure
difference has mean zero. With common labels,

    E |(K_n − H) X| ≤ ||K_n − H||₂ / 2.

Using the same independent dither, the binary disagreement probability
is at most 4b times that mean, hence at most 4√28/cosh(Jt). Comparing
raw worst-case potential errors to the small dither would have lost a
factor √S. Mean cancellation removes it. Take the first power of two
satisfying the desired bound or n if reached sooner. As t is comparable
to 1/ℓ, this costs O_d(min(m,S log^d(2/ε))) contacts and local storage.

## Adaptive marks and implementation

Record the exact a^d fresh contact labels in the centered box. If exterior
labels may be requested, use r additional independent contacts to estimate
p by their mean p̂. For each unseen exterior address assign Bernoulli(p̂)
from one private B-wise field as in [LOOPS](LOOPS.md). Repeated labels
are immutable. First compare the full and small latch on the **same**
true marks. With the small latch in place, its entire computation is
independent of all exterior labels. Couple the exterior reads by common
uniforms on first logical use. The additional error for any adaptive
policy is at most B E|p̂−p| ≤ B/(2√r). No conditioning on a successful
latch coupling is used. Take r a power of two at least (B/ε)² and split
the remaining budget across the latch and numerical errors as necessary.
No extra contacts are required when a = n. Private polynomial coefficients
require O(B) words. Data-dependent preprocessing and random bits are
included in the construction.

The [Rust implementation](src/loops/length.rs) uses a separable inverse
FFT to propose the row. Round to a nonnegative vector W of integers
summing to Q = 2^60 and check the residual using signed 128-bit integers

    D = ||(Id+ℓ²L)W − Q e₀||₁.

The exact inverse has induced one-norm one. Thus D/Q bounds the one-norm
error of the actual normalized coefficients, independently of details of
the Fourier transform. All mass in W is nonnegative, so D and intermediate
absolute sums are bounded by (2 + 4dℓ²)Q. The implementation checks the
corrected origin for positivity. In the arithmetic bound assume enough
precision to pass these checks. The Rust constructor measures this error. It does not enforce
a target tolerance. Callers must check the displayed bound. The asymptotic
algorithm allows the coefficient denominator, arithmetic widths, dither
resolution and polynomial field to grow as needed. For instance on M = a^d
sites, flooring exact probabilities at denominator Q and moving the leftover
to the origin costs at most 2M/Q in one-norm and gives
D/Q ≤ 2(1+4dℓ²)M/Q. Logarithmic bit widths therefore suffice. Use the binary
extension-field argument in LOOPS for labels beyond the machine prime. The discrete uniform threshold adds ≤2^−48
to the latch error. For the actual finite tape a sufficient bound, before
capping at one, is

    1{a<n} (4√28/cosh(Jt) + B/(2√r))
      + 4√S D/Q + 2^−48 + 4.34·10^(−19)(3(B+1) + B+1).

There are three coefficients per tape column position and at most B+1
low-bit results actually used. As elsewhere the theorem uses independent
bytes and contacts. Quantized FFT weights can differ across hardware.
For bit-identical replay on another math library retain W itself with
the seed and contacted labels. The Rust assay expects d = 2 or 3,
power-of-two n from 4 to 2^20, m ≤ 2^44, dyadic length 1 through n,
power-of-two r ≤ 2^48, and 1 ≤ B ≤ 2^24.

The field implementation reports a conservative numerical allowance.
A refinement follows from writing the numerical error as a combination
of translates of K_a with absolute coefficients summing to D/Q. Hence
its two-norm is at most min(1,√(28/S))D/Q. Since both rows sum to one,
the centered-label argument replaces 4√S D/Q by
2 min(√S,√28)D/Q in the mathematical bound.

## The same contact order with a hard comparator

Set U identically zero, including on exact ties. Use the same convention
Y = 1 at equality. **The order Θ_{d,B,ε}(S) survives removal of the sensor
noise.** This strengthening concerns the linear, homogeneous inlet with iid
reaction marks. It does not remove the independent face rounding assumption
of the nonlinear [moving solver](IMPLICIT.md).

The two-rate lower proof works with zero noise. For the upper bound fix
ε. Outside the range α ≤ p ≤ 1−α with α = ε/32, either both pressures
are below threshold except with probability at most 4α, or the analogous
statement applies to the complementary marks. This is Markov's inequality
using nonnegative unit-mass kernels. Work on the remaining p range.

**Concentration lemma.** If K_n has M coordinates of weight at least w,
the probability its random evaluation lies in an interval of length u
is at most

    (1 + floor(u/w)) C_α / √M.

Condition on all other marks. Generate the M Bernoulli marks by a
uniform permutation and a separate binomial count. Each additional
success in that order increases the sum by at least w. The interval
can contain only the indicated number of counts. The largest binomial
atom is at most C_α/√M by the mode formula and Stirling bounds. For example one can bound the largest atom directly by Fourier inversion
of the binomial probability generating function. Its modulus at angle t
is (1−4p(1−p) sin²(t/2))^(M/2). On [−π,π] use sin(|t|/2) ≥ |t|/π
and integrate the Gaussian upper bound. This gives the claimed
constant times M^(−1/2). The resulting concentration lemma uses the
positive-coefficient chain argument behind Littlewood–Offord bounds.

**Many substantial coefficients.** Realize K_n by a simple walk killed
after a geometric number of moves with mean 2dℓ². On the covering
lattice its expected squared displacement is 2dℓ². A centered cube of
radius 4ℓ therefore contains at least half the probability after
projection and has at most C_d S cells, for instance C_d = 9^d.
At most 1/4 of the mass in this cube comes from weights smaller than
1/(4 C_d S). Cauchy–Schwarz and the bound 28/S force at least
S/448 weights of size at least 1/(4 C_d S). For ℓ ≥ n simply take the
whole box.

Use a threshold margin η/√S with a small constant η. The concentration
lemma bounds the probability of falling in that margin by
C′_{α,d}(η + 1/√S). First choose η small and then a constant S₀ large
so this costs ≤ ε/4 when S ≥ S₀. A discrepancy outside the margin
requires a change larger than η/√S. The difference has mean zero and
variance ≤ ||K_n−H||₂²/4. Chebyshev thus bounds its probability by
28/(η² cosh²(Jt)). Enlarge the window by a constant depending on ε
and d to make this ≤ ε/4. The number of contacts stays O_{d,ε}(S).

**Small S and arbitrarily large samples.** Choose an integer M depending
on α and ε so that C_α/√M ≤ ε/4. If m < M or ℓ ≥ n with S < S₀, use
the exact bounded-size rational solve. Otherwise there are M distinct
vertices within distance M−1 of the origin. A prescribed shortest walk
to each followed by a stop has probability at least

    w₀ = (1+2d)^(−M) / (1+2d S₀^(2/d)).

Indeed each specific step has probability ℓ²/(1+2dℓ²), and the terminal
stop has probability 1/(1+2dℓ²). An interval of length w₀/2 about
the threshold can contain at most one count along a chain. The same
variance estimate makes a mismatch beyond that interval as rare as
desired with a constant window depending only on d and ε.
For both cases reserve extra slack by decreasing the approximation
budgets, and use a numerical residual smaller than half the selected
margin. If the window reaches the full bounded small sample use exact
rational arithmetic for ties. Charge adaptive exterior probes as before.
For example, with D/Q ≤ η/(2√S) the large-S variance allowance becomes
112/(η² cosh²(Jt)). With D/Q ≤ w₀/8 the small-S allowance is at most
1792/(S w₀² cosh²(Jt)). These are zero for identical exact kernels
when the numerical error fits inside the stated margin. This proves
the claim. These small-S constants are existence bounds
and can be extremely large. The deterministic theorem gives no useful
machine guarantee purely from the noisy sensor's numeric TV column.

**An exact check on ties.** For the implemented power-of-two tori and
integer ℓ, the full mathematical pressure cannot equal 1/2 on any binary
bed. Reduce the Laplacian modulo two. With T_j the coordinate shifts,
L = sum_j (T_j + T_j^−1) over the binary field. The translations commute.
Repeated squaring gives L^n = sum_j (T_j^n + T_j^(−n)) = 0. Thus
Id + ℓ²L is invertible modulo two and has odd integer determinant.
Every rational pressure has odd reduced denominator. The finite mesh
can still introduce artificial ties. Odd denominators alone give no
uniform margin as n grows, which is why concentration matters.

## Falsification

The [sweep](evidence/loop_length.tsv) compares smaller periodic boxes
with the full numerical row and a control that cuts off the same
exterior region without replacing its missing mass. The smaller box
preserves the mean. At n = 32, d = 3 and ℓ = 2, an inlet of side 16
changed 8 of 1,024 readings at p = 1/2. Dropping the exterior changed
181. At side 4 even the positive surrogate changed 173, so positivity
alone does not guarantee a good reading. The analytic bound is often
vacuous for these small ratios. A window equal to the full sample is
an identity control.

The low and high vote columns use the same random labels at rates
1/2 ± 1/(4√S), rounded to 48 bits. This diagnoses the fluctuation
scale. The theorem uses a different, conservative separation. The
effective-size column is in thousandths of one contact. The scaled norm
and capped truncation probability are in parts per million and the
combined numerical allowances in parts per billion. The numerical
test compares the **unclipped** norm estimate, since a clipped
probability cannot bound a norm in reverse. The first failed comparison
is retained in [row 203](climb.tsv). A [separate test](tests/loops.rs)
replays eight interior, exterior and wrap-around marks in a 2^42-site domain
using 64³ actual interior contacts and 2^20 calibration contacts. The test
also checks all 64³ embedding identities. All experiments use deterministic
streams as reproducible challenges. They do not prove the iid hypothesis.

The [hard-threshold challenge](evidence/loop_hard.tsv) uses a distinct set
of 2,048 stress inputs per row. Settings share streams. It takes the center
of the noise interval, exactly zero, in the integer comparison. Any
distance from the threshold at most D/Q is ambiguous. Across 65,536
paired row-trials including full-size controls there were zero such
intervals for the central comparisons, discarded-exterior controls or
shifted-rate probes. At n = 32, d = 3, ℓ = 2 and a = 16 the hard vote
changed 15 times for the smaller torus and 484 times for the discarded
exterior. This certifies which comparisons crossed on those draws. It
does not turn the much larger asymptotic constants into a small
worst-case guarantee for this choice of window.
