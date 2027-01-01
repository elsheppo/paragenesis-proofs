# When a single inlet stops being local

Consider a reflecting square or cubic sample of side n with m = n^d pores.
Each nearest-neighbor throat independently has a fast capillary channel with
probability p. Narrow throats still pass solute in the slower pulse experiment.
Before deposition an outside pressure manifold connects the boundary sites.
A center pressure signal activates exactly its connected component C including
any paths through the manifold. No mineral moves in this pressure test.
Each activated site converts one local precursor to solid with probability u
and otherwise traps it. This is the only u-dependent input. Uncontacted sites
keep the precursor. The electrode reports whether **strictly more than half**
of the contacted sites precipitated. This one bit controls a subsequent grant.

The electrode itself is visible. A later grant may hide its value.
The electrode is a model assumption. Equivalently each active site contributes
one of two equal opposite signals to an ideal collector. Geometry generation,
testing connectivity and converting the precursor are distinct operations.

A [stronger version](JOINED.md) hides this electrode and uses the
same permanent disorder for both connectivity and implicit diffusion.
There, one local transfer is enough to recover a linear lower bound.

## Contact transition

The engine knows p. It may use unlimited independent private randomness,
preprocessing independent of u, any absolute addresses and arbitrary jumps.
It learns the reagent only by drawing fresh independent Bernoulli(u) contacts.
One algorithm must work uniformly in u. No realized microscopic sample is input.
Even an algorithm only required to produce the electrode at birth has the
following dichotomy for fixed p away from the infinite lattice threshold.

* Below p_c, mean contacts and mean sites explored are bounded independently of n.
  For a hard work cap stop before expanding a vertex at max-norm radius R
  and turn off the **entire** wash on overflow, without drawing any contacts.
  Choose R smaller than the distance to the boundary or solve the whole small
  sample. For fixed p, R = O_p(log(1/η)) suffices for total variation η.
  During a full wash the shell convention is R = n.
* Above p_c let θ be the probability of belonging to an infinite open cluster
  on the infinite lattice and b = θ²/2. For sufficiently large n and fixed
  ε < b/4 the minimax expected number of fresh contacts is Θ_p(m).
  This holds with a single one-bit read, even without a replay requirement.
  Deferring the electrode moves this cost to birth plus the first read.

**Upper proof.** Couple to infinite bond percolation until the first outer hit.
Use exponential radius decay below threshold and finite susceptibility from
[Duminil-Copin and Tassion](https://arxiv.org/abs/1502.03050).
Even charging m on every outer hit adds at most m C exp(−c floor((n−1)/2)).
The shell search costs O_d((2R+1)^d) site and directed-edge probes, plus
dictionary costs. For (2d−1)p < 1 an explicit tail valid for 1 ≤ R ≤ floor((n−1)/2) is
2dp ((2d−1)p)^(R−1) by counting simple paths. For a larger capped radius ≤ floor(n/2)
use the nearer boundary distance in place of R. Wiring can otherwise
bridge the last step without paying for another capillary bond. For other subcritical p the
existence result alone gives no numerical choice of R. A full exploration
always costs O_d(m) probes and at most m contacts.

**Lower proof.** Extend the interior edges to independent bonds on the infinite
lattice. Each site including the center reaches the box boundary with probability
at least θ. The two increasing reach events occur jointly with probability
at least θ² by positive association (induct on independent bits, conditioning
on the last bit and using nonnegative covariance of two increasing functions
of that bit). The manifold then joins them. Hence E|C| ≥ θ²m and
Pr(|C| ≥ bm) ≥ b. No finite-torus giant-component approximation is needed.

Put u± = 1/2 ± a/√m with a = sqrt(log(4)/(2b)). At k ≥ bm contacts, Hoeffding's
bound gives at most 1/4 wrong votes under either sign. For smaller components
the vote probability still increases with u. The two exact bit laws are at
least b/2 apart. The two generated bit laws must be at least b/2 − 2ε apart.
For m ≥ 16a² one draw has KL at most 16a²/m in nats. The stopped likelihood
ratio is a product over precisely the contact draws requested. Taking expected
log, first for bounded stops and then by summable bounded increments if the
mean is finite, gives KL at most 16a² E_+[N]/m. Data processing and Pinsker give

    E_+[N] ≥ m (b/2 − 2ε)² / (8a²).

This is a phase transition in **sample access**, with matching linear upper
bound. The identity of p_c comes from percolation. No exponent at equality
is asserted. Supplying u numerically invalidates this lower proof. At p=1
with known u one can even sample the vote from a binomial count and split
the successful labels on demand. Cycles alone impose no universal volume tax.

## Challenge

[The paired experiment](evidence/loop_wash.tsv) uses a full union-find on every
lattice bond with an exterior vertex. It checks the capped breadth-first search
against the full component's radius-threshold event on every draw and its size on every
uncensored draw. The two votes use common uniform marks at 1/2 ± 1/√m rounded
inward to 32 bits. This finite-size diagnostic uses a = 1, independently of
the conservative proof constant. The last column counts exactly the differing
votes under that monotone coupling. Each row uses 1,024 worlds, with common
streams across settings, hence rows are not independent.

At 32³ the mean size rises from 1.53 at p = 1/16 to 31,741.02 at p = 1/2.
The two nearby reagent laws changed 14 and 964 votes respectively.
The dense run measures actual connectivity and sensitivity, not an estimate
of the least possible computational work.
