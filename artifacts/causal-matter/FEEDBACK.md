# When a fresh reservoir really costs linear work

The engine can generate all the randomness in a rock. It still needs a way to obtain the **law** of the incoming fluid. Here is a sharp separation between two ways to give it that law, even for one well-mixed charge followed by [spatial transport](CREATOR.md). No existing rock, fixed hidden realization, geometry search or worst-case certification appears in the proof.

## A physical regime with a measurable transition

A contact is a fresh independent sample of one of two equal-mass catalytic states with probability p of the first, $1/8\le p\le7/8$. The apparatus can request contacts. It has no rate readout, saved calibration, p-dependent advice or free preprocessing. All other random bits are free for the contact bound. One call costs at least one step. A full birth would make m contacts, one per site, producing marks X with count K. The two states have the same conserved mass and the catalysts remain in place. The mobile mineral budget is separately $3m$.

Use the preparation rule
$$
 f(u)=3u^2-2u^3,\qquad q_K=\tfrac12+\lambda[f^{\circ t}(K/m)-\tfrac12].
$$
The cubic is the probability of at least two successes in three independent trials. We take t turnovers of this **deterministic well-mixed response**, then dilute its signal. This is a specified constitutive rule, with no finite-population resampling between turnovers. Hydrate each site independently with one extra mobile packet with probability $q_K$, drawn from A. Run the full competing, merging and closing dynamics from this initial state. Chemical selection is irreversible. Rewinding shows the original receipt. The initial mobile inventory reveals the number W of extra packets.

An observer may read at most B distinct individual marks and any of the supported mineral payloads. The proof of the contact upper bound even gives the observer the entire wet array and all later matter, for free. No instrument reports the aggregate count K of the equal-mass states, the rate or an intermediate response value. All later physics depends on X only via hydration, using independent downstream randomness. These assumptions specify a testable boundary.

**Theorem.** Let $m\ge4096$, $1\le B\le m$, $1/\sqrt m\le\lambda\le1$, $t\ge0$ integral and $0<\varepsilon\le0.10$ fixed. Define
$$
 G=(3/2)^t,\qquad A=\lambda\sqrt m\,G .
$$
The minimum worst-case expected number of fresh contacts to attain adaptive transcript TV at most $\varepsilon$, over all p, is
$$
 \boxed{\Theta_\varepsilon\!\left(\min\{m,\ B+m\lambda^2(9/4)^t\}\right).}
$$
The lower bound includes preprocessing, birth and all responses up to the distinguishing read. It holds for arbitrary randomized algorithms, even if exempted from conservation and order constraints. The upper bound satisfies both constraints. Conditioning on the same world seed includes the outcome of any stochastic law calls retained at birth. A new sample from an apparatus would constitute a new seed.

For fixed B and $\lambda=1/\sqrt m$, the cost grows like $(9/4)^t$ until saturation. At $t=c\log_{3/2}m$ it is of order $m^{\min(2c,1)}$ up to integer rounding. One extra turnover increases the unsaturated information scale by a factor 2.25. At unit coupling even zero turnovers suffice for linear cost. A numerical p as input eliminates **all** contact calls and the same aggregate generator works even at saturation.

### Upper bound

First work with ideal random choices. For the purpose of comparing distributions, expose the marks in the order of first inspection. Conditional on their count and the whole wet array, they are a uniform permutation. Adaptivity cannot change the joint law of the next unused labels. Thus the transcript is a postprocessing of the first B labels, the wet array and independent coins, even when labels are chosen from a search through the observed geology. This is a comparison of probability laws. In the implemented world each mark has a permanent address.

For rates p and p' in the allowed interval, the first B labels cost at most $3\sqrt B|p-p'|$ TV. Indeed binary relative entropy is bounded by $(p-p')^2/(p'(1-p'))$, products add and Pinsker gives the claim. Now fix identical first B labels and couple the remaining counts by common uniforms. Their expected absolute difference is $(m-B)|p-p'|$. The response has Lipschitz constant $\lambda G/m$ in the count. For $\lambda\le1/2$ both wet probabilities are in $[1/4,3/4]$. The same product bound costs at most $2\sqrt m|q-q'|$ for the **entire** wet array. Integrating gives
$$
 d_{\rm TV}(\text{transcripts at }p,p')\le(3\sqrt B+2A)|p-p'|.
$$
Everything after the wet array uses the same conditional kernel. Even discontinuous later closures cannot increase this TV bound.

Take $n=\lceil (3\sqrt B+2A)^2/(4\varepsilon^2)\rceil$. When $n<m$ necessarily $\lambda\le1/2$. Estimate p by the clipped mean of n fresh contacts. Its expected absolute error is at most $1/(2\sqrt n)$. Independently generate a **new** population count with the estimated law. Draw the wet count conditionally and place the catalytic labels via their own conditional urn tree. Convexity gives the bound. If $n\ge m$ take the actual count of m fresh contacts, discard their order and assign uniformly. This is exact in ideal arithmetic.

### Lower bound from one wet reading

Write $a=\lambda\sqrt m$, $h=\min\{\sqrt m/32,A\}\ge1$. Compare $p_\pm=1/2\pm1/(4h)$. Except with one-sided probability at most $\exp[-2m(.05/h)^2]\le e^{-5.12}$ in each law, the contact fraction is displaced in its respective direction by at least $.20/h$.

For displacement z from half, the map is $z\mapsto1.5z(1-4z^2/3)$. Start at $.20/(aG)$, which is no larger than $.20/h$. Monotonicity and the bound $z_j\le1.5^jz_0$ give
$$
 \prod_{j<t}(1-4z_j^2/3)
 \ge 1-\tfrac43(.20/a)^2/(1.5^2-1)>.957 .
$$
Consequently the conditional wet probability lies beyond $1/2\pm .19/\sqrt m$ in the corresponding direction.

Use random-tie majority of W. For even m this has the same success probability as dropping a uniformly chosen bit and taking odd majority. For the largest odd $d=2r+1\le m$ the derivative of the majority probability at u is
$d\binom{2r}{r}[u(1-u)]^r$, by telescoping the differentiated binomial tail. The inequality $\binom{2r}{r}\ge4^r/(2\sqrt r)$ follows by induction from $r=1$. On the interval between the two thresholds this bounds the derivative below by $\sqrt{m/2}(1-2\cdot.19^2)$. Integration gives separation at least $.38(1-2\cdot.19^2)/\sqrt2>.249$. Paying both failure probabilities leaves **more than .237**. A simulated reading must still differ by at least $.237-2\varepsilon$ between the two laws.

Each observed fresh contact contributes at most $2/(3h^2)$ relative entropy since
$D(p_+\Vert p_-)=x\log((1+x)/(1-x))\le 2x^2/(1-x^2)$ for $x=1/(2h)$. Conditional on all past observations a new contact is independent, and all other algorithm randomness has identical conditional law. Apply the chain rule to the internal probe history and algorithm coins, then project to the visible answer. The chain rule up to a truncated stopping time, then passage to the limit, bounds total divergence by $2\mathbb E_+N/(3h^2)$. Equivalently truncate at a finite cap, use a fixed value on nontermination and let the tail probability go to zero. Pinsker yields
$$
 \mathbb E_+N\ge 3(.237-2\varepsilon)^2 h^2,\qquad
 h\ge\min(\sqrt m,A)/32 .
$$
Separately, reading B distinct marks allows a majority test at $p_\pm=1/2\pm.19/\sqrt B$. The same derivative bound gives more than .249 separation for $B\ge3$. For $B=1,2$ direct comparison gives at least $.38/\sqrt2$. Per-contact divergence is at most $2/(3B)$. Taking the larger worst case proves the result, since $\max(B,\min(m,A^2))$ is within a factor two of $\min(m,B+A^2)$.

### Two ways the price jumps

* Reveal K, or any exact injective readout of it, and the majority proof on m marks gives linear complexity at fixed small error. Exact response values in the ideal model are injective for every positive dilution factor and finite t. A record of conserved mineral mass reveals W. The separate catalytic states must have equal mass.
* Require **zero statistical error and a hard contact cap**. For any $\lambda>0$ and finite t, the exact ideal probabilities of all possible W require cap at least m. Conditional on $K=k$ they are the degree-m Bernstein basis evaluated at $q_k$. Those $m+1$ arguments are distinct. Polynomial interpolation makes the matrix invertible, so a linear combination of W probabilities equals $\Pr(K=m)=p^m$. A procedure capped at n calls has probabilities polynomial of degree at most n by padding with unused contacts. Equality on the interval forces $n\ge m$. This argument concerns a hard cap. It does not give the same expected-time lower bound. It uses the ideal response, since a rounded implementation can collapse distinct arguments.

## General access principle

For any family of physical world laws indexed by this fresh contact parameter, define
$\omega_B(\delta)=\sup_{|p-p'|\le\delta,\pi} d_{\rm TV}(P_p^\pi,P_{p'}^\pi)$
with the **same policy** in each comparison. If a known-rate generator has uniform error $\eta$, a clipped estimate from n contacts followed by that generator has error at most
$$
 \eta+\omega_B(\delta)+2e^{-2n\delta^2}.
$$
This follows by conditioning on the estimate and using Hoeffding. Conversely any simulator with error $\varepsilon$ requires worst-case expected contacts at least
$$
 \frac{7}{32}\frac{(\omega_B(\delta)-2\varepsilon)_+^2}{\delta^2}
$$
for every positive $\delta$, by the stopped divergence argument and $p'(1-p')\ge7/64$. These bounds identify what to measure even for models without a differentiable gain. They concern law acquisition. The work of implementing the known-rate kernel must be added.

There is also an exact characterization in the finite-world, hard-cap model with arbitrary computation and internal randomization. Specify a single common prefix of at most n fresh p-dependent contacts, shared by **all possible query orders**. Every other source of randomness is p-independent. The implemented creator pays for the contacts at birth. Under this condition a cap n is sufficient and necessary precisely when there are p-independent distributions $Q_0,\ldots,Q_n$ on **one common set of valid complete worlds** whose Bernstein mixture
$\sum_j\binom nj p^j(1-p)^{n-j}Q_j$ is within the required transcript tolerance uniformly. For necessity pad to n and condition on the contact sum. Given the sum, all contact orders are equally likely independently of p. Include all private coins for all potential reads, and use order invariance and global validity to complete the world. For sufficiency draw n contacts and use the corresponding world kernel. This is an information characterization under the requirement of a globally valid realization. It gives no efficient data structure by itself.

A cap on each realized transcript with different p-dependent random addresses for different policies would be too weak for necessity. Take three independent p-bits and permit two distinct reads. Addressed access to the actual source takes two contacts per transcript. In a common two-contact mixture, exact agreement on every pair would force $Q_1$ to put exactly one success in *each* pair by uniqueness of degree-two Bernstein coefficients. Three bits cannot satisfy that requirement. The single W and stopped-probe lower bounds above do not require the stronger common-prefix hypothesis.

## Machine implementation and evidence

[Preparation](src/create/catalyst.rs) uses powers of four from 4096 through $2^{40}$, dyadic $\lambda=2^{-d}$ with $0\le d\le(\log_2 m)/2$, and $0\le t\le40$. It rounds A and $\sqrt B$ upward and rounds the smaller contact count up to a multiple of eight. The clipped sample mean is an exact rational. Rate mode instead accepts a rational probability directly. Catalyst and transport use **independent** packed tapes. Catalytic labels descend a binary tree with one urn per split. Their additional cost is one binomial, $O(\log m)$ urns per read, and a separate [finite seed](CREATOR_COINS.md) for these paths. Keep the count and tapes to replay a stochastic birth. Test keys in examples are private deterministic stress streams.

Two fixed-point products at 104 fractional bits implement one turnover. The first is multiplied by at most 3, so truncation costs at most four units per step. Subsequent amplification is at most 1.5 each. The total probability error including dilution truncation and rounding to 60 fractional bits is below $4.34\cdot10^{-19}$, since $[8(1.5^{40}-1)+1]2^{-104}+2^{-61}$ is smaller. Multiply by m for an endpoint-safe coupling, or by $2\sqrt m$ for $d\ge1$. The numerical bound includes that cost and both count samplers. Add $2^{-\text{accuracy}}$ only when the contact estimate was used. At the maximum size in [the scale table](evidence/creator_contact.tsv), four transport paths and four marks in the weakest case used 262,144 actual contacts with total bound below .007813. For rows above $2^{24}$ planned contacts the expensive unknown-rate arm was skipped. Every supplied-rate arm was run.

At $m=16384$, $p=1/2$, $\lambda=1/8$ and twelve turnovers, $\lvert W-m/2\rvert>384$ occurred in 5,694 of 8,192 directly simulated trials, 5,773 using the contact mode and 5,735 using the known-rate mode. Substituting the mean of K gave **zero**. [All 150 comparisons](evidence/creator_feedback.tsv) include milder gain and an off-center rate. The reference generates labeled catalytic and wet sites directly using double precision for this comparator. That first comparison ends after hydration and four adaptive mark reads. The [composed test](evidence/creator_composed.tsv) follows fresh markers, hydration, all reaction layers and four additional chemistry ticks. It uses a separate Sections tape for the mineral observations and a mark tape for individual catalysts. Four adaptively selected mark reads and four mineral reads have separate budgets. Exact aggregate catalyst counts are excluded even when a geological section is allowed. In the same high-gain case, the upstream solid inventory differed from 9,300 by over 500 in 1,313 of 4,096 full runs and 4 of 4,096 mean-only runs. The supplied-rate and fresh-contact variants returned 1,385 and 1,395 such runs respectively. [Validation](VALIDATION.md) gives the frozen thresholds and limitations.

The gain law is a model of activation in a finite charge. The theorem does not assert that a particular mineral follows this cubic. The statistical argument uses classical comparison of experiments and Bernoulli simulation. See the [claim audit](PRIOR_ART.md).
