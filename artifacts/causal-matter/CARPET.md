# A conserved, addressable law for rough surface kinetics

The reactor needs a scalar response at each exposed site. How much of the underlying distribution must be read before that response is useful? `Carpet` supplies a deterministic counterexample to the idea that a site must either be homogeneous or pay for every subpatch. The access depth controls uncertainty about a fixed realization.

## Model and use

`Carpet::new(seed, site, L)` is immutable and supports 0 ≤ L ≤ 32. Each site has 2ᴸ ordered microareas. Their total area fraction and area-weighted mean intrinsic rate both equal one in real arithmetic. Local rates vary, so the nonlinear response

```text
f(k) = k/(1+k)
F = Σᵢ areaᵢ f(kᵢ)
```

can differ between sites with identical total area and mean rate. The reactor couples each site to other sites through the 3D transport and growth problem. The model uses one incident concentration over each site's unresolved subpatches. Rearranging complete (area, rate) pairs within that site leaves its scalar response unchanged. The model does not resolve diffusion between individual subpatches, interactions at subpatch scale or the geometric shielding of a physical needle carpet.

| Query | Returns | Work |
| --- | --- | --- |
| `continuation(d, higher)` | Alternate tree keeping the first d split levels | Constant |
| `leaf(i)` | Area fraction and intrinsic rate at address i | L splits |
| `prefix_mass(end)` | Area fraction in [0,end) | At most L splits |
| `bounds(d)` | Secant and Jensen bounds for F | 2ᵈ − 1 splits for d < L |
| `variance_bounds(d)` | Tighter bounds using total variance | Same split count |
| `split_bounds(d)` | Bounds from exact one-step response deficits | Same split count |
| `exact()` or any bound at d ≥ L | Exhaustive binary64 response, or the pair (F,F) | 2ᴸ − 1 splits |

A depth-first traversal uses stack space proportional to the requested depth. No leaf array or mutable cache is allocated. A single level-32 address is cheap, while exhaustive evaluation at that level visits over four billion leaves.

## Hierarchy and conservation

The root has mean rate k = 1 and support radius r = 0.9. A hash of seed, site and binary heap node ID supplies a signed contrast δ and a left area share w from disjoint bit fields. The ranges are 9/32 ≤ w ≤ 23/32 and 29/64 ≤ |δ|/r ≤ 57/64. The two child means are

```text
kL = k + (1−w) δ
kR = k − w δ.
```

The left and right area weights are w and 1−w relative to the parent. Thus w kL + (1−w) kR = k. Both child radii equal q r with q = 0.35. The largest possible shift plus the child radius is bounded by ((23/32)(57/64) + 0.35) r < r. Induction gives support [0.1,1.9] and conservation at every node.

The heap address excludes L. Increasing L refines the same parent means and areas. Siblings must have rate separation at most (57/64) times their parent radius, whereas addresses separated at the root can have order-one differences. This dependence on common ancestry breaks arbitrary exchangeability of the ordered rates. The bounds hold for every allowed split, even with correlations between all draws.

## Secant and variance enclosures

At a partially read node, let K be the rate of a remaining leaf drawn with its normalized area as probability. This probability is over leaf area in one fixed realization. No sampling over seeds is needed. The known mean is k and the support is [k−r,k+r]. Concavity gives

```text
[f(k−r) + f(k+r)] / 2 ≤ E[f(K)] ≤ f(k).
```

At t = 1+k the interval width is r²/(t(t²−r²)). Descending one level preserves the parent mean, and both children stay within the parent's chord interval. The bounds nest and shrink on the order of q²ᵈ in exact arithmetic.

For a stronger result, write m = L−d for the number of remaining splits. The variance decomposition at the next split is

```text
Var(K) = w Var(KL) + (1−w) Var(KR) + w(1−w) δ².
```

At every split the last term lies between A r² and B r², where

```text
A = (9/32)(23/32)(29/64)²
B = (1/4)(57/64)²
Sₘ = 1 + q² + … + q²⁽ᵐ⁻¹⁾.
```

Both children have the same prescribed radius q r. Iterating the decomposition from zero variance at an individual leaf gives A r² Sₘ ≤ Var(K) ≤ B r² Sₘ. Now use the exact identity

```text
f(k) − E[f(K)] = E[(K−k)²/(1+K)] / t².
```

It follows by expanding 1/(t+X) = 1/t − X/t² + X²/(t²(t+X)) and taking E[X] = 0. The support bound on the denominator gives

```text
f(k) − B r² Sₘ / (t²(t−r)) ≤ E[f(K)] ≤ f(k) − A r² Sₘ / (t²(t+r)).
```

The new lower deficit divided by the old chord deficit is B Sₘ (1+r/t) ≤ B(1+0.45)/(1−q²) < 0.33. The upper bound also improves. Summing either pair recursively with the known area shares gives the corresponding site enclosure. Neither method draws an unseen split.

## A sharper bound without reading another split

`split_bounds` is a separate, optional query. The reactor's default certificate gates are unchanged. For coarse observations this bound can decide whether an apparent ambiguity is physically attainable under the chosen split law.

At the opened node write ρ = r/t ≤ 0.45. At an unseen descendant i levels farther down, use T = 1 + kᵢ, R = qⁱr, x = 2w−1, y = δ/T and γ = 7/16. In particular |x| ≤ γ and R/T ≤ ρ by the nesting of supports. The exact response deficit of one binary split is

```text
D = f(kᵢ) − w f(kL) − (1−w) f(kR)
  = (1−x²)y² / (4 T P)
P = 1 − x y − (1−x²)y²/4.
```

Write a = 29/64 and b = 57/64. Two elementary inequalities control D. First, P ≤ 1+γ|y| and z²/(1+γz) increases for z ≥ 0. Second,

```text
P − (1−x²)(1−9y²/16) = (x−y/2)² + (1−5x²)y²/16 ≥ 0
```

because 5γ² < 1. With C(u) = 1/(1−9b²u²/16) these give

```text
A R² / (T³(1+γaρ)) ≤ D ≤ B R² C(R/T) / T³.
```

Summing the area-weighted D over all remaining generations telescopes to f(k) − E[f(K)]. To bound the area mean of T⁻³ on each generation, let Z = (T−t)/t. Its mean is zero and its variance is at most B ρ² Sᵢ by conservation. Convexity gives E[(1+Z)⁻³] ≥ 1. For the upper side, use

```text
(1+Z)⁻³ = 1 − 3Z + Z² (6+8Z+3Z²)/(1+Z)³.
```

The last coefficient decreases on [−0.45,0.45]. If |Z| ≤ v, its maximum is H(v) = (6−8v+3v²)/(1−v)³. At i = 0, T = t. At i = 1, |Z| ≤ (1−q)ρ and S₁ = 1. For i ≥ 2, |Z| ≤ ρ and Sᵢ ≤ Sₘ. Also, at any i ≥ 1, R/T ≤ u = qρ/(1−(1−q)ρ). For m ≥ 1 define

```text
j = min(Sₘ−1, q²)
U₁ = 1 + H((1−q)ρ) B ρ²
U₂ = 1 + H(ρ) B Sₘ ρ²
J = C(ρ) + C(u) [j U₁ + (Sₘ−1−j) U₂].
```

The final bounds on the deficit are

```text
A Sₘ ρ² / (t(1+γaρ)) ≤ f(k) − E[f(K)] ≤ B J ρ² / t.
```

All these quantities use only the opened mean, radius and remaining depth. For L = 10 the initial response interval shrinks to [0.47365370, 0.49560314] rounded outward, before reading a single split.

## Constructive ambiguity witnesses

The variance bounds enclose a set of possible completions. They do not prove that either endpoint can be attained. To test whether the unopened part can actually change a decision, construct two fully specified trees.

```rust
let tree = Carpet::new(seed, site, levels);
let low = tree.continuation(depth, false);
let high = tree.continuation(depth, true);
let responses = (low.exact(), high.exact());
```

Each input word at heap ID less than 2ᵈ is kept bit for bit. Every subsequent word is prescribed. The lower response uses equal shares and the largest encodable contrast factor b = 57/64 − (7/16)2⁻²⁴. The higher response uses w = 9/32 and the smallest contrast factor 29/64. Both choices are possible words under the split law. At every opened node, both completions have the same total area and mean rate as the original. All queries, including random leaf access, use the prescribed suffix. Start from an unmodified tree for each continuation. If d ≥ L the method simply returns its input.

At an opened frontier node with m > 0 remaining splits, the two conditional variances are exactly b² r² Sₘ/4 and A r² Sₘ respectively. Their ratio exceeds 4.7. Since (t+r)/(t−r) ≤ 1.45/0.55 < 2.64, the identity for the response deficit proves the first completion has strictly lower response than the second. The strict ordering carries through area aggregation. At very deep cuts the difference can be too small to distinguish in binary64.

These are **alternative split streams**, with neither a claim that another 64-bit seed generates the stream nor a claim of typicality under a random generator. The constructor supplies feasible inner witnesses, without guaranteeing that every feasible response lies between the two. A changed trajectory demonstrates insufficiency of the observed split prefix over this family of admissible inputs. Agreement between the two alone cannot certify all other continuations.

## Numerical contract

The enclosure proofs use real arithmetic. The implementation uses the same fixed binary64 split tree for exhaustive and partial evaluation. For d < L it expands each endpoint outward by 32 ε (L+1), with ε = 2⁻⁵². A conservative forward-error budget under round-to-nearest with normal finite intermediates is as follows.

* The share, complement and contrast factor are exact dyadic values. The radius recurrence has absolute error below 2ε from the initial value, the rounded multiplier and multiplication, since errors contract by 0.35. The contrast multiplication, shift and addition then contribute at most 4ε per level to k in the supported range.
* The derivative of f is below one. For the variance formula, the deficit C r²/(t²(t±r)) has C ≤ B/(1−q²) < 0.227, r/t ≤ 0.45 and t−r ≥ 1.1. Its magnitude is below 0.042. Its absolute derivatives in k and r are below 0.12 and 0.14 respectively. Even after including f, the endpoint is Lipschitz with constant at most one in each input. The chord endpoint has the same bound.
* For the sharper formula, ρ ≤ 0.45 gives C ≤ 1.10, C′ < 0.50, H < 18.1 and H′ < 70. These imply J < 1.39 and |J′| < 1.7. Differentiating B J ρ²/t gives absolute partial derivatives below 0.17 in k and 0.27 in r, so the endpoint including f still has derivatives bounded by one. The smaller deficit has smaller derivative bounds. The denominators 1−ρ and 1−9b²ρ²/16 stay above 0.54 and 0.90. Subtracting terms of Sₘ uses absolute errors on the resulting weights, including when a weight rounds to zero.
* The S recurrence contracts by 0.1225 and stays below 1.14, with absolute error below 3ε. Allowing 16ε for the endpoint formula at fixed inputs covers this error, the evaluations of f and the products and divisions with denominators bounded away from zero. Each convex weighted sum adds at most 2ε absolute error and propagates the larger child error. Thus the partial endpoint error budget is (6d+18) ε and the exhaustive error budget is (6L+2) ε. Their sum and rounding of the expanded endpoints fit inside the stated allowance.

This is an analytic budget with exhaustive regression checks, without a machine-checked interval arithmetic proof. At full depth the equal endpoints denote the implemented exhaustive result. They make no claim of exact binary representation of the real sum. Beyond about depth 13 at L = 18 the padding sets the precision floor, and final-bit variation can affect interval nesting. Near a large cumulative area, two adjacent prefix values may round to the same value. Read the leaf area directly for tiny subpatches. The derivative and variance bounds apply specifically to this response and split law.

## Evidence

```sh
cargo +1.95.0 test --release --locked --offline --lib carpet:: -- --include-ignored --nocapture --test-threads=1
```

Twelve tests cover conservation, hierarchical consistency through L = 32, out-of-range refusal, parallel reverse-order access, area prefixes, two admissible completions at every depth below 10 for 16 sites, interval coverage, narrowing and scalar cost. For 256 sites at seed 3911 and L = 12, the exhaustively evaluated response ranged from 0.476075 to 0.494496. The secant and variance intervals contained every exhaustive value at every tested depth. The split bounds covered 128 independently keyed sites and both prescribed continuations at each depth through 12, plus 1,300 fixed or alternating word patterns at L = 8.

One scalar release run on 32 sites at seed 20261213 and L = 18 measured the following maximum interval widths and mean query times. The exhaustive reference was computed independently for every site. This table measures just the response kernel. End-to-end benefit also depends on which sites are active, the frequency of refinement and the cost of transport.

| Depth | Secant width | Variance width | Secant ns/site | Variance ns/site |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.127 | 0.0383 | 1.80 | 2.34 |
| 2 | 1.96 × 10⁻³ | 3.85 × 10⁻⁴ | 11 | 13 |
| 4 | 2.94 × 10⁻⁵ | 5.32 × 10⁻⁶ | 55 | 64 |
| 6 | 4.41 × 10⁻⁷ | 7.90 × 10⁻⁸ | 233 | 266 |
| 8 | 6.62 × 10⁻⁹ | 1.18 × 10⁻⁹ | 956 | 1,097 |
| 10 | 9.97 × 10⁻¹¹ | 1.80 × 10⁻¹¹ | 3,820 | 4,312 |
| 12 | 1.76 × 10⁻¹² | 5.37 × 10⁻¹³ | 15,303 | 17,659 |
| 18 | 0 | 0 | 774,629 | 759,525 |

## When an unread split changes a real event

```sh
cargo +1.95.0 test --release --offline --locked --test fork -- --nocapture
```

A search over development seeds 1 through 4 selected **seed 3, L = 10**, with 70 chemistry ticks. The cases below use one shared geometry and unchanged transport, bath, capacities and growth rules. Within each pair only one site's hidden suffix varies. We fix all its earlier split words and every other site's entire input stream. The two alternatives conserve the area and mean rate of every observed subtree.

The test first builds actual response pairs by enumerating their leaves. It runs both moving histories freely. A separate check propagates upper and lower residual-certified solves for the precursor and mobile solute, then checks every active capture and non-capture threshold, event parent and grain. A template is used only on a common sequence of fluid domains up to the comparison tick. Two additional one-sided solves bound the low alternative from above and the high alternative from below. This establishes opposite decisions, even allowing for solve error. No later chemistry is evaluated on the other alternative's topology.

**At depths 0 and 1**, the outer split bounds on *all sites* certify a common ledger through tick 7 for every allowable suffix. At depth 0, solving two mixed corners proves that site 823 captures at tick 5 with at least 2.88304864 uptake against a capacity of 2.88039879. At tick 8, site 1162 has capacity 2.723997293. A single unobserved suffix changes its response from 0.487755085 to 0.490254850. With the other sites given their low-response suffixes, capture is impossible by that tick under the first alternative (uptake below 2.714391) and necessary under the second (uptake above 2.727894). This is the first possible disagreement for that observed prefix.

| Other sites | Site 1162 | Lane closures | Last path lost | B uptake by tick 70 | Additional B uptake over ticks 39–70 |
| --- | --- | --- | ---: | ---: | ---: |
| Low-response continuations | Low | 38, 37 | 38 | 300.694581 | 224.857979 |
| Low-response continuations | High | 36, 37 | 37 | 298.937993 | 224.283526 |
| Original hashed streams | Low | 37, 37 | 37 | 300.951928 | 224.996347 |
| Original hashed streams | High | 36, 37 | 37 | 300.001996 | 224.601884 |

Each amount shown is rounded. The final B uptake enclosures were narrower than 10⁻⁶. The last column uses the same absolute ticks, after isolation in all four histories. A change in the upstream closure sequence can change chemistry in the sealed chamber without changing the final cut tick.

**At depth 2**, a coarse concentration-times-rate interval could not decide site 1011 at tick 31. Solving the two mixed corners with the split bounds proves its uptake at least 2.47830499, above capacity 2.47814840. The original variance enclosure could not decide site 906 at tick 32. The split bounds close this gap using the same observed nodes. Every admissible continuation at every site follows the common prefix through tick 34. For the next tick, vary only site 1416 and keep all other sites at their original hashed streams. At tick 35 the low witness has uptake below 3.958030 and the high witness above 3.960345, on opposite sides of capacity 3.960208. The event moves from tick 36 to 35. The last path is lost at tick 37 in both cases. Together with the common-prefix proof, this pair establishes tick 35 as the first possible disagreement at depth 2.

**Depth 3 is the minimum uniform observation depth for the original event ledger in this case.** At depth 3 one pass of the variance enclosure certifies all 304 events and both lane closures at tick 37 using 4,432 frontier patches. The maximum B uptake interval width is 0.041537 or less. At depth 4, 8,864 patches reduce that width below 0.004984. At each depth the complete hashed stream and both prescribed continuations at all sites replay the certified events exactly and stay inside the B bounds at every tick. Sufficiency comes from the interval proof over the whole suffix family. Necessity comes from the explicit depth-2 pair. This claim concerns uniform observed depth, this seed and the stated continuation family. It sets no lower bound on adaptive reads, other geometries or algorithms with access to additional information.
