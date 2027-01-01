# Random access to an exchangeable lane history

`birth(seed, fissure, n)` samples the count K of fast lanes. Store the count
alongside seed, fissure ID, n and the version of this allocator.
`fast(seed, fissure, n, K, lane)` resolves any zero-based lane with no
shared mutable state. The physical assumption is that lanes are independent
fair binary choices before conditioning and their order is invisible to
the macro solve. The count then suffices for that solve. If position affects
screening, connectivity or kinetics, the ledger needs more information.
This is an exact conditional construction under ideal randomness for the
specified exchangeable model only.

At fixed n, a query can jump directly to any depth or lane. Shrinking n or
changing the seed, fissure or ledger defines another instance. Empty fissures
have count zero and no valid lane. Inputs require K ≤ n ≤ 65,536.

## Why this preserves the joint law

At a node of size n and count K, split into L = floor(n/2) and R = n − L.
Sample the number J on the left with mass

```text
P(J = j | K) = C(L, j) C(R, K−j) / C(n, K).
```

When K exceeds L, sample slow lanes and complement. The children receive J
and K−J and use separate streams. For a particular subset, multiplying the
split probability by the child probabilities `1/C(L,j)` and `1/C(R,K−j)`
gives `1/C(n,K)`. The induction starts at an empty or full node. Multiplying
by the birth probability `C(n,K) 2⁻ⁿ` yields `2⁻ⁿ` for every assignment.
Count conservation is exact even with deterministic pseudorandomness.
After conditioning, distinct lanes have correlation `−1/(n−1)` for
0 < K < n. They become independent across subtrees only after committing
the split counts.

## Integer sampler

Birth uses a single masked population count for n ≤ 64. Splits with at most
eight minority lanes use successive draws without replacement. Larger
problems use the same rejection sampler for the binomial and hypergeometric
laws. Let k denote n at birth or the minority count at a split. For x in
0…k the unnormalized mass f is `C(k,x)` at birth and
`C(L,x) C(R,k−x)` at a split. Both have mode m = floor(k/2).

Choose left or right with equal probability, and independently choose a
uniform core or a geometric tail with equal probability. Set
`w = floor(sqrt(k/2)) + 1`, `r = (w−1)/w`. Draw distance d uniformly from
0…w−1 in the core, or w plus the number of failures before a 1/w success
in the tail. Reject outside the support and discard one copy of d = 0.
The proposal mass at each surviving x = m ± d is

```text
q(x) = r^max(0,d−w) / (4w).
```

For each outward step i, accept a rational coin with probability equal to
the adjacent outward mass ratio, divided by r for i > w. For example the
right ratio at a split is

```text
(k−m+1−i)/(m+i) × (L−m+1−i)/(R−k+m+i).
```

The left ratio swaps m with k−m and L with R. The second factor is at
most one on both sides and is omitted at birth. The first factor is at
most `1 − (2i−2)/k`, since its denominator is at most k and exceeds the
numerator by at least 2i−2. Thus for i > w it is at most r, using
`2w² ≥ k`. All coins are valid. Their product times q(x) telescopes to
`f(x)/(4w f(m))`, so retrying until accepted gives the target law.

The expected number of proposals is 4w times the normalized mode mass.
That mass is O(1/√k) by the central binomial estimate. For a split it equals
the product of two fair-binomial probabilities at (k,m) and (n−k,L−m)
divided by the central probability at (n,L), with n−k ≥ n/2. Each proposal
costs O(√k) expected coin draws. Halving along a single lane path sums to
O(√n) expected work with O(1) auxiliary space. Repeated queries recompute
shared ancestors. A full uncached traversal can therefore cost O(n√n).

## Finite machine and replay

The production path uses integer square roots, 64-bit ratio terms and a
128-bit product for uniform bounded draws. Rejecting low products below
`2⁶⁴ mod bound` leaves the same number of source words per outcome.
No floating probabilities or tiny tail cutoffs enter these decisions.

The key mixes the seed, fissure and n. Birth owns counter prefix 0, and
tree nodes own heap indices starting at 1. Each has a 48-bit local counter
with a guard against exhaustion. Distinct prefixes prevent rejected proposals
or query order from displacing another node's draws. The SplitMix64 finalizer
is a deterministic permutation. The ideal proof assumes independent uniform
words and unlimited retries. A 64-bit seed offers at most 2⁶⁴ distinct
histories, so literal uniform coverage of all possible large subsets is
impossible. The tests check selected observable laws and lock replay vectors.

## Checks and timing

```sh
cargo +1.95.0 test --release --offline --lib bridge::
cargo +1.95.0 test --release --offline --lib bridge::tests::timings -- --ignored --nocapture
```

* Across 65,536 seeds, n = 7 gave χ² = 35.919 for the 35 conditional
  subsets at K = 3 and χ² = 127.801 for all 128 birth-plus-query masks.
* At n = 19, K = 9, the empirical split distribution differed from the
  hypergeometric law by 0.003626 in total variation. Adjacent and distant
  joint fast probabilities were 0.212631 and 0.210144 against 0.210526.
  The same address in two fissures measured 0.228683 against 0.224377.
* Maximum birth CDF discrepancies at n = 8, 65, 257, 65,536 were 0.003738,
  0.001711, 0.002060 and 0.005359. Other checks cover exact integer ratios,
  invalid inputs, replay signatures, scrambled traversal and conservation
  through 65,535 and 65,536 lanes.
* One release run of 32,768 calls per size measured the following mean
  nanoseconds per call. The query uses K = n/2 and fresh seeds. These are
  local microbenchmarks with no storage, physics or rendering overhead.

| n | Birth | Uncached single lane |
|---:|---:|---:|
| 8 | 3 | 25 |
| 256 | 76 | 333 |
| 4,096 | 143 | 798 |
| 65,536 | 402 | 1,750 |

## Cuts and complete traversal

`prefix(seed, fissure, n, k, end)` follows the same conditional splits as a single lane. It sums the counts of skipped left siblings. An axial cut can therefore integrate an entire run of lanes using two prefix queries and at most two fractional edge lanes. `reveal` visits each shared split once for linear expected work across the full tree. Both functions are checked against every individual lane through 65,536 entries in [observer tests](tests/observer.rs).

For nonuniform depth, a prefix count can be causally relevant. The [live experiment](NONPLANAR.md) uses the first split before committing the flux. In a different geometry, the number of such splits could grow to the number of lanes.
