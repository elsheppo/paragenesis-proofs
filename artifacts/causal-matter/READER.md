# Addressed uptake after formation

`proof.patch(site, index, tick)` reads one subpatch from an accepted [reactor certificate](src/certificate.rs). It needs neither the original world nor a replay of the chemistry. The result contains a deterministic area fraction, the leaf's intrinsic rate k and a closed interval for its cumulative mineral uptake. The model uses the [hashed surface hierarchy](CARPET.md) for the chosen seed. The alternative suffixes in the counterexample are separate inputs.

```rust
let patch = proof.patch(site, leaf_index, tick);
if let Some(p) = patch {
    println!("area {} rate {} uptake [{}, {}]", p.area, p.k, p.uptake.lo, p.uptake.hi);
}
```

Site indices match the [Voronoi generators](CELLS.md). Leaf indices range from 0 through 2ᴸ−1. Tick 0 represents the initial condition. Later ticks include the uptake during that tick and any capture at its end. Three cases matter for a time scrub.

* Before the first exposure the uptake is exactly zero. Every site has an addressable potential surface, including sites that never became reactive.
* A captured site keeps its last uptake. The reader reports deposited mineral only. Occluded solution is accounted for separately by the reactor.
* A downstream-only certificate can discard a disconnected region. For each affected site, reads return `None` starting at `first_pruned[site]`. The preceding tick is still available. Requests outside the recorded time horizon, site range or leaf range also return `None`.

## What formation must keep

Each reactive subpatch at site i shares the same incident concentration and geometric growth factor in this model. The certificate records an interval for the cumulative exposure

```text
Eᵢ(t) = Σ_{s≤t} qᵢ(s) cᵢ(s).
```

Only ticks with positive q add a record. The reader finds the last record up to t by binary search. It obtains the leaf's area fraction a and rate k by descending the L address bits. Its uptake is

```text
Mᵢⱼ(t) = Eᵢ(t) aᵢⱼ kᵢⱼ/(1+kᵢⱼ).
```

Summing over j gives Eᵢ(t) times the site's full response Fᵢ. This is the same uptake used to decide site capture. Reading a patch evaluates the existing realization without drawing new random values or renormalizing other patches. Two siblings share all splits before their last one. Their rates differ by at most (57/64) × 0.9 × 0.35ᴸ⁻¹ in real arithmetic. Distant addresses can differ by order one.

The weight interval is expanded by a relative 128 ε (L+1), with ε = 2⁻⁵², and multiplied by exposure using outward rounding. The extra margin accommodates two evaluation orders. In the binary64 tree each split uses the same rounded rate, with dyadic shares and their exactly representable complements. Multiplying shares along an address and reducing the full tree bottom up involve at most L and 2L rounded products or sums on any path, respectively. All terms are nonnegative, so a per-path relative bound also bounds the sum. For at most 32 levels, the conservative margin exceeds the compounded rounding factor (1+ε)³ᴸ⁺² − 1. This allowance covers arithmetic order. Uncertainty in the incident chemistry is carried separately by the exposure interval.

A query costs O(L + log(1+nᵢ)) time for nᵢ exposure records and constant auxiliary space. The reader retains no per-leaf array. Storing all exposure rows still costs one entry for each reactive site-tick, plus per-site metadata. This reduction relies on scalar incident concentration at the site. It would need a different representation if individual leaves shaded one another dynamically, moved relative to their host, or experienced different concentration histories.

## Verification

```sh
cargo +1.95.0 test --release --locked --offline --lib reader:: -- --include-ignored --nocapture --test-threads=1
```

The four checks use seed 3 over 70 ticks. The formation solver observes four levels, with variance bounds enabled.

* At L = 8, the test reconstructs exposure from the full simulation at every site and tick. It checks every stored exposure interval, an addressed leaf per site per tick, then all 452,608 terminal leaves. Every sum of leaf intervals contains the corresponding full site uptake. The widest sum was 4.80 × 10⁻⁵. Independently summing the individual leaf fluxes with the full exposure gave maximum absolute discrepancy 7.11 × 10⁻¹⁵. Captured sites gave bitwise equal results at capture and tick 70.
* In downstream-only mode, 19,542 omitted site-ticks all returned `None`. The test found 105 truncated histories with nonzero prior uptake and checked both sides of each cutoff.
* At L = 32, a certificate formed using 8,864 frontier patches answers 8,192 triples of leaf, sibling and distant-address queries after dropping the world. Forward serial and reverse parallel reads match bit for bit. The mean absolute rate difference across opposite root branches was 0.599.
* The scalar release benchmark issued 524,288 queries at each depth, cycling over exposed sites, ticks and permuted leaf addresses. All three cases retained 12,943 exposure entries. One run measured 26.56 ns/read at L = 8, 42.06 ns at L = 18 and 79.23 ns at L = 32. These are in-memory CPU read timings after formation. They exclude solving, rendering and serialization.
