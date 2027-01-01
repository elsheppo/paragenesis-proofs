# What does a restart cost?

On one public exposure sequence, changing the precision of the 32³ fields from
64 to 8 bits reduced the checkpoint from 1,048,624 to 131,152 bytes. The largest
reading error was 0.0000315 of full scale. Halving the grid side saved much more
simulation work but missed the 0.01 target even with full precision. These
comparisons use the same 32³ numerical reference. They give no continuum error
bound or assurance for other drives.

## Physical state

At a pulse boundary, the [frozen model](MINERAL.md) has discarded the finite
baths. All four cell concentrations a, b, t, m matter for the next exposure.
The [codec](examples/inquiry/codec.rs) accepts these fields and the geometry
identifier. A fresh model can start from the resulting bytes and a single new
pulse. The geometry identifier controls only the public substrate warp.

* **Direct formation** starts with clean cells at side s and solves all four
  preparation pulses on that mesh. It needs no larger grid.
* **Projected formation** solves at side n, then averages each field separately
  over disjoint (n/s)³ blocks. Their equal physical volumes preserve every
  integral up to roundoff. The full prefix cost remains payable. Averaging solid
  does change the effective conductance because diffusivity is nonlinear.
* **Continuation** uses ordinary f64 arithmetic on the decoded s³ cells. The
  public development run encodes once before the three-pulse challenge.
  Repeated lossy checkpointing would incur additional work and distortion.

The decoder knows the fixed law and its discretization. It receives no
preparation, elapsed time, future sequence, reference solution or lookup table.
Model construction recomputes s³ substrate samples and 6s² boundary indices.

## Bytes and conservation

The 16-byte header holds ASCII `CM1`, a precision byte, u32 side s and u64
geometry seed. Multibyte fields are little-endian. Cells follow with x fastest,
then y, then z. At 64 bits each contains four f64 values in a, b, t, m order.
For s = n these preserve the admitted input bits. All records end with a
32-byte SHA-256 digest over the preceding bytes to detect accidental corruption.
The decoder checks sizes and dimensions before allocating the field.

In compact records each cell occupies exactly 4, 6 or 8 bytes for b = 8, 12
or 16 bits per field. The four unsigned integers run from the low to the high
bits of the word. Before the digest, four f64 residuals complete the material
inventory. Total bytes are `48 + 32s³` at full precision or `80 + (b/2)s³`
in compact form.

For each field take L = 2ᵇ − 1. Its quantum h is the field maximum divided by
L, with maxima 1.3, 1.3, 1 and 0.25. Start r at zero. For a value v, round
v/h + r to the nearest integer q in [0,L] and carry the new remainder
r ← v/h + r − q. At zero and at the maximum, retain the endpoint code and
the previous r. The cumulative discrepancy in any prefix before redistribution
is at most half a quantum in exact arithmetic. Telescoping gives the field
integral h(Σq + r)/s³.

Decoding distributes hr evenly among interior codes. If all codes are
endpoints, use the endpoints with room in the required direction. Even one
such recipient has at least a quantum to spare. An empty field stays empty.
The operation conserves the global inventory, though a very small localized
dose can spread across many cells. Errors in an individual value can reach
1.5 quanta before enforcing the reactant difference bound.

The law admits perturbed checkpoints with |a−b| up to 1.25 plus roundoff.
If rounding crosses 1.25, contract a and b toward their respective global
means by the same factor until every difference fits. This preserves both
integrals in exact arithmetic and can substantially smooth extreme artificial
inputs. Reachable |a−b| ≤ 1 leaves more than enough slack at every tested
precision. The compact form respects the physical endpoints even for inputs
in the model's 10⁻¹² tolerance bands. The bounds and inventory identities
are subject to that slack and floating point roundoff.

## Work and memory

Encoding reads n³ cells once, uses compensated sums for projection, writes
s³ records and hashes every pre-digest byte. Decoding hashes the same bytes,
expands s³ records, redistributes residuals in one additional compact-mode
pass and validates s³ results. An extreme reactant correction costs one more
s³ pass. Apart from the input and output buffers each direction uses constant
scratch space. During encoding the record coexists with 32n³ bytes of cell
data. During decoding it coexists with 32s³ bytes. A running pulse uses
72s³ + 48s² bytes on a 64-bit machine, counting geometry, cells and solver
scratch. These figures exclude allocator and stack overhead, and the test
driver's independent comparison copies. Lower precision saves persistent
space while leaving solver memory and update counts unchanged at fixed s.

Each 0.06 pulse takes ceil(0.06 × (10s² + 256)) steps. The table counts
cell updates for one direct preparation and one continuation. A projected
record always pays the 32³ formation cost here. The closed comparison is a
second continuation.

| Side | Four-pulse formation | Three-pulse continuation | 8-bit bytes | 64-bit bytes |
| ---: | ---: | ---: | ---: | ---: |
| 4 | 6,400 | 4,800 | 336 | 2,096 |
| 8 | 110,592 | 82,944 | 2,128 | 16,432 |
| 16 | 2,768,896 | 2,076,672 | 16,464 | 131,120 |
| 32 | 82,575,360 | 61,931,520 | 131,152 | 1,048,624 |

## Public development measurements

The [driver](examples/develop.rs) uses specimen 17. Opposing baths feed A
and B with changing tracer labels. After two pulses the y and z feeds
reverse. After four pulses 1,666 of 32,768 cells contain at least 80% of
the solid capacity. A fresh labeled wash, a partial reactive exposure and
a final wash form the intervention. A separate all-reflecting continuation
starts at the same checkpoint.

Each continuation yields 300 readings. At each pulse record 72 signed inward
transfers divided by 0.05 and four specimen averages with solid divided by
0.25. Add the 72 cumulative transfers divided by 0.15. Compare each reading
and its difference from the reflecting control against uncompressed 32³.
For this sequence, the two maxima agree to the digits shown in every row.

| Formation → continuation | 8 bits | 12 bits | 16 bits | 64 bits |
| --- | ---: | ---: | ---: | ---: |
| 4 → 4 | 0.127615 | 0.127527 | 0.127531 | 0.127531 |
| 8 → 8 | 0.077523 | 0.077494 | 0.077493 | 0.077494 |
| 16 → 16 | 0.049351 | 0.049389 | 0.049387 | 0.049387 |
| 32 → 4 | 0.128478 | 0.128251 | 0.128211 | 0.128212 |
| 32 → 8 | 0.071209 | 0.071277 | 0.071285 | 0.071286 |
| 32 → 16 | 0.043402 | 0.043420 | 0.043416 | 0.043416 |
| 32 → 32 | 3.1471e−5 | 1.6144e−6 | 1.7679e−7 | 0 |

Across the 28 records the largest change in a normalized inventory on
encoding and decoding was below 1.1×10⁻¹³. The largest per-pulse balance
residual for a+m, b+m or t against net inward flux was also below
1.1×10⁻¹³. At 32³ and 8 bits the largest octant solid error was
1.65×10⁻⁵ of capacity. The driver prints each diagnostic for every row.

```sh
cargo +1.95.0 test --release --locked --offline --example develop
cargo +1.95.0 run --release --locked --offline --example develop
cargo +1.95.0 clippy --release --locked --offline --example develop -- -D warnings
```
