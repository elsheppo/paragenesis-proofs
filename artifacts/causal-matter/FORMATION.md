# Run a cold formation from an exterior feed

The [Rust executable](examples/formation.rs) accepts a new physical program on standard input. It starts the unit cube empty, solves from scratch, and emits one JSON object with measurements, priced work and the error allowance. The input has no cutoff, previous history or reference answer. The solver can take ordinary steps when there is no shortcut, and replays from an exact checkpoint if a proof attempt fails. All of that work is charged.

~~~sh
cargo +1.95.0 run --release --offline --locked --example formation < inputs/dual-feed.json
~~~

In [this checked example](inputs/dual-feed.json), two isolated contacts first supply opposite reagents. For the long second exposure every patch receives both reagents and tracer. The [result](evidence/dual-feed.json) has mean final fill 0.420605 and a real-arithmetic maximum reading allowance of 0.000820. It replaces 1,343 of 2,887 original steps with 232 proposal stages in 22 blocks. With monitors, auxiliary scans and setup, the charge falls from 94,601,216 to 73,679,568 units, a 22.12% saving. This is a demonstration, outside the blind scores.

## Supplying another program

* Set `side` to an even integer from 4 through 256. The number of cells is its cube. A first local run at 32 is reasonable. All fields are still spatially allocated and the largest sides can need several gigabytes.
* Set `seed` to an unsigned 64-bit integer. It changes the synthetic geometry only.
* Supply 1–1,024 `pulses` in order. Each has a `duration` greater than zero and at most one in the [physical units](MINERAL.md). Each pulse supplies fresh, finite baths. A `uniform` triple gives initial A, B and tracer concentrations for all 24 contacts. Alternatively use `baths`, an array of exactly 24 triples or nulls. A null reflects. Each concentration must be in [0,1]. The direction order is −x, +x, −y, +y, −z, +z. Each face has four quadrants, ordered by the two transverse coordinate bits.
* The output of every pulse has 24 signed `fresh_minus_spent` triples, three final dissolved means and a mean mineral fill. Positive exchange is inward. Multiply the concentration differences by 0.05 for integrated mass. All 76 readings have absolute tolerance 0.01.
* `real_arithmetic_reading_bound` compares the approximation to the original finite-volume step law in real arithmetic. It can be zero for a direct run. The separate `numerical_balance_residual` checks measured conservation in binary64. A rejected attempt sets `restored` to true and may produce a negative saving. Measurements depend on the specified observation program. Changing future pulses can change which earlier outputs are approximated within tolerance.

## Inspecting the growth proof

For the archived workloads, `python3 scripts/within.py --support --predict 32:400` computes how much change must occur inside individually cheaper intervals and bounds the fraction gaining over 0.01 and 0.05 of local capacity. It has no dense verification step. Omit `--predict` to run the optional independent check afterward. See [the proof and numerical caveats](ACTIVITY.md). The basic formation command pays for its own reading guarantee. Only the auxiliary activity experiment pays for these extra measurements.

## Optional time and section index

Use [the rewind command](CUTS.md) to build an index while producing those same measurements. The [layer extension](REGIONS.md) can also answer full slices only one fine cell thick. The index is optional and has a separate work charge. It covers accepted time intervals and can return bounds wider than the tolerance. The [comparison](FORMATION_RESULTS.md) prices the original outputs alone.
