# Dense first-pass reference

The [public drives](examples/skip_ref/drives.rs) start a clean unit cube with
seed 17, the fixed [mineral law](MINERAL.md) and fresh finite baths on every
exposure. The [reference runner](examples/skip_ref.rs) evolves all cells using
`Model::advance_refined`. No pulse depends on resolution or previous results.
These are development inputs. They supply no held-out accuracy test or evidence
that a numerical step can be omitted.

## Frozen inputs

The law at repository revision `c8efaf15b973316ea98ba591a203a44cbb7069d3`
has SHA-256 `59c181e3f4eaf6c6ae32633c0216cb754166329330165799d969b0c72e3cf812`.
The drive file has SHA-256
`aacce669b3aa755e479af61de6e4014118b0831018cc9bbc402c62a334b01eef`.
Use `protocol(case)` for each integer in `0..CASES`. The time unit is L²/D₀.

| Case | Durations | Exposure |
| --- | --- | --- |
| 0 | 0.0005 | One dilute patch with tracer |
| 1 | 0.005 | Concentrated mixed feeds on three patches meeting at a corner |
| 2 | 0.001, 0.002, 0.005 | Rotate unequal A and B supplies and tracer among all patches |
| 3 | 0.06 | A enters on −x, B on −y and −z, at the same corner |
| 4 | 0.06 | Dilute A and B on every patch, tracer only on −x |
| 5 | 3 × 0.06 | Opposing faces supply A at 1 and B at 0.55, switching on pulse 3 |
| 6 | 6 × 0.06 | Two mixed corner loads, then four fresh pure-water washes on all faces |
| 7 | 2 × 0.06, 0.24 | Same loading as case 6, then reflecting faces through time 0.36 |

## Measurements

The [table](evidence/skip_reference.tsv) records 19 pulse endpoints for each
of six runs, with pulses numbered from one within each case. `time` is elapsed
time and `cell_updates` is n³ times the substep count for that pulse. These
counts exclude measurements and initialization.

* `a,b,t,m` are whole-specimen inventories. `peak_m` is maximum local solid.
  `gain_m` and `loss_m` integrate the positive and negative parts of each
  cell's change in solid over a pulse. Both are nonnegative. Reversals within
  one cell during a pulse can cancel.
* `net_a,net_b,net_t` sum the signed inward transfers. The 72 columns from
  `p0_a` through `p23_t` give individual signed transfers divided by 0.05.
  Reflections must give exact zero. `balance` is the largest absolute
  discrepancy between a net transfer and the corresponding integrated
  cell changes in a+m, b+m or t. `bath_error` is the largest absolute
  discrepancy between a patch transfer and the initial minus final bath
  concentration times 0.05. Both checks use unscaled amounts.
* `field_l1` sums absolute differences in all four fields and averages over
  the coarse grid, after averaging the fine cells within each coarse cell.
  `flux_peak_fraction` takes the largest absolute difference over the 72
  scaled channels. `abs_delta_m` compares whole-specimen solid. A baseline
  with no comparison has `NA` for these three columns.

The ordinary schedule uses `ceil(duration × (10n² + 256))` substeps.
`base` uses 8³. Each `mesh_dt` row compares the ordinary schedule to that on
the preceding mesh. `time` doubles substeps at 8³ against `base`. To isolate
space, `common` at 8³ and `space` at 16³ both take the least common multiple
of their ordinary counts for each pulse. A 0.06 pulse takes 9,126 shared
substeps instead of 54 or 169. No bath is refreshed within a pulse.

## Observations

Maxima across all pulse endpoints are shown separately for each measurement.

| Comparison | Field L1 | Largest transfer difference / 0.05 | Solid difference |
| --- | ---: | ---: | ---: |
| Time only, 8³ | 0.001829 | 0.001755 | 0.000531 |
| Space only, 8³ to 16³ | 0.035909 | 0.040160 | 0.003704 |
| Ordinary, 8³ to 16³ | 0.033597 | 0.037879 | 0.003764 |
| Ordinary, 16³ to 32³ | 0.016420 | 0.018174 | 0.002389 |

Across 114 rows the largest per-pulse imbalance was 6.53 × 10⁻¹⁶ or less,
and the largest bath discrepancy was below 3.84 × 10⁻¹⁶. In all four
comparisons, case 2 pulse 3 gave the largest field difference. The second
corner load shared by cases 6 and 7 gave the largest patch difference.

On ordinary schedules, the short distributed case 2 ended with 0, 0.00000577
and 0.00003023 solid on 8³, 16³ and 32³. Separate reagents in case 3 formed
solid on every mesh. The reversal in case 5 raised 32³ solid from 0.00955
to 0.05312.

At 32³ the first wash in case 6 removed 0.0000616 solid in some cells while
others gained 0.000554. The fourth wash left 0.00802 solid, below the 0.00908
at the end of loading. On 8³ and 16³ the final washed inventory remained
above the loaded inventory. The direction of this comparison is mesh-sensitive.
Case 7 ended at 0.00944 solid on 32³ with zero exchange during rest. These
are finite-mesh observations. Successive differences give no certified
continuum bound.

## Reproduction

From this crate with Rust 1.95.0, use a serial release build. The final
command compares the full output on the same build.

```sh
export RAYON_NUM_THREADS=1 CARGO_BUILD_JOBS=1 RUST_TEST_THREADS=1
sha256sum -c evidence/FREEZE.sha256
sha256sum examples/skip_ref/drives.rs
cargo +1.95.0 test --release --locked --offline --lib mineral::
cargo +1.95.0 test --release --locked --offline --example skip_ref
cargo +1.95.0 run --release --locked --offline --example skip_ref | cmp - evidence/skip_reference.tsv
```
