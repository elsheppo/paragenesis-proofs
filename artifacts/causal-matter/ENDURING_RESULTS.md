# A promising public pilot missed on unfamiliar feeds

The [second experiment](ENDURING_PROTOCOL.md) asked how much one could skip after both reagents arrived. The signed face estimate kept the opposing parts of the interpolation error together. Time intervals started short and grew as the early boundary transient settled. The ten public trajectories at 64³ saved 23.83% of the charge, with a 1.331× speed ratio in one timing pair. That figure did not survive a change of inputs.

The method was frozen at `2788908` before opening the independently committed [schedules](examples/skip/enduring_blind.rs) at `286b9e1`. The primary comparison used a T4 and the separate rapid-change group used an L4. Two timing pairs reversed execution order. Each schedule started with empty material.

| Test group | Side | Full retries | Net work saved | Timed speed ratio | Max reading error |
|---|---:|---:|---:|---:|---:|
| Sustained | 16 | 0 | −0.78% | 1.001× | 2.3e−16 |
| | 32 | 1 | 10.17% | 1.114× | 5.65e−6 |
| | 64 | 2 | 14.03% | 1.178× | 1.69e−6 |
| **Sustained** | **All** | **3** | **13.89%** | **1.174×** | **5.65e−6** |
| Frequent changes | 16 | 0 | −1.96% | 0.997× | 2.3e−16 |
| | 32 | 1 | −3.27% | 0.962× | 9.20e−6 |
| | 64 | 2 | 1.91% | 1.015× | 3.05e−6 |
| **Frequent changes** | **All** | **3** | **1.74%** | **1.012×** | **9.20e−6** |

Across both groups the calculation used 85,346,092,048 charged units against 93,595,746,304 direct cell steps, saving 8.81%. There is no pooled cross-device timing. The largest error allowance on the 13,452 readings was below 0.00836 and observed balance drift was below 5.0e−15. The unprotected comparison on sustained inputs saved 63.31% and ran 4.456× faster with worst observed error below 0.000303. That is evidence of a large gap between measured accuracy and the cost of establishing it.

On the [public refill controls](evidence/active_refill.tsv), cases 10–12 carried a checked prediction through a change of fluid. All cost extra at 32³. None of the second blind group's accepted intervals tested this across a replacement. Short terminal probes therefore remain essential in the [third protocol](STRIDE_PROTOCOL.md). One failed late check discards all provisional readings, retaining its computational cost.

The complete [sustained](evidence/enduring_main.dat) and [frequent-change](evidence/enduring_renew.dat) records include every original reading. See also the [Rust comparison](evidence/enduring_cpu.tsv), [first rejection](ACTIVE.md), [proof for the signed estimate](SIGNED.md), and [pricing and timing summary](evidence/growth_summary.tsv).
