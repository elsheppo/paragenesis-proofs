# Blind continuation challenge

How much of a formed cube must survive a restart to predict its response to new water? The challenge fixes the forcing independently of candidate implementations and results. The case source, including a second geometry seed and a panel of bath recipes, is the record of the draw. Both were drawn once with Python's `secrets.randbelow` over the respective integer ranges 0–9999 (excluding 17) and 0–16. Neither is sampled at runtime.

## Opening and replay

Compare this digest from the crate directory with the commitment recorded before opening.

```sh
shasum -a 256 examples/inquiry/blind.rs BLIND.md | shasum -a 256
```

Freeze the solver, candidate implementations, budgets, score, and physical pulse duration before opening. The digest identifies the challenge files. A separate record of the freeze establishes the order of events. These cases are reusable regression tests after opening. Tuning on them consumes their independence.

Call `blind::cases(dt)` once with the fixed physical duration per pulse. For every refinement, cross geometry 17 and the returned geometry with all 12 four-pulse histories and all six three-pulse continuations. This gives 24 formation states and 144 branches per refinement. Encode each formation state once before revealing a continuation. Reuse identical bytes for all six continuations. Restart each branch separately, including the reference. Exclude schedule indices, past drives, reference outputs, and any hidden continuation from the encoder. Keep the physical baths and pulse duration fixed as the solver refines its substeps.

## Matched cases

Indices are zero based. Equal recipe counts compare prescribed inputs. The finite baths can deliver different amounts in response to the material.

| Histories | Match and difference |
| --- | --- |
| 0, 1 | Each face keeps the same bath recipes in each pulse. A diagonal exchange on the two y faces changes how many rich quadrants meet at a corner. |
| 2, 3 | Two fronts arrive in opposite orders, followed by identical conditioning and closure. |
| 4, 5 | Only dye placement changes. Each face receives the same total dye concentration per pulse. |
| 6, 7 | A dense panel stays in place or shifts by seven ports each pulse. The whole cube receives the same set of recipes per pulse. |
| 8, 9 | Identical rich loading precedes either closure or two fresh rinses. |
| 10, 11 | A closed history and a single late injection at one quadrant probe very small signals. |

| Futures | Intervention |
| --- | --- |
| 0 | All walls closed. Internal diffusion and reactions continue. Use this branch as the matched baseline for every other future. |
| 1, 4 | Fresh water at all ports, without or with passive dye. Both probe release from prior deposits. |
| 2, 3 | Reverse the order of localized A and B pulses. Both end with the same one-face rinse. |
| 5 | Rich and dilute patches turn across three axes while separate ports supply A and B. |

## Reading the controls

On the reference, check for zero exchange through closed ports. Compare histories 4 and 5 under every common future, and futures 1 and 4 after every common history. A passive dye should leave reactive fields and their fluxes unchanged to solver tolerance. Preserve differences in dye-sensitive observations. Report any violation separately from restart error.

A rinse favors dissolution but cannot establish that it occurred. Check for actual mineral loss or recorded dissolution before interpreting that probe. Keep weak, null, and failed cases in the denominator. Report reference disagreement across grids alongside restart discrepancies at each grid. These crossed, correlated cases test particular predictions. They neither supply independent population samples nor establish a minimum information bound for all possible histories.
