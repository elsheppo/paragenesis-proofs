# Offline history viewer

Run `cargo +1.95.0 run --release --locked --offline --example inspect` in this directory. Open `out/index.html` directly. Data and image strips are embedded. The viewer file includes three precomputed records and a presentation layer. The small tape sizes reported by the solver exclude this presentation.

## Fixed views and lineage

* Equal-depth default case. Seeds 20, 57 and 17 are the first seeds with per-fissure fast counts (4,4), (6,6) and (2,2), selected to show contrast. The scientific distribution comparison uses its own sampling plan.
* Orthographic axial cuts at x = 10 µm from each inlet, y from +7.5 to −7.5 µm and z from 0 to 1 µm. One column per lane and 320 coverage samples vertically. Depth is expanded for legibility. Palette in `examples/inspect.rs` uses a square-law approximation to blend coverage. White separators and status markers are diagram annotations.
* Time 500, desktop 1280 × 1000 for all three and 390 × 844 for seed 20. The control also steps through initial, first and final seals before rewinding to the original cuts. The scripts run against local Chrome with Playwright Core. Set `PLAYWRIGHT_CORE` to an installed package path if needed.
* Individual JSON histories and SHA-256 pins are written beside the viewer. Retain an independent copy of the pins to identify a particular realization. The script uses a trusted local build. The file is a schematic display of the planar model. It makes no geological appearance claim.

## Independent blind review

The critic received only these three desktop renders, the mobile render, private Laguna agate color reference `laguna8.jpg` and explicit visual checks. No reference media is included.

First verdict was hold. Ranked defects were disappearing subpixel openings, capitalization of the micrometre unit and missing axis labels, anonymous comparison curves, remote controls on mobile and overly bright orange bands. The revision kept physical coverage intact, marked open lanes separately, corrected capitalization, labeled the graph, moved the controls and muted the palette.

Second verdict was pass for schematic legibility on the identical views. The critic matched the lane counts including openings too small to see. Follow-up suggestions were to darken comparison lines and spell out “Fast lanes”. Both were applied. The browser checks cover interaction separately from the still-image review.

The final rerender passed a third blind check on all four views. The curve labels fit and the comparison lines separate from the grid. The final browser run passed three seed selections, nine event jumps, pixel-identical rewinds, three terminal-volume checks, the mobile width check and the script-error check.
