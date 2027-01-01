# Before formation • prospective test

The reference is the 3D finite-volume law at c8efaf1. [The frozen inputs](evidence/FREEZE.sha256) include source SHA-256 59c181e3f4eaf6c6ae32633c0216cb754166329330165799d969b0c72e3cf812. No change to the chemistry, film, reservoir replacement, geometry, exposure durations, numerical steps or readout scale to suit the algorithm. Obstruction leaves finite diffusivity even at capacity. Pressure-driven flow, crystal shape, perfect occlusion and calibrated geological time are outside this law. The reference at each n is its own target. Refinement holds specimen size fixed.

## Independence

Physics owns the [public drives](examples/skip_ref/drives.rs) (aacce669b3aa755e479af61de6e4014118b0831018cc9bbc402c62a334b01eef), reference and convergence checks. Compression owns the first-pass solver. Mathematics attempts independent proof and refutation. The adversary authors new sealed schedules on its own branch without model access beyond the frozen law. Record the challenge digest and lock the predictor and scorer before opening. The challenge becomes regression data on first use. Exclude calibration on the challenge. Separate Git trees and disclosed hashes support process separation, without cryptographic isolation.

## Primary question

Starting clean with only n, geometry seed and a schedule, predict every pulse's 24 signed bath transfers per species divided by 0.05 and the four specimen means, with solid divided by 0.25. Use zero exchange on reflecting ports. Max absolute error ≤ 0.01 across all 76 numbers **on every pulse**, including the last. No history or specimen table. Known schedule, no interactive continuation guarantee. At every decision a certificate must refer to the prescribed discrete law in real arithmetic or the solver must fall back to the full update. Test roundoff separately. Distinguish analytical bounds from any empirically accepted approximation. Include null, small, large, isolated, simultaneous, switched and long exposures. Keep active deposition, local depletion, closed chemistry and dissolution cases even on failure.

## Cost

Baseline cell steps = n³ times the sum of ceil(duration × (10n²+256)). Include all fallback solves, setup, guard work and any auxiliary transport or verification needed by the predictor. Report mathematical stencil counts separately from measured end-to-end timing. Never call a reduction in cell steps a measured speed improvement. Do not charge independent scoring against the method. Fixed physical experiments on 8³, 16³, 32³, larger as resources permit. Separate savings from shrinking pulse durations or growing domains. Seek a proof for fixed-time refinement even if its constants are impractical. Explicitly distinguish temporal work savings from avoiding spatial allocation. This is a deterministic observable test. It cannot establish total variation for arbitrary observers or the cost of creating all microscopic history.
