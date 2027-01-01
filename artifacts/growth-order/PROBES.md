# Can four chords tell whether a material edit survived?

[Formal result](TRANSITION.md) · [Test implementation](rust-complements/probes.rs) · [Fixture](rust-complements/complementary_growth.json) · [Decoder proof](../../lean/growth-order/GrowthOrder/Decoder.lean)

**Yes, on these six known stacks.** Four readings were enough to recover all seven binary layer labels on every tested direction when the choice of rays accounted for a small common outward displacement. The same optimization using the nominal spherical radii made mistakes. The result gives us a small regression test for whether the geometry still preserves differences between material assignments.

## The surprise

At a tangent, a tiny change of radius can produce a large change in the length of material crossed. That helps detection when the surface is where we expect it. It also makes the measurement sensitive to errors in that expectation.

[The chronology](rust-complements/probes.rs) adds relief times $\min(r/0.22,1.35)$ at every front. Here every radius is large enough for the multiplier to equal 1.35. The [unattached field](rust-complements/probes.rs) also has a relatively large common outward displacement. We tested a round **+0.050 mm** correction to all eight radii used to score candidate positions. This correction was suggested by inspection of the fixture after the first two experiments. It leaves the engine, the measured geometry and the candidate positions untouched. It is an exploratory control specific to this field.

At the final 96 views of six stacks, each of the 128 labelings gave one four-component measurement vector. The decoder knows the stack and four offsets. It uses one table of predictions for the whole stack, with no access to the test direction. Values below are for 8,192 integration steps. Each row has 12,288 decisions.

| Choice of the four offsets | Worst same-view separation (mm) | Median separation (mm) | Wrong | Tied | Smallest decoder gap (mm) |
|---|---:|---:|---:|---:|---:|
| Uniform radius | 0.0016 | 0.2212 | 32 | 0 | −0.1027 |
| Uniform squared depth | 0.0016 | 0.2381 | 32 | 0 | −0.1152 |
| Cubic squared depth | 0.0000 | 0.0794 | 480 | 1,688 | −0.1176 |
| Best on nominal spheres | 0.0056 | 0.1490 | 291 | 78 | −0.0769 |
| Best over eight calibration angles | 0.2087 | 0.3617 | 24 | 0 | −0.0576 |
| Best on spheres shifted outward 0.050 mm | **0.2328** | **0.3851** | **0** | **0** | **+0.0733** |

The fifth row is the warning. Two labelings can be well separated **at every individual angle tested**, yet a change of angle can make one reading resemble a different label's stored prediction. The last column measures this second problem. For these data it is a better test of whether the readout is useful.

## Two different distances

For a given stack and angle, let $L_{ij}$ be the length of layer $j$ crossed by chord $i$. For a seven-bit label vector $b$, the four lengths in material A are $x_b=Lb$. The same-view score is

$$s(L)=\min_{b\ne d}\max_i |(L(b-d))_i|.$$

For the decoder, take the mean of the eight calibration matrices, giving $\bar L$. For each test readout $x_b$, select the closest $\bar Ld$ in maximum absolute difference. The gap for that readout is

$$g_b=\min_{d\ne b}\|x_b-\bar Ld\|_\infty-\|x_b-\bar Lb\|_\infty.$$

A correct template wins strictly when $g_b>0$. [Lean proves](../../lean/growth-order/GrowthOrder/Decoder.lean) that an extra error of less than $g_b/2$ on every chord preserves the choice. For the shifted design on the final 96 views, the smallest gap at 4,096 steps was 0.0749 mm and at 8,192 steps was 0.0733 mm. On the entire 168-view set the smallest observed gap at either resolution was about 0.0318 mm. For these computed readings a further perturbation of 0.015 mm per channel fits inside that bound. This is an error in **integrated path length**. The grid discretization, engine and measured values are numerical inputs outside the Lean proof.

## Reproduce the test

Run from the study directory in the worktree. The first test runs by default in the Rust suite. It checks 512 decisions for the first stack. The second test prints the full comparison.

~~~sh
# Run inside a checkout containing the companion Rust engine test module:
# (archived source copy: rust-complements/probes.rs)
cargo test --release --locked --offline --lib four_chords_identify_fixture_labels
cargo test --release --locked --offline --lib four_chord_audit -- --ignored --nocapture
~~~

- Use the two radius histories of three separated grains in [the complementary growth study](COMPLEMENTS.md). Bind the seed, seven bands and common 0.12 mm skin to the existing field. Only the seven interior layers change labels. The fixture models a material edit with fixed geometry. It does not rerun the growth physics for each label vector.
- The three controls use $t=j/4$ for $j=1,\ldots,4$. Interpolate linearly from outer to seed radius in the first. In the second and third use $p^2=(1-u)R^2+uR_0^2$ with $u=t$ or $u=t^3$.
- For each stack use all control positions, the seven inner tangencies and $u=1/16,\ldots,16/16$. Removing duplicates gives 27 candidates. Exhaust all 17,550 four-site subsets. The spherical predictions use differences of full chords. For a calibrated plan maximize the worst score across the eight angles. Every optimization uses 1,093 ternary differences up to sign. Direct enumeration checks the 8,128 unordered pairs when evaluating the selected plans.
- Measure straight parallel chords along the $z$ axis over $[-3.3,3.3]$ mm. Count midpoint samples owned by events 1 through 7 in the real 3D field. Form every plan's template table with 2,048 samples per chord at eight angles $45^\circ j$. Use full four-chord lengths at test time. Count a numerical tie if the gap magnitude is at most $10^{-10}$ mm.
- The first 24 views use $22.5^\circ+90^\circ j$ per stack. These revealed the problem with nominal tangents. At the next 48 views, $11.25^\circ+45^\circ j$, calibration beat the three controls in 44 views at both sample counts. The final 96 views, $8.4375^\circ+22.5^\circ j$, were added with the common-shift control. All three sets exclude calibration angles. The shift had zero errors and ties on all three sets at both resolutions. These are repeated directions on the same six stacks.
- Output vectors follow the table order. The three win counts compare each optimized plan to the best of the three controls in each view. Runtime includes exhaustive search, calibration, and a deliberately slow integration reference. Four is the number of readout chords **after** setup. Each stored table needs calibration, even for the shifted plan.

The [full theorem](TRANSITION.md) concerns preselected offsets for unknown switch locations and a common growth clock. Here knowing the layer boundaries restricts the possibilities to 128 words. Four rays on this finite set do not conflict with the continuous-history bounds. The cubic rule for two switches with a quadratic clock has no general guarantee for this test. Neither experiment determines how to march along a single path, how a pixel should look or whether this correction will transfer to other grains.
