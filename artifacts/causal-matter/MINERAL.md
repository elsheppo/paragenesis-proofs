# A finite-bath experiment on reactive diffusion

Can a specimen retain the effects of unequal chemical exposures after the
baths are removed? The [reference solver](src/mineral.rs) evolves two
dissolved components, an immobile mineral and an independent tracer. A
pulse ends with a measurable change in each bath. Subsequent exposure
can reveal a changed transport path even when little more solid forms.

## Physical motivation and limits

[Chagneau et al. (2015)](https://doi.org/10.1186/s12932-015-0027-z)
studied opposed reactant feeds, a celestite front and tracer passage
through a sand column. [Lönartz et al. (2023)](https://doi.org/10.1029/2023WR034722)
observed diffusion through mineral microporosity after clogging, local
dissolution and large changes in diffusivity. These observations motivate
a finite residual transport coefficient and reversible deposition.
[Hayek et al. (2011)](https://doi.org/10.1029/2010WR010321) analyze
a related continuum reaction with porosity feedback under different
storage and boundary assumptions.

This experiment uses a synthetic material. The rate constants, channel
geometry and constitutive curves below are modeling choices. The bulk
water storage stays fixed, as an approximation to deposits that constrict
pore throats with little effect on the liquid volume. The model omits
pressure flow, volume displacement, nucleation delay, ion activities and
separate diffusivities for different species. Its clogging variable
measures obstruction. Even at maximum obstruction the matrix conducts.
There is no calibration to a specific mineral, physical time in days or
measured rock.

## Fixed specimen and chemistry

Use a cube of side L, a maximum diffusivity D₀ and a reference dissolved
concentration C₀. The units of length, time, concentration and inventory
are L, L²/D₀, C₀ and C₀L³ respectively. All values below are dimensionless.
The domain is the unit cube at every mesh size. Initially a = b = t = m = 0,
with a and b dissolved reactants, t the dissolved tracer and m the solid,
all per bulk volume. Time is denoted by τ.

The function `substrate(seed, [x,y,z])` defines the open diffusivity g
at any physical point. Two x-directed channels at (y,z) = (0.25,0.35)
and (0.75,0.65) meet two transverse links at x = 0.25 and 0.75 along
z = 0.2 + 0.6y. Two z-directed bores at those x coordinates cross the
links at y = 0.5. The channels make a loop, with further exchange through
a conducting background. A fixed smooth warp varies the geometry with
the seed. In each coordinate u, the displacement is 4u(1−u) times an
affine function of the other two centered coordinates in [−1,1]. Its
three coefficients lie in [−0.03,0.03]. Each displacement has Jacobian
row sum in absolute value at most 0.48, preserving the channel topology.
If r is the transverse offset from a channel in the warped coordinates,
its profile is 1/(1 + (r/0.12)⁴). The union gives g = 1 − 0.85 times
the product of the six profile complements. The seed affects geometry
only. Flow down a concentration gradient need not circulate around a loop.

For the reversible reaction A + B ⇌ M let f = m/0.25 and e = ab − 0.0225.
The law throughout the body is

```text
D = g [0.01 + 0.99 (1−f)³]
R = 32 [max(e,0) (1−f) − max(−e,0) f]

∂a/∂τ = div(D grad a) − R
∂b/∂τ = div(D grad b) − R
∂t/∂τ = div(D grad t)
∂m/∂τ = R
```

Precipitation consumes equal amounts of A and B. Dissolution releases
both, with the available solid limiting the rate. The tracer has no
chemical effect. Changes in integrated a+m, b+m and t must match their
respective net inward boundary transfers.

## Finite boundary conditions

Each face has four equal square patches. For patch p, p/4 rounded down
selects −x, +x, −y, +y, −z, +z in that order. The low two bits select
the upper halves of the transverse coordinates, bit 0 for the first and
bit 1 for the second in x, y, z order. Each patch either reflects
(`None`) or connects to its own well-mixed bath of volume 0.05. Baths are
nonreacting on the timescale of an exposure. For each component u and
bath concentration w, the inward flux density at the surface is
8(w − u). The bath loses that same flux integrated over its patch.
Only the exterior exchanges material. Initial bath concentrations are
independently in [0,1]. One exposure lasts in (0,1] and removes the
baths at its end. Each subsequent pulse supplies its own specified baths.
Changing the number of bath replacements changes the physical input.

## Discretization and bounds

An even n ≥ 4 puts all quadrant boundaries on cell edges. For h = 1/n,
the cell centers are at h(i+½) on each axis. An interior face uses the
harmonic mean of its two D values divided by h as the transfer coefficient.
The boundary coefficient is 1/(1/8 + h/(2D)), with film and half-cell
resistances in series. The solver computes each transfer once, using old
concentrations and diffusivities. It applies all transfers simultaneously
to cells and baths, then advances the local reaction by forward Euler.
This first-order splitting has no reaction during a bath transfer.

For duration Δτ, use ceil(Δτ (10n² + 256)) equal substeps, optionally
multiplied by an integer for temporal refinement. The timestep δ is then
at most 1/(10n² + 256).

* Transport is a convex averaging step. Interior faces contribute at
  most n² to the outgoing rate per cell face. At most three replacements
  by boundary faces contribute at most 2n² each, giving a total ≤ 9n².
  A bath has rate ≤ 8 × 0.25 / 0.05 = 40. All diagonal weights stay positive.
* Reaction preserves a−b, so |a−b| ≤ 1 for reachable states. For a
  reaction extent r taking (a,b) to equilibrium with nonnegative
  concentrations, ab − 0.0225 = r(a+b−r), and r ≥ −0.15. The numerical
  extent is a fraction of r bounded above by δ × 32 × (a+b+0.15).
  Even on the wider checkpoint range a,b ≤ 1.3 this is below 0.22.
  The equilibrium concentrations are at most
  (1 + √(1+4×0.0225))/2 &lt; 1.023 for reachable states. The same bound
  with 1 replaced by 1.25 in the concentration difference is below 1.3.
  These bounds close by induction from the initial state and bath inputs.
* Precipitation consumes at most δ × 32 × 1.3² / 0.25 of the remaining
  capacity. Dissolution consumes at most δ × 32 × 0.0225 / 0.25 of the
  available mineral. Both are below one even at n = 4. Thus 0 ≤ m ≤ 0.25.
  The mass balances hold up to floating point roundoff without clipping.

## State, replay and cost

```rust
use causal_matter::mineral::{Model, Pulse, Water};
let model = Model::new(8, 73);
let mut cells = model.initial();
let mut feed = Pulse::default(); // duration 0.06, all patches reflecting
feed.baths[0] = Some(Water { a: 1.0, b: 0.0, t: 0.0 });
model.advance(&mut cells, &feed);
let checkpoint = cells.clone();
let mut continuation = checkpoint.clone();
let report = Model::new(8, 73).advance(&mut continuation, &Pulse::default());
assert_eq!(report.inventory, model.inventory(&continuation));
```

At a pulse boundary save n, seed and all four f64 values `a,b,t,m` of
each cell in x + n(y + nz) order. Keep the law version and exact future
pulse sequence fixed for replay. No past bath data or elapsed time enters
the next pulse. Mid-pulse replay would also need bath contents and the
remaining integration schedule. Preserve the field bits to reproduce
the same run on the same build. Checkpoints must have n³ cells,
a,b in [0,1.3], |a−b| ≤ 1.25, t in [0,1] and m in [0,0.25]. The difference
and tracer limits allow 10⁻¹² roundoff slack. The API panics on malformed
input before modifying the specimen.

`Report.flux[p]` gives integrated amounts, positive into the specimen.
`spent[p]` is the final bath concentration, `inventory` gives final
volume integrals, and `substeps` counts the numerical steps. A checkpoint
needs 32n³ bytes of scalar fields. Model, checkpoint and temporary vectors
during a pulse total 72n³ + 48n² bytes on a 64-bit machine, excluding
allocator and stack overhead. A pulse costs O(n³ × substeps) work.
`advance_refined(cells, pulse, factor)` increases substeps without
replacing baths or changing physical times.

## Reproduction and observations

Run from this crate with Rust 1.95.0.

```sh
cargo +1.95.0 test --release --locked --offline --lib mineral::
cargo +1.95.0 run --release --locked --offline --example mineral
```

The tests independently check all 24 single-step boundary footprints,
pointwise geometry under refinement, finite bath conservation, exact
restart, rejection of invalid feeds and release from maximum obstruction.
They also check a reflecting homogeneous cube with an initial tracer
mode cos(πx)cos(2πy)cos(πz). The multiplier is exp(−6π²τ) in the continuum.
At τ = 0.02, with amplitude 0.5 and offset 0.5, maximum errors at
8³, 16³ and 32³ were 9.74×10⁻⁴, 1.30×10⁻⁴ and 7.38×10⁻⁵.
The discrete eigenmode agreed within 2×10⁻¹². For a uniform closed batch
starting at a = b = 0.25 and m = 0, the exact variable y = 1/a² satisfies
y′ = (64/0.25)(1 − 0.0225y). At τ = 0.06 the concentration error fell from
5.75×10⁻⁴ to 7.08×10⁻⁵ over three timestep halvings.

The [fixed experiment](examples/mineral.rs) uses seed 73 and eight
0.06 exposures. The −x and +x baths supply A at 0.95 and B at 1.
The −y and +y baths supply B at 0.9 and A at 0.8, exchanging positions
after the fourth exposure. On −z the lower x half supplies A at 0.5 and
the upper half B at 0.6. The +z face reflects. Other concentrations
start at zero in every bath.

Two continuations start independently from the resulting checkpoint.
The tracer test places a = b = 0.15 on both x faces and labels only −x
with t = 1 for three 0.06 pulses, reflecting elsewhere. The receiver
measurement is the total tracer collected on +x. The wash uses pure water
on all faces for twelve 0.06 pulses.

| Mesh | Solid at 0.48 | Volume with f ≥ 0.8 | Tracer admitted | Tracer collected | Solid after wash |
|---|---:|---:|---:|---:|---:|
| 8³ | 0.119240 | 15.82% | 0.108305 | 1.11×10⁻⁷ | 0.094295 |
| 16³ | 0.114325 | 13.70% | 0.118908 | 1.76×10⁻⁸ | 0.069729 |
| 32³ | 0.112635 | 12.11% | 0.122381 | 1.04×10⁻⁸ | 0.054777 |

The 80% mark is a reporting convention only. All three meshes reached
local D/g below 0.011. At 32³ the clean control admitted 0.191575 tracer
and delivered 8.84×10⁻⁴ to the receiver. Both materials followed the coupled law
during their probes. The wash reduced total solid at each resolution.
Formation imbalances were below 2×10⁻¹⁵ in this run.

At 8³, successive timestep halvings reduced the integrated absolute
difference in final a,b,m from 0.0016855 to 0.0008393. Summed absolute
differences in individual patch transfers over all formation pulses fell
from 0.0026835 to 0.0013343. Across the three meshes using each mesh's
default timestep, the corresponding differences fell from 0.03878 to
0.02159 and 0.05847 to 0.03682. Fields were block-averaged to the
coarser mesh before comparison. These are successive differences, with
both space and time refined. Receiver breakthrough and washed solid
remain particularly mesh-sensitive. The data support attenuation and
dissolution, with substantial uncertainty in their continuum magnitudes.
