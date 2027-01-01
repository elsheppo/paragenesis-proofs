# Finite-volume reference for a flat reactive slit

The validation problem is a rectangular slit of length `L` and width `w`. The port concentrations are 1 on the left and 0 on the right. The two long walls obey `-∂c/∂n = c/ell` with outward normal and reaction length `ell = D/k`. Extrusion with reflecting ends and depth-independent port data gives the same solution at every depth. Fluxes below use unit depth and `D = 1`. This case checks transport for a frozen geometry. It leaves spatially varying depth, rough walls, motion and seal prediction untested.

## API

```rust
use causal_matter::reference::{refined, solve};

let discrete = solve(30.0, 15.0, 2.0, 256);
let estimate = refined(30.0, 15.0, 2.0, 256);
```

Use consistent length units. Supply positive finite `L`, `w`, and positive `ell`. Use `f64::INFINITY` for insulating walls. Handle geometric closure separately. At `ell = 0` incompatible Dirichlet values at the inlet corners make integrated uptake singular.

* `solve(L, w, ell, n)` solves the discrete cell balances with even `n >= 2` across the width.
* `refined(L, w, ell, n)` combines solutions on three grids as `(F(n/2) - 8 F(n) + 16 F(2n))/9`. Use a positive multiple of four. This extrapolation cancels error terms proportional to h² and h² log(h) when present. Mixed wall and port corners slow convergence of the inlet and wall fluxes.
* `g` is transmitted current, `a` is port loss, and `inlet` is incoming current. With currents positive into the slit, the port matrix is `[[g+a, -g], [-g, g+a]]`.
* `center` averages the four central cells. `mean_wall` averages concentration over one reacting face along the full length. `wall` sums Robin flux on both walls independently of the port currents. For finite reaction length, `wall = 2 L mean_wall / ell = a`.

For the range checked below, start with `refined(..., 256)` for table generation and `refined(..., 2048)` for spot checks. Repeat with a doubled resolution for tighter tolerances. Interpolation error requires a separate check.

## Calculation

The cell counts are `Ny = n` and `Nx = n ceil(L/w)`, with `dx = L/Nx` and `dy = w/Ny`. Internal conductances are `dy/dx` and `dx/dy`. Port conductance is `2 dy/dx` per face. Each Robin face has conductance `dx/(ell + dy/2)` from the half cell and the reaction in series.

The solver diagonalizes the discrete transverse tridiagonal operator. Symmetric forcing excites only the even transverse modes. The Robin ghost value equals the adjacent cell value times `(1 - eta)/(1 + eta)`. Substitution in the five-point balance gives the following equations, using zero-based indices.

```text
eta     = dy/(2 ell)
z       = (m π + δ)/Ny,   m = 0, ..., Ny/2 - 1
tan(δ) tan(z) = eta,      0 < δ < π/2
v[j]    = cos((2j + 1 - Ny) z)
p       = sum(v)   = (-1)^m sin(δ)/sin(z)
q       = sum(v²)  = Ny/2 + sin(2δ)/(2 sin(2z))
γ       = 2 asinh(dx sin(z)/dy)
u       = Nx γ
c[i,j]  = sum_m (p/q) v[j] sinh((Nx - i - 1/2) γ)/(sinh(u) cosh(γ/2))
```

Summing discrete face differences gives the contributions below. The wall sum uses the row of cells next to a wall and the half-cell correction.

```text
F          = (dy/dx) 2 tanh(γ/2) p²/q
g_m        = F / sinh(u)
inlet_m    = F / tanh(u)
a_m        = F tanh(u/2)
mean_wall_m = (p/q) v[Ny-1] tanh(u/2) / (Nx sinh(γ) (1 + eta))
```

The implementation uses safeguarded Newton iterations for δ and decaying exponentials for large u. The summed solution costs O(n) time and O(1) extra memory, even when the aspect ratio makes a full grid expensive. A small explicit relaxation in the tests checks the algebra directly.

## Reproduce

```sh
cargo +1.95.0 test --release --locked --offline --lib reference:: -- --nocapture
cargo +1.95.0 run --release --locked --offline --example reference
```

For `L = 30 µm`, `w = 15 µm`, the extrapolated estimates at `n = 2048` are

| ell (µm) | g | a | center | mean_wall |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 0.03141937642 | 2.973959500 | 0.09989842383 | 0.09913198332 |
| 15 | 0.1917518489 | 1.155591948 | 0.2698319407 | 0.2888979869 |
| 100 | 0.4142547824 | 0.2679055648 | 0.4400780674 | 0.4465092746 |

For `ell = 2 µm` the raw finite-volume estimates of `a` at `n = 32, 128, 512, 2048, 8192` were 2.93823114, 2.97025079, 2.97363328, 2.97393319 and 2.97395749. Each grid balanced to within 3e-15 even while its corner error was substantial.

At the same three reaction lengths and widths 0.001, 0.01, 0.1, 1, 5, 9.9, 10.01, 14.99 and 15 µm, the largest absolute differences between `refined` at 256 and 2048 were 7.65e-12 for `g`, 2.50e-7 for `a`, 3.75e-11 for `center` and 8.32e-9 for `mean_wall`. Maximum absolute imbalance `|inlet - g - wall|` was 5.11e-15. The discrete solver agreed with explicit cell relaxation on five small grids within 1.36e-13. These are empirical checks on the sampled cases.

At `w = 0.001 µm`, `ell = 2 µm`, the slit remains open even though `g` underflows to zero in binary64. Its center concentration is approximately 1.01e-206. At the same width, `g` is 8.32e-153 for `ell = 15 µm` and 4.84e-61 for `ell = 100 µm`. Use a separate geometric criterion for closure. Absolute tolerances alone give little information about relative accuracy in this tail.

One local single-thread release run evaluating 3,000 entries (1,000 logarithmically spaced widths at each reaction length) took 30 ms at `n = 64`, 103 ms at 256 and 375 ms at 1024. These times include extrapolation and exclude compilation.

## Moving slits in two bundles

`Oracle::new(case, 256, 512)` builds transport tables once. Pass `run([&flags_a, &flags_b], 2.0)` one flag per lane in each bundle and the maximum timestep. A true flag selects fast kinetics after the aperture reaches `case.switch`. An absent bundle uses an empty slice.

Every lane has its own aperture and contributes its own share of depth. The reservoirs couple all active lanes. Let `A` and `G` be the sums of `a` and `g` weighted by lane depth. Given supply `s` and sink `b`, each Runge–Kutta stage solves

```text
(s + A + G) ca - G cb = s
-G ca + (b + A + G) cb = 0
```

The model spreads the wall uptake uniformly over length L in each lane. For width w, the rate is `dw/dt = -a(w) (ca + cb)/L`. In physical time the regular variable `r = sqrt(w)` obeys `dr/dt = -q(r) (ca + cb)/(2L)` with `q(r) = a(r²)/r`. In a narrow slit, integrating the balance across the width gives the leading equation `w c'' = 2 c/ell`. The inlet attenuation length approaches `sqrt(w ell/2)`, so the limiting value `q(0) = sqrt(2/ell)` is finite. At a seal the lane leaves the fluid solve.

The tables use local cubic interpolation of `g` and `q` at evenly spaced r. Separate tables for the initial, fast and slow laws avoid interpolating through a switch. Physical-time RK4 advances the individual lanes together. A bracketed root search shortens any step crossing a switch or seal to the first event, with a 1e-11 tolerance in estimated time. Simultaneous events are applied together. Steps also end at 100, 250 and 500 to integrate sink uptake in four separate time windows. The code integrates `feed = ∫s(1-ca) dt` and `b = ∫b cb dt` separately, so `feed - b - case.volume()` checks the final budget independently.

`first` and `end` are the earliest and latest physical seal times. The four `seals` entries are fast then slow for each bundle in order, with zero marking absent types. Lanes of the same type in one bundle see identical forcing. Counting 4,096 assignments therefore does not give 4,096 different physical histories. With eight lanes in each bundle there are only 81 fast-count pairs.

```sh
cargo +1.95.0 test --release --locked --offline --lib oracle:: -- --include-ignored --test-threads=1 --nocapture
```

On the default case, `n = 256` and 512 samples per table gave a 135 ms build and a 411 ms single-thread run for 4,096 deterministic assignments at maximum step 2. The largest absolute final budget residual was 1.60e-8 or less against volume 810. Across all 81 count pairs, changing `(n, nodes, dt)` from `(256, 512, 1)` to `(512, 1024, 0.5)` changed every reported scalar by at most 2.65e-7 in its own units. At fixed `n = 128` on the five-fast, two-fast assignment, increasing nodes from 128 to 512 at step 1 changed outputs by at most 7.00e-8. With 256 nodes, reducing the step from 2 to 0.125 changed outputs by at most 1.44e-9.

This moving reference tests the flat, uniformly narrowing lane model with prescribed kinetic choices. It assumes well-mixed reservoirs and instantaneous steady diffusion at each stage. A locally advancing dendritic front, cross-lane diffusion and a physical mechanism for selecting the kinetic branch remain outside the model.
