# Equal inventory at a fixed exposure duration

The [one-step proof](REACH.md) alone says little about refinement. The experiment here uses a common physical duration T for the finite-bath chemical write and the tracer read. Only the numerical substeps change.

**Two results.** For almost every common pair of duration and relative rest step, every even mesh of side at least four supports a reachable patch of dimension 23. Within each mesh the preparations share exactly the same retained chemical totals. Neither the patch nor its common budget is required to coincide across meshes. The exceptional set may depend on the chosen family of substrates. Separately the [interval computation](examples/reach/duration.rs) checks the actual T = 0.06 on the [first four meshes](evidence/duration.tsv) and on [64³](evidence/duration64.tsv). Neither result requires independence of the deposit in adjacent cells. Both are finite volume statements. Thresholds for the size of the patch and the distinguishable error may depend on the mesh.

## What is being counted

Use s=a=b and S=0.15. First warm from clean with repeated all-S baths. Write by adding an independent small positive increment uₚ to S in each of the 24 baths. At the end discard all baths, close the specimen, let it relax, then read it by attaching fresh all-S baths with unit tracer everywhere. The data are their 24 final tracer concentrations. A smaller number of reads, a different cost model, measurement noise or unknown chemistry is a different question.

Work on a positive box of small u, first starting at ideal saturation with zero solid. During the write the linear response to nonnegative changes uses the precipitation branch. The write derivatives give liquid excess e and mineral m just after the baths are removed. Use d for the repeated *numerical step duration* during closed rest here. Put γ=9.6 and let L be the clean reflecting Laplacian. The derivative of the limiting deposit is

~~~text
m + C(d)e,     C(d)=(I−dL)[I+(1/γ−d)L]⁻¹.
~~~

Indeed the first closed step transports before reacting and then the geometric series in REACH applies. At limiting equilibrium the probe chemistry remains at S. The tracer read is the ordinary finite-time diffusion map differentiated through the limiting conductances. In what follows J is the 24-by-24 Jacobian of spent tracer at zero write increment, evaluated by continuation from this positive sector.

### From rank to equal-inventory dimension

If J has full rank, choose a small compact positive box as in REACH. The uniform convergence of first variations through relaxation is unchanged by the finite multistep write and probe. The initially warmed state is strictly below saturation until a positive signal arrives. At the ideal start the signal is strictly positive at each reached cell after transport. The same finite-prefix strict-sign argument applies to the multistep write, including the boundary baths. After all cells have positive excess, a saturated probe cannot change the sign. The smooth extension is legitimate at the limiting zero excess. Thus a finite warm-up and a sufficiently small positive box give a uniform lower Lipschitz constant for the response even after arbitrarily long waits, measured for the same wait on a pair of histories.

For multiple steps the increment of retained mass is generally **not linear** in the doses. The derivative of the specimen inventory U with respect to each dose at the ideal start is strictly positive. The first step has positive inflow, subsequent linearized liquid steps have nonnegative weights and a positive diagonal, and the first deposit remains in the body to first order. These strict inequalities persist on a sufficiently small box after finite warm-up. Force the actual inventory to equal its value at the box center. The implicit function theorem solves for one dose as a smooth function of the other 23 locally. Restrict to a compact graph above a small closed ball in those coordinates. There is no feedback device in this physics. The level set selects a family of predetermined experiments.

U lies strictly between S and S+0.25. Both reagent totals equal U by symmetry, and tracer is absent before the probe. The limiting dissolved concentrations are S, the limiting mineral mean is U−S, and the observations distinguish the graph coordinates. Apply the chord and packing argument in REACH. Worst-case memory for this family and this read is **23 log₂(1/ε) + O(1)** bits as ε tends to zero. The statement concerns a local parameter family. It does not limit the information in arbitrary histories to 23 numbers.

## A common timing exists for all meshes

Fix any even n and integer step counts k,l ≥ 1 for the write and probe. Take write and probe steps T/k and T/l. For the closed steps take d=λ/(10n²+256), with 0<λ<1. Restrict all steps to the stability range. For T in (0,1), consider the two variables T and λ jointly. For fixed k,l, J is rational in these variables. At the uniform base state, finite write and probe derivatives are polynomials in step lengths. The only inversion in the infinite rest derivative is C(d).

To see that det J is not the zero rational function, use a formal limit in d. This step only tests a polynomial identity. No simulation takes a large unstable step. On the constant mode C(d) is 1. On a positive eigenvalue μ its multiplier (1−dμ)/(1+μ/γ−dμ) tends to 1 at infinity. Now expand the limiting rational expression about T=0. With Rᵢₚ equal to the boundary coefficient Kᵢ on incident patches and zero elsewhere, e=T R u/h + O(T²), m=O(T²) at first order in u. The probe derivative in this limit gives

~~~text
J = T² (h / 0.05) Rᵀ diag(W) R + O(T³).
~~~

The sign is positive for spent concentrations. The per-cell weight W is strictly positive and defined in REACH. The columns of R are independent since each patch has a private face cell. Thus the coefficient is invertible. Clearing denominators leaves a nonzero polynomial. Its zeros have planar measure zero, as follows by slicing into univariate polynomials. The union over countably many meshes and step counts still has measure zero. This includes the default counts and any legal integer refinements. Arbitrary geometry values may be fixed in advance at each mesh. This is an almost-everywhere result in timing, with no randomness required inside the rock.

The argument works with p independent bath patches if each has a private cell, the same film law, and legal positive steps. Changing positive bath volumes left-scales the leading matrix by an invertible diagonal. This gives p−1 dimensions at fixed budget. This extension explicitly changes the number of controlled and observable patches. This gives no lower bound growing with the number of cells for the fixed 24-patch instrument.

## Enclosure at T = 3/50

The Rust certificate sets k=l=ceil((3/50)(10n²+256)) and d=T/k. These settings are fixed in advance and need not avoid a null set by assumption. Constants in the equations are real decimal values with sampled binary64 g held exactly. On each step:

1. Advance the write tangent by a nonnegative stencil on cells and finite baths, then on cells transfer the fraction γd into the solid. The current derivative of D multiplies a zero base gradient during this write.
2. Enclose C(d)e by forming the reflecting step and verifying an approximate elliptic inverse with the same maximum residual bound as in REACH. Add the write deposit. Independently require positive total derivative and overlap with the inventory lost by the spent baths.
3. Advance the base tracer and its tangent by the product rule. For an interior edge ij the negative logarithmic derivative in a mineral direction b is 11.88(gⱼbᵢ+gᵢbⱼ)/(gᵢ+gⱼ). For a boundary link it is Wᵢbᵢ. Use both signs of every exchange with the correct volume ratio. Enclose the 24 terminal bath derivatives.
4. Take the symmetric part of the interval matrix and certify a positive lower shift by interval elimination. The shift column uses round-trip binary64. Width and retained derivative summaries are rounded for reporting.

The timing proof and the interval enclosure certify the derivative used in the local argument. They do not enclose an entire nonlinear preparation computed in floating point. In particular, full rank as precision increases does not imply that practical errors of 1% require 23 bits, or that a common bound survives a continuum limit.

**Independent stencil check.** In the ordinary nonlinear Rust simulator on 4³, start at ideal equilibrium, add 0.0001 to both reactants in a single bath, close for 100 pulses, then apply the saturated tracer probe. Use a fresh baseline, repeat at half amplitude and extrapolate the one-sided differences. The largest absolute difference between these 576 slopes and the interval centers was 1.20e−9 or less. This checks signs, indexing and the forward map. Interval inclusion comes from the residual and outward arithmetic.
