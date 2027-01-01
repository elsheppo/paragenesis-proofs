# Convex cells for the 3D reactor

`cells::build([nx,ny,nz], h, jitter, seed)` partitions the closed box from the origin to `[nx,ny,nz] * h`. Site index is `x + nx * (y + ny * z)`. The index locates a generator, while the Voronoi bisectors determine adjacency and the shape of every cell. Only positive-area faces connect cells. An edge or vertex touch carries no flux.

* `Cell::p` is the generator used for orthogonal two-point fluxes. Its location generally differs from the volume centroid.
* `Face::other` identifies the neighboring cell, or is `None` on the six outer box planes. Sum the latter areas for total exposed box area.
* `Face::vertices` contains a cyclic, outward-wound polygon in world coordinates with no repeated closing point. Interior polygons are computed once, then copied in reverse order to the neighbor with a bit-identical area. The ordered parallel gather followed by a serial mirror pass makes output independent of worker scheduling.
* `Face::area` and `Cell::volume` have units of length squared and cubed. Each face contributes a pyramid with height equal to the normal distance from its generator. For an interior face this is half the generator separation. For a box face it is the distance to the corresponding plane.

## Completeness of the neighbor search

One generator is placed in each nominal cube of side h. Its three independent coordinate draws use a counter hash keyed by seed, site and axis. Lattice unit is h/Q with Q = 2²⁰, and the maximum displacement in each coordinate is a = floor(jitter Q), for jitter in [0, 0.45]. This is a stratified set of quantized sites, with no periodic images.

Every point in the box is within R = √3 (Q/2 + a) lattice units of a generator in its own nominal cube. Therefore every point of the cell lies in its generator's radius-R ball. A site farther than 2R cannot contribute a face. Dropping all such constraints at once is safe. If a clipped cell acquired a new point, follow the segment from its generator to that point. The first omitted active bisector would have to meet the true cell, contradicting the distance bound. The construction checks all indices within four steps of the target on each axis. An index difference of five already implies a separation of at least 4.1Q, greater than 2R. The artificial local box of half-size 2Q is also strictly outside R.

## Geometry and precision

Write x in lattice units and r = 2(x − p) relative to site p. The competitor q gives the half-space `n · r ≤ b`, with `n = q − p` and `b = |n|²`. For each candidate face, project onto the two axes perpendicular to the largest component of its normal, then clip its starting rectangle against the other half-spaces. Each new vertex is the intersection of three original planes. Integer Cramer determinants give a common positive denominator and three integer numerators. Every side test is exact for these quantized generators. Coplanar ties are retained on the boundary, and a polygon with no strictly interior vertex on a new half-space is discarded as a zero-area contact.

For all retained planes, each normal component is at most 4Q in magnitude and the right hand side is at most 12Q². Cross products fit in 32Q² per component, determinants in 384Q³ and numerators in 1152Q⁴. A side predicate is bounded by 18432Q⁵, below 2¹¹⁵. Local cross products fit in signed 64-bit integers. Predicates and translation to the global numerator fit in signed 128-bit integers for the supported axis counts up to 2³¹−1. The conversion to binary64 performs integer nearest-even division before applying h/Q, so different unreduced fractions for a shared vertex round identically.

The face area is evaluated before rounding the vertices. For a triangle fan A,B,C on plane P, write eB for the incoming edge plane at B and eC for the incoming edge plane at C. With R(e,x) the signed plane residual nₑ · x − bₑ in r coordinates, the triangle area in world units is

```text
½ (h/(2Q))² |nP| |R(eB,C) R(eC,A)| / |det(nP, nB, nC)|.
```

To see this, BC runs along nP × nC. Its length is the residual of C at eB times the norm of that cross product divided by the determinant magnitude. The perpendicular altitude from A to BC is the residual at eC times |nP| divided by the same cross-product norm. The factors cancel. Both residual numerators are computed exactly, then the positive factors are converted to floating point. There is no area threshold.

Very thin polygons can have distinct rational vertices that coincide after conversion to world coordinates. The solver still retains their positive areas. A visualizer should skip zero-area triangles when normalizing cross products and use the generator displacement for a reliable interior normal. The topology applies to the dyadic sites. Areas and volumes are floating-point measurements. Use ordinary representable length scales, as extreme h can underflow or overflow these measurements. This is a fixed 3D spatial discretization. The benchmark does not establish continuum convergence.

## Checks and observed cost

```sh
cargo +1.95.0 test --release --locked --offline --lib cells:: -- --include-ignored --nocapture --test-threads=1
```

Seven tests check a regular cuboid control, total volume and exterior area, oriented area closure, recovery of the gradient of x − 2y + 3z by surface integration, reversed edge pairing, exact replay with one and five workers, all vertex inequalities against the full generator set, and ownership of 2,048 random points against brute nearest-site queries. The one-quantum jitter control reproduced a failure in an earlier world-coordinate area calculation. Computing rational residuals fixed the failure and preserved a face of area 1.71 × 10⁻⁴⁸ at h = 1.7. A 128-seed pressure sweep covering 23,040 cells, h from 10⁻⁶ to 10⁴ and jitter from 1/Q to 0.45 retained areas down to 4.61 × 10⁻⁵⁵ h².

One release run on 14 Rayon workers measured construction alone, including reciprocal polygons. The two throughput cases used seed 354329 and h = 1.

| Sites | Jitter | Construction | Directed faces including exterior | Max component of area closure / h² | Relative box volume error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20,000 | 0.30 | 0.056 s | 294,142 | 8.33 × 10⁻¹⁶ | 3.0 × 10⁻¹⁵ |
| 100,000 | 0.45 | 0.425 s | 1,504,369 | 1.22 × 10⁻¹⁵ | 1.37 × 10⁻¹⁴ |
