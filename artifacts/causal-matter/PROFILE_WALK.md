# Independent walks on a growing slit profile

The strongest check was a point **14.65 nm from the inlet**. The original boundary-element calculation gave 0.66319525. A local walk on the same polygon gave **0.66100095 ± 0.00001933** (one sampling standard error). Refining boundary elements on that fixed geometry and keeping both reservoir values fixed brought the result to **0.66099537**. The gap fell from 0.00219430 to 0.00000558.

The [nonplanar experiment](NONPLANAR.md) supplies the two polygonal walls and reservoir concentrations at time 12, seed 0. It also supplies comparison values. The walk reads only the vertices, reaction length and reservoir values to calculate a new harmonic field at any chosen point. It uses no boundary influence matrix, supplied trace or fluid grid. This checks the spatial boundary solve at one evolved state. The geometry and reservoirs still came from the growth simulation.

## Reproduction

Run from the crate directory. The two exports are needed only if absent.

```sh
mkdir -p out
cargo +1.95.0 run --release --offline --example nonplanar -- --profile 256 > out/nonplanar-profile.tsv
cargo +1.95.0 run --release --offline --example nonplanar -- --profile 128 > out/nonplanar-profile-128.tsv
cargo +1.95.0 test --release --offline --lib walk::profile::
cargo +1.95.0 run --release --offline --example profile_walk -- out/nonplanar-profile.tsv 524288 0 51737
cargo +1.95.0 run --release --offline --example profile_walk -- out/nonplanar-profile.tsv 524288 1 51757
cargo +1.95.0 run --release --offline --example profile_walk -- out/nonplanar-profile-128.tsv 524288 1 51777
cargo +1.95.0 run --release --offline --example profile_walk -- out/nonplanar-profile.tsv 4194304 1 52000 inlet
cargo +1.95.0 run --release --offline --example profile_walk -- out/nonplanar-profile-128.tsv 4194304 1 52010 inlet
for level in 0 1 2 3 4
do
  cargo +1.95.0 run --release --offline --example profile_walk -- out/nonplanar-profile.tsv 4194304 "$level" "$((53000+level))" corner
done
cargo +1.95.0 run --release --offline --example profile_walk -- out/nonplanar-profile.tsv 16777216 4 53517 corner
cargo +1.95.0 run --release --offline --example nonplanar -- --corner
```

Example arguments specify profile file, walks per point, tolerance level, starting walk seed and optional point selection. Each next point increments the seed. The solver uses one deterministic stream per trajectory and combines fixed-size batches in index order. Timings below are observations from a local 14-thread CPU run.

## What the controls found

The standard selection samples three upper wall midpoints nearest $x=1,7.5,15$ µm and fluid points $(2,0),(7.5,3),(15,0)$ µm on each of the fast and slow profiles. The reaction lengths are 3 and 35 µm. All twelve points were sampled independently. Each profile uses the reservoir values from its own export.

| Wall panels | Level | Largest absolute difference in walk SE | Time for 12 probes |
|---:|---:|---:|---:|
| 256 | 0 | 1.672 | 1.50 s |
| 256 | 1 | 2.115 | 1.69 s |
| 128 | 1 | 2.257 | 1.46 s |

The inlet challenge increases the walk budget eightfold and adds the first upper panel of the fast wall. This exposed a local discrepancy the standard points missed.

| Panels | Fast profile target in µm | Boundary elements | Walk | Sampling SE |
|---:|---|---:|---:|---:|
| 256 | First midpoint, x = 0.014653 | 0.66319525 | 0.66098166 | 0.00003819 |
| 256 | Wall, x = 0.985212 | 0.27409334 | 0.27396718 | 0.00011510 |
| 256 | Fluid, (7.5, 3) | 0.18821034 | 0.18816315 | 0.00013404 |
| 128 | First midpoint, x = 0.029332 | 0.64877689 | 0.64522708 | 0.00005094 |
| 128 | Wall, x = 0.961590 | 0.28567526 | 0.28524330 | 0.00011688 |
| 128 | Fluid, (7.5, 3) | 0.18893583 | 0.18906185 | 0.00013403 |

Changing panel count changes the final profile and the location of each midpoint. To isolate numerical error, the next comparison held the 256-panel shape, original midpoint and reservoir values fixed. The maximum ordinary wall restart is $h$. The restart is also capped by fraction $f$ of the horizontal distance to the nearest endpoint. Wedge radius $a$ and port shell thickness $\epsilon$ use the same µm units as the geometry.

| Level | $h$ | $f$ | $a$ | $\epsilon$ | Walk at first fast midpoint | SE |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.016 | 0.5 | 1e−5 | 1e−9 | 0.66084268 | 0.00003829 |
| 1 | 0.004 | 0.5 | 1e−6 | 1e−10 | 0.66100419 | 0.00003815 |
| 2 | 0.001 | 0.125 | 1e−6 | 1e−10 | 0.66098972 | 0.00003835 |
| 3 | 0.00025 | 0.03125 | 1e−6 | 1e−10 | 0.66091652 | 0.00003844 |
| 4 | 0.0000625 | 0.0078125 | 1e−6 | 1e−10 | 0.66099682 | 0.00003865 |

Each row uses 4,194,304 paths and a fresh seed. The final 16,777,216-path level-4 run took 2.80 s. It agreed to 0.29 sampling SE with the separate fixed-polygon refinement using 243 subdivisions of the first wall edge and 192 graded panels per half-port. Raising half-port resolution alone to 320 with the original wall gave 0.66328516. With the refined wall, the same 320 half-port panels gave 0.66099593. This isolates the effect of the wall discretization. The original 256-panel result differed by 113.5 sampling SE, about 0.33% of the concentration. At constant reaction length, that same relative discrepancy applies to the local normal deposition rate. No comparable claim follows for total accumulated mass or seal time.

## Geometric construction

For a graph $y=\pm H(x)$ of straight segments, the walker uses the same 2D [Robin reflection identity](WALK.md) as the flat slit. For a hit at distance $t$ with positive incidence cosine $c$ the path multiplier is
$$
1-\frac{t\log(R/t)}{\ell c}.
$$
A segment whose supporting line is a positive signed distance $d$ away has $tc=d$. Since $t^2\log(R/t)\le R^2/(2e)$, imposing $R^2\le 2e\ell d$ suffices. A segment outside the open disk needs no such restriction.

A binary hierarchy groups consecutive segments. A group can certify a radius by its bounding-box distance or by a lower bound on every supporting-line distance. For that lower bound, extrapolate each line at the group's first x coordinate, take the lowest value and use the min or max slope according to the direction of extrapolation. Subtract $|y|$ to cover both mirror walls. For a positive result multiply by the group's minimum slope cosine. If the group estimate is too restrictive, descend to children. Limit by the port distance and contract by a relative $10^{-10}$ guard. Every intersected segment is front-facing. Any second crossing would need a back-facing segment, except for measure-zero vertex rays. Thus a ray ending outside has one first hit, found by binary search. The geometry test compares 32,768 rays with exhaustive segment intersection on a deliberately folded graph. Invalid weights or excessive path length fail explicitly.

## Where bias can enter

**Ordinary panel hits.** Move inward by $s$ along the normal and by $\pm s$ on the tangent, staying in the current panel's x interval. Divide by $1+s/\ell$. The first derivative satisfies the Robin law and the quadratic term is proportional to the Laplacian. The local residual is $O(s^3)$ on smooth portions. Higher derivatives can grow near vertices. The table tests this sensitivity. There is no asserted uniform global error bound on this term.

**Interior vertices.** A wall hit within $a/4$ of a vertex uses the exact reflecting exit law in a circular wedge of radius $a$ and angle $\omega$. The radius is smaller than the adjacent horizontal edge spans and slit half-height. The conformal power $\pi/\omega$ maps the wedge to a half-disk. Mirroring gives a disk. A point a distance $d$ along one face maps to a real point of modulus $(d/a)^{\pi/\omega}$. Sample the disk Poisson kernel by a Möbius map of a uniform direction, fold and invert.

This restart omits local Robin absorption. Let $M$ be the larger nonnegative port value. With the exact concentration on the arc, the Neumann continuation exceeds the true solution by a harmonic function with zero arc data and outward derivative between 0 and $M/\ell$ on the faces. A harmonic upper barrier, for displacement $z$ from the vertex and unit bisector $b$, is
$$
\frac{M(a-b\cdot z)}{\ell\sin(\omega/2)}.
$$
It is nonnegative on the arc and has outward derivative $M/\ell$ on both edges. Thus the local error is at most $M(a+d)/(\ell\sin(\omega/2))$. The reported `corner_allowance` is a sample mean of path-weighted sums of these bounds. Its value was $2.28\times10^{-10}$ in the last run. This statistic has Monte Carlo error of its own.

**Mixed port corners.** A terminal point within $\epsilon$ of the port takes its constant value. Write $R$ for half the smaller of the first edge's horizontal extent and the minimum half-height, and $\omega$ for the interior angle at that port corner. Let $q=\epsilon/R$, $\beta=\pi/(2\omega)$ and $\alpha=0.8\min(1,\beta)$. Within distance $r\le R/2$ of a corner, measure angle $\theta$ from the port. The normalized difference from the port value has magnitude at most one on the arc, zero on the port and normal derivative of magnitude at most $1/\ell$ on the wall.

A comparison function for the arc data is the Dirichlet–Neumann harmonic wedge solution with unit arc value. Its odd sine series is bounded by $4\beta\theta(r/R)^\beta/[\pi(1-2^{-2\beta})]$. For the flux data use
$$
\frac{R(r/R)^\alpha \sin(\alpha\theta)}{\ell\alpha\cos(\alpha\omega)},
$$
whose wall derivative is at least $1/\ell$. Since $r\sin\theta\le\epsilon$ and $\sin\theta\ge\theta\sin\omega/\omega$, the combined normalized bound is
$$
\frac{4\beta\omega q^{\min(1,\beta)}}{\pi\sin\omega(1-2^{-2\beta})}
+\frac{R\omega q^\alpha}{\ell\sin\omega\cos(\alpha\omega)}.
$$
Farther than $R/2$ from the corners, a half-disk of radius $R\sin\omega/4$ at the projected port point fits without hitting a wall for $q<\sin\omega/8$. Its normalized arc escape probability is at most $(4/\pi)\arctan(4q/\sin\omega)$. Take the largest bound over both ports and regions, times $M$. For the tight fast-profile run this gives $1.63\times 10^{-7}$. These comparisons assume exact arithmetic. Sampling SE, the corner statistic and the shell allowance do not include ordinary restart bias or boundary-element error.
