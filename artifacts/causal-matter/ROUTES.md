# What counts as a 3D seal?

A pillar joining two grains can leave fluid around either side. In the
box-clipped Voronoi body, the fluid domain is the interior of the union of
active cells. Two active cells communicate through a **positive-area
face**. Touching at an edge or point alone cannot carry an open tube.
Conversely any path inside this open set can be perturbed away from the
finite collection of edges and vertices and decomposed into face crossings.
Thus connectivity of the active face graph answers the zero-radius
question for the represented partition.

`routes::path(cells, active, left, right)` returns either `None` for
disconnection or a radius and a list of cell indices from an active
left site to an active right site. `routes::polyline(cells, &ids)`
inserts the area centroid of each shared face. Left and right masks
may overlap. A single shared active site is a valid path.

## A lower bound along the whole polyline

For a pair of neighboring generators P and Q and shared face centroid C,
the supporting plane is the perpendicular bisector of PQ. Reflection in
that plane exchanges segments PC and QC. Take the minimum of

* the distance of each generator to all its cell planes, and
* the distance of C to every **nonshared** supporting plane of both cells.

Include the exterior box planes. Signed distance to a plane is affine
along a segment. The first and second endpoint checks therefore guarantee
clearance to all nonshared planes of P's cell at every center X on PC.
The same holds for the reflected center X′ on QC in Q's cell.

The part of a ball around X on P's side is safe in P's cell. For any point
Y on Q's side, distance to X′ is no larger than distance to X. Hence the
part crossing the shared plane fits inside Q's cell by the same endpoint
bound. This reflection step matters near oblique faces. It proves a
radius for every point of the path, including the turn at C.

A multi-source widest-path heap maximizes the minimum of these local
bounds. It uses a canonical face order to evaluate the same centroid
in either direction. Bounds treat even neighboring fluid cells outside
the current pair conservatively. The reported number can therefore
underestimate the physical aperture, particularly on a fine partition.
It is a lower bound for a specific path, with no implication that this
is the largest sphere that can pass through the continuous geometry.
Runtime is O(E log V + E d) for V cells, E shared faces and maximum
local face count d, plus reading the polygon vertices. The masks can
change between calls.

The proof assumes exact arithmetic and a nondegenerate Voronoi partition
from `cells::build`. Internal planes use generator bisectors. The f64
calculation subtracts a guard of 1,024 machine epsilons times the largest
absolute generator coordinate. If a sliver defeats coordinate precision
the graph adjacency survives with zero guaranteed clearance. Only
`None` means sealed. This is a test of the discrete growth geometry at
tick boundaries and cannot resolve subcell openings or sub-tick timing.

## Verification

```sh
cargo test --release --locked --lib routes:: -- --nocapture
cargo test --release --locked --test drain -- --nocapture
```

The controls distinguish a pillar, a curtain and a single reopened pore.
They exhaust all 256 active masks of a regular 2×2×2 partition, compare
two disjoint routes of different widths and match independent breadth-first
search on 64 irregular masks, 47 open and 17 closed. For open irregular
masks a separate triangle-distance hierarchy checks the polyline against
the actual exposed skin. Those finite samples are a diagnostic. The
reflection argument supplies the continuous lower bound.

For `World::new(Case::new(1)).full(8)`, the integration test replays every
tick and compares against the reactor connectivity search. The radius
cannot rise while fluid cells only disappear. Coordinates are in units
of the generator spacing.

| Tick | Observation | Route radius | Minimum sampled distance to skin |
|---:|---|---:|---:|
| 0 | Initial | 0.26037071 | 0.35678420 |
| 10 | First grain contact | 0.24315641 | 0.33091645 |
| 43 | First passage lost | 0.15966689 | 0.26410922 |
| 48 | Last open tick | 0.15966689 | 0.26410922 |
| 49 | Both passages closed | No route | — |

On tick 48 the generator sequence is
`855 → 856 → 857 → 858 → 859 → 621 → 622 → 623`.
Grain 6 captures both 856 and 621 on tick 49. The full search confirms
no bypass remains. [Independent Brownian exits](FREEWALK.md) quantify
how much screening precedes that loss.
