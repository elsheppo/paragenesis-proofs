# A reactive compartment can change a seal 28 ticks after disconnection

A side compartment communicates with the host through one membrane. The
host and guest may each precipitate and trap solute. Once either membrane
endpoint becomes solid, transport across the membrane ends. Prior exchange
can still change the concentration field and cumulative deposition of the
surviving host.

## Single-site counterexample

Hold host seed 5 and guest geometry seed 37 fixed. Connect their grain-8
rim neighbors, host site 1399 and guest-local site 1603, at conductance
0.943. The guest site has global index 3371. Evaluate every depth-eight
surface tree with seed 5. In the second run change **only** the tree seed
at global site 3371 to 1. The domains, conductances, source pulses, initial
inventories and all other trees stay identical.

| Observation | Seed 5 at 3371 | Seed 1 at 3371 |
|---|---:|---:|
| Local kinetic response | 0.485041873293 | 0.492474687791 |
| Membrane closes at the host | 8 | 8 |
| Guest inlet captures | 20 | 20 |
| Identical growth events across both domains through tick 35 | 229 | 229 |
| Tick 36 deposited mass minus capacity at host site 1164 | ≥ +3.8994e−7 | ≤ −1.4558e−6 |
| Last A to B route disappears | 36 | 37 |
| Final B deposition | 309.90553973 | 309.86653152 |

The margins are one-sided residual-certified comparisons conditional on
the same measured prefix. The time-36 operator uses only decisions made
through tick 35. The test reconstructs that prefix independently with
`World::template` and bounds the decisive comparison on opposite sides.
The full histories are numerical replays. The host-only omission test
`World::screen` declines to certify this case even with all host response
trees fully read and a permissive mass tolerance.

Conductance was deliberately selected by bracketing the transition in
[0.5, 1] and rounding near the threshold. The counterexample establishes
possibility. It does not estimate the frequency of such sensitivity.
A history containing only the capture events and membrane closing time
would be identical through 35. The hidden difference is in the transported
and already deposited material.

## Independent controls

* The same seed 5 host and seed 37 guest with unchanged trees at
  conductances 0.5 and 1 also close the membrane at 8 and agree on host
  events through 35. At 36 the first has sealed. The second retains a
  [positive-radius path](ROUTES.md) through site 1164 with lower bound
  0.05900801. Its seal follows at 37. Final B deposition differs by
  −0.053563489515.
* For host seed 1 and guest seed 37, use conductance 1 from host site
  1161 to guest-local site 986 at the guest's outer face. The host mouth
  closes at 5. The guest still registers 246 growth events. Compared to
  the host alone the entire host event sequence agrees, including seal
  tick 49. Final B deposition changes by −0.007354638962. The guest gains
  0.1556275486 units of material. Its separately integrated membrane
  flux and inventory change agree to 1.65e−10 absolute error in the
  release run.

## Reproducing the comparison

```sh
cargo test --release --locked --lib pocket:: -- --nocapture
```

`pocket::mouth(&world)` selects the largest initial front coefficient
divided by capacity among fluid A-side cells growing from grain 8.
`pocket::inlet(&guest)` selects an external fluid site near the center of
the guest's x=0 face. Pass the local indices to
`pocket::attach(&mut host, guest, site, inlet, g)`. Each call appends a
fresh domain with a unit gap beyond the prior maximum x coordinate.
Existing global indices stay fixed. Repeated calls allow separate
single-port guests on original host sites.

The new transport edge has conductance g for dissolved mineral c and
0.42g for precursor p. While both endpoints are fluid, incoming material
per tick at the guest is

```text
g (c_host − c_guest) + 0.42 g (p_host − p_guest).
```

The membrane is a lumped coupling, with no modeled volume or travel time.
Its endpoints have no shared growth face. Host growth cannot propagate
through this edge and the guest supplies no geometric bypass between A
and B. Reachability for **chemical** pruning must include transport
edges. Global first grain contact may occur in either body.

The guest retains its cell geometry, capacities, internal transport
edges, affinity and initial phase mask. Translation updates vertices and
generators and every guest neighbor index receives the same offset.
Guest chamber masks and bath feed are zeroed. This sets the guest's
initial c and p to 0.82 and 0.43 under the reactor's initialization law.
The host supplies the clock, conversion law, axes, anisotropy and default
tree seed with global site addresses. The combined world's `case.dims`
describes the host. Iterate over `cells` for the full coupled domain.
