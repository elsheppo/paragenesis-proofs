# What actually disconnects a fissure?

In seed 0 the first point of opposing tip contact occurs at tick 152. The reservoirs stay connected until tick 1067. The critical event is the loss of the **last continuous path**. Even one entire lane sealing can leave a bypass.

| Seed 0 | First tip contact | Promote before committing the next step | First closed tick | Cause |
|---|---:|---:|---:|---|
| Lane 0 | 187 | 960 | 1067 | Opposed bulges cover the last side gap |
| Lane 1 | 152 | 768 | 886 | Ridge spans the section |

This is a geometry experiment. The only committed fact before promotion is continued connectivity with a clearance floor. A local contact, conductance, wall uptake or downstream concentration could matter earlier. This certificate alone cannot authorize commitments about those quantities.

## Reproduce

```sh
cargo +1.95.0 test --offline --release --lib topology::
cargo +1.95.0 run --offline --release --example topology -- 4096
```

The example uses seeds 0 through 4095. Each has two separate 240 µm lanes between common reservoirs, divided by an impermeable septum. Each lane starts from a box of height 15 µm and depth 15.6–18.6 µm, clipped by two opposed pairs of pyramidal protrusions and a pair of transverse ridges. The narrow features occur at different axial positions and have off-centre transverse coordinates. The solver must produce a connected 3D route. The test `neither_transverse_coordinate_can_stay_constant` constructs a 4499 nm probe radius where both transverse coordinates have to change. It can cross by turning. At 4500 nm it cannot cross.

## A conservative answer at any search budget

Define a path's clearance using an axis-aligned cube of half-width $r$ moving with its centre. This is the $L^\infty$ metric. At $r=0$ we ask for point connectivity. Any contact between the closed probe and solid is disallowed. The ports open to reservoirs with sufficient clearance. Coordinates and distances below are in nm.

Let $H=7500$, $A$ be half the depth, and $g_i(t)=g_i(0)-v_i t$ the signed half-gap at a feature tip. Within $|y|<H$ and $|z|<A$, the fluid satisfies all constraints
$$
|y-m_i| < g_i(t)+|x-x_i|+|z-b_i|.
$$
Omit the last term for the transverse ridge. The shape remains well defined when a signed gap becomes negative. For a cube to fit, every point of that cube must be in the fluid. The minimum of each positive absolute distance on the cube is its centre distance minus $r$, floored at zero. The maximum of each subtracted distance is its centre distance plus $r$. Thus each residual
$$
g_i(t) + (|x-x_i|-r)_+ + (|z-b_i|-r)_+ - |y-m_i| - r
$$
must be strictly positive, along with $H-|y|-r$ and $A-|z|-r$. The ridge again has no $z$ term. These erosion formulas are exact because coordinates of the cube vary independently.

For each feature plane $x=x_i$, `Lane::certify` recursively subdivides its transverse rectangle into four children. Bounds use the nearest and farthest coordinate distances over each closed interval. Internal coordinates are twice nm and all bounds are integer arithmetic. Children cover continuous space including their boundaries. Midpoint samples only establish presence.

* **Closed** requires complete exclusion of a full separating plane. A subrectangle is excluded only when the upper bound on its minimum residual is nonpositive. Every continuous crossing would have to intersect that plane.
* **Open** requires a positive point at each plane and positive lower bounds on three full axial legs and both transverse connectors. Each connector is enclosed by a rectangle halfway between adjacent features. `Lane::verify_path` rechecks this witness.
* **Unknown** is returned when neither proof succeeds. Missing a subgrid route cannot establish closure. `Lane::bracket_nm` bisects the probe radius, retaining its last certified feasible and infeasible endpoints if a query is unresolved.

There is no assumption that every disconnected 3D pore has a planar separator. The selected family makes that proof available. More complicated geometry could need different witnesses and cuts.

## Why promotion is early

The nominal half-gap overestimates the actual value by a hidden offset in $[0,512]$ nm per feature. `Envelope::inner_fluid` deducts the entire 512 nm allowance. The resulting conservative fluid region is contained in every realization. No hidden offset is queried by this stage.

Before committing a 64-tick step, test a 250 nm radius in this inner fluid **at the end of the proposed step** using depth 5. Because all walls grow monotonically, the same path works throughout that step for every allowed realization. A failure to certify triggers promotion at the beginning of the step. This applies to both a blocked guard probe and an unknown result.

Promotion reveals the three fixed offsets from the lane seed. The fine search verifies open and closed endpoints with a point probe, then bisects time to find the first closed integer tick. A fine unknown returns an error at its tick. For dissolving and reopening walls the monotonicity argument would fail. Such a model would need a bound over the whole time interval.

## Independent analytic control

At $x=x_i$ the best lateral centre for a pyramid pair lies toward the farther side of the lane. Its supremal depth offset from $b_i$ is $A-r+|b_i|$. With $y=m_i$, passing this section requires
$$
g_i + \max(0,A+|b_i|-2r)>r.
$$
The section's limiting radius is therefore $\max(g_i,(g_i+A+|b_i|)/3)$. For the ridge it is $g_i$. Take the minimum of those limits, $H$ and $A$, floored at zero. `oracle_radius_x3` represents this value exactly in thirds of a nanometre. A probe must have radius strictly below the supremum to pass.

For this parameter family the section optima can be joined. Every pyramid limit starts at most $(3000+9300+3200)/3$ nm and decreases, so choosing $y=m_i$ remains within the height constraint for all feasible radii because $|m_i|\le1800$. Consecutive stations are at least 76,000 nm apart. At the halfway connectors, the distance to every station is at least 38,000 nm. Through tick 1536 the smallest possible signed gap is $2300-512-14\cdot1536=-19716$ nm. Even using $r\le7500$ and $|y|\le7500-r$, the feature residual is bounded below there by $38000-19716-7500-7500-1800=1484$ nm. The same lower bound covers all other stations along each axial leg. This proves the upper limit is attainable as a supremum. The interval solver does not call this formula.

## Measurements

A 64-pair pilot separated coarse uncertainty from outright errors. The expanded run checked each lane every 32 ticks from 0 to 1536. At each open state the threshold challenge also used the largest strictly feasible whole-nm radius and its successor.

| Control | Checks | Open | Closed | Unknown | Incorrect | Mean interval bounds |
|---|---:|---:|---:|---:|---:|---:|
| Point, depth 5 | 401,408 | 228,962 | 169,326 | 3,120 | 0 | 17.67 |
| Point, depth 16 | 401,408 | 232,082 | 169,326 | 0 | 0 | 17.18 |
| Threshold, depth 5 | 464,164 | 381 | 67,928 | 395,855 | 0 | 97.29 |
| Threshold, depth 16 | 464,164 | 232,082 | 232,082 | 0 | 0 | 120.20 |

A separate radius bisection using certificates alone reached a 1 nm bracket containing the analytic result in all 24,576 open cases at tick 0, first contact and the last open tick. It certified disconnection at the first closed tick for all 8,192 lanes.

All 8,192 first contacts left a path. Closure followed 303–1195 ticks later, with a median delay of 688 ticks. The ridge accounted for 6,480 lane closures, assigning ties to the lowest station index. In 4,090 of 4,096 pairs the second lane outlasted the first, with a median bypass duration across all pairs of 164 ticks.

The promotion schedule matched all analytic closure ticks. It promoted 33–228 ticks before each closure, with a median of 112 ticks. Of these promotions, 1,659 were triggered by an unknown coarse result. The schedule used a mean of 13.16 coarse queries, 11.60 fine queries and 702.9 interval bounds per lane. A bound checks all three features and the outer box. These counts exclude the independent validation sweeps.

The four large counts describe deterministic geometric cases, not independent statistical trials. A small set of known feature planes, analytic growth and a guaranteed uncertainty envelope make this experiment tractable. It leaves discovering such planes in general moving geometry and bounding transport errors as separate problems.
