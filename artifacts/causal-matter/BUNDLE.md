# What disappears when we store only the total mass?

Revision 1. Two controlled experiments isolate the physics. The same aperture with the same dissolved inventory can seal on different ticks. Even if each passage has a known supply history, one can preserve the total area and dissolved inventory while rearranging the widths and changing the clock. These are deliberately tuned examples. The [probability theorem](RISK.md) addresses a separate question about frequency under independent uniform inputs.

## A matched pair on one continuous passage

Use [RECEIVER](RECEIVER.md), with two empty reservoirs attached to a passage of height one at the cut. Write $I_j=\sum_{k\ge j}m_k$ for the dissolved inventory per end and unit area from a unit pulse j steps before the most recent one. In particular $I_0=\lambda$ and $I_1=\lambda-m_0$. Use two past controls, most recent first, with $x=759455/1000000$. The two histories are
$$
 (x,0),\qquad(x-I_1/I_0,1).
$$
Both are in the input cube. Both initial inventories are **exactly** $x I_0$ per end by substitution. All future input, chemistry and initial geometry agree. The two spatial profiles differ.

| Measurement | Recent pulse | Older pulse plus reduced recent one |
|---|---:|---:|
| Initial dissolved mass per end | 0.350957185667 | 0.350957185667 |
| First deposit | 0.321128327057 | 0.320581709022 |
| Gap above sealing dose by tick four | +0.00000152787 | −0.00000161251 |
| Seal tick | **4** | **5** |
| Trapped mass per end after sealing | 0.228694389199 | 0.228697484300 |
| Deposit on tick six, both isolated | 0.011516702264 | 0.011516702613 |

[Outward bounds](evidence/equal_inventory.tsv) exclude zero in both tests. The [source](src/network/exchange/residence/bundle.rs) uses the series division in TRANSIENT, including all relevant lags. Equal inventory follows from the identity, independently of numerical precision. The separately discretized profiles agree on the two clocks at 128 half-interval cells and each tested finer resolution. Any rule that retains only the listed common state must give the same prediction for these histories. At least one exact clock answer will be wrong. A single total misses even the first deposit by at least half its displayed separation in the worst case.

## Geometry as the only unknown

Here the supply to each passage is fixed. Index parallel unit-length ducts by the sites of a cube $[0,L)^3$ of integer triples. Shell $j=\max(i_1,i_2,i_3)$ has $n_j=(j+1)^3-j^3$ sites. A site has unknown open area $.01w_i(1-x_i)$ with $w_i=20^{-j}$. Each $x_i$ is a fraction lost in $[0,1]$. An additional passage of known area .989 starts empty at the cut. Each shell was given an equal-end unit pulse of age j and otherwise zero input. All surviving streams now exchange solute through the same two end reservoirs. They compete for the reservoir contents through the common concentration. They have different axial histories. There is no lateral diffusion between ducts.

The public kinetic rule distributes each advance proportionally to current area. Let
$$
 A_j=.01\sum_{i\in j}w_i(1-x_i),\qquad H=.989+\sum_j A_j,\qquad
 y_t=H^{-1}\sum_j A_j m_{j+t-1} .
$$
Start at $h_1=H$. Use the pulse, reservoir and height equations of RECEIVER, with the above y and threshold $64H$. Each shell has live area $A_j h_t/H$. Since the return is linear **per unit surviving area** and the new end concentrations are common, summing the fluxes gives precisely the stated reduction. The per-end initial duct inventory is $\sum_j A_j I_j$. Divide by H to initialize the per-area ledger. Update it as in RECEIVER, trapping the swept fraction of dissolved contents on each tick. Thus the aggregate balance follows from the component balances without an assumption that individual profiles agree.

A query asks for one next digit of one site. No shell sum or total area is supplied. The [reader](src/network/exchange/residence/bundle.rs) computes its own two possible extremal sums from the digits it bought. The cube indexes independent physical areas. The shell decay, age law, proportional motion and mixing are imposed. The result does not derive these weights from free growth in a three-dimensional pore.

### Physical bounds for the probability theorem

Set $F=S-64H$, $S=\sum_{t=1}^4 q_t$. The total possible weighted width is bounded by
$$
 \sum_{j\ge0} n_j20^{-j}=\frac{1+4/20+1/400}{(1-1/20)^3}<1.403 .
$$
Thus $.989\le H<1.003026$ using the unrounded expression. We have $\sum y_t<.0067$ since each pulse contributes at most $\lambda<.463$ per area. The first three q are each below .007 by induction. The fourth is below 64, and $q_4+q_5\ge128(65.375)/(129+1.004\cdot.463)>64H$. Therefore the event is exactly the test of four versus five.

When $x_0=0$, $H\ge.999$ and
$$
 S\le .021+\frac{8240+.007+1.004(128\cdot.0067+.463\cdot.007)}
 {129+.46(.999-.021/64)}<63.69<64H.
$$
At $x_0=1$, $H<.993026$ and $q_4\ge8240/(129+1.004\cdot.463)>64H$. The switch spans every fiber with uniform strict margins.

For i in shell j,
$$
 H_i'=-.01w_i,\qquad
 \partial_i y_t=.01 w_i(y_t-m_{j+t-1})/H,\qquad
 \sum_{t\le4}|\partial_i y_t|/w_i<.00476 .
$$
Using $R_t$ of RECEIVER gives $\sum_{t\le4}|R_t-\lambda q_t|<31$. Set $U=\sum_{t\le4}|\partial_i q_t|/w_i$. Differentiate the four balances, using $|\partial_i h_t|/w_i\le.01+U/64$. Then
$$
 129 U \le (1+1.004\cdot.463)U+128\cdot1.004\cdot.00476+
 31(.01+U/64),
$$
so $U<.008$ and $.632<\partial_i F/w_i<.648$. In particular the monotonicity used for the corner reader holds everywhere.

Regard S as a smooth function of $H,y_1,\ldots,y_4$ on these compact parameter bounds. Write $S_H$ for its partial derivative holding y fixed. Then
$$
 \kappa=.01\left(64-S_H+H^{-1}\sum_{t=1}^4 y_t S_{y_t}\right),
 \qquad
 \partial_i F/w_i=\kappa-.01 H^{-1}\sum_{t=1}^4 S_{y_t}m_{j+t-1}.
$$
The error is $O(r^j)$, $r=1/(1+\pi^2)$. All required moduli of continuity are uniform in the weighted metric, since H and the four y are uniformly Lipschitz and the reduced equations are smooth with bounded denominators. These are conditions 1 and 2 of RISK.

### A fourth root in place of the square root

Let $a=\log_2 20$, $M=2^{-u}$ be the maximum greedy width and $t=u/a$. While the final shell has yet to become active, all sites in shell j have depth $[\lceil u-aj\rceil]_+$ except possibly a partially processed tied shell. Ties between different shells are impossible since a is irrational. One shell has $O((1+t)^2)$ sites and only one digit of ambiguity in that count. The untouched tail is $O(M(1+t)^2)$ by the geometric decay. Only $O_D((1+t)^2)$ active sites have depth below any fixed D. The number active is $m=t^3+O((1+t)^2)$.

After activation reaches the last shell the same estimates hold with the active dimension capped by $L^3$ and boundary shell errors $O(L^2)$. Full rotations through all sites then halve W at a cost of $L^3$ additional digits, once the maximum is at most the last unrefined weight. Phase averaging on successive shells is equidistribution of the irrational rotation $aj$ uniformly over translations. Weighting by $n_j$ preserves this by summation by parts, since the unweighted partial sum discrepancies are $o(k)$ and $n_{j+1}-n_j=O(j+1)$. Shell endpoints and the partially processed shell give vanishing fractions. This proves condition 3 of RISK.

Before the final shell, summing the continuous parts of the depths gives
$$
 a\int_0^t\lceil z\rceil^3 dz=\tfrac a4 t^4+\tfrac a2 t^3+O(t^2).
$$
Mean rounding excess contributes $t^3/2+o(t^3)$. Thus $q=at^4/4+(a+1)t^3/2+o(t^3)$. Substituting into $W\sim mM/(2\ln2)$ gives
$$
 \boxed{\displaystyle W\sim
 \frac{2^{(a+1)/2}}{2\ln2}
 (4q/a)^{3/4}\,2^{-a(4q/a)^{1/4}} .}
$$
In particular the best online probability of still needing more digits is asymptotic to $DW$ with the graph factor of RISK. Hindsight gives the same ratio $\eta$ as for histories. The fourth root depends on the prescribed shell multiplicities and decay. A public shell aggregate, correlated inputs or a different cost model can change the result.

## A matched pair within the width family itself

Take three shells. Put $v=m_1/m_0$ and assign total opening areas
$$
 (A_0,A_1,A_2)=(.00355801686575,\ .00175,\ .0002375)
 \ \pm\ .0002\,(v,-1-v,1).
$$
Distribute each total equally over its shell. Both choices are strictly inside the available ranges $(.01,.0035,.000475)$ respectively. They have the same $H=.99454551686575$ because the displacement sums to zero. They have the same dissolved inventory per end, about .001705243398855, since
$$
 v(I_0-I_1)-(I_1-I_2)=v m_0-m_1=0 .
$$
Here the internal widths differ. Supply history at every duct, the two reservoirs and the totals all agree. The [interval calculation](evidence/redistributed.tsv) places the positive displacement's F between $1.1225$ and $1.1248$ times $10^{-10}$, and the negative displacement's F between $-1.1291$ and $-1.1268$ times $10^{-10}$. This is a small, deliberate switch witness. It excludes a closure law depending only on H and total inventory even when the past drives are public.

## Reproduction and adverse checks

The [spatial reference](examples/bundle.rs) resolves one profile for every distinct pulse age, with volumes on half the interval by reflection. Its only shared boundary is the end reservoir. The first implementation eliminates a tridiagonal system and uses a unit-data lift to evaluate the flux. Cancellation in subtracting a near-one lift degrades at fine resolution. At 32,768 half-cells that implementation actually **reverses the first case** of the matched shell pair. Extrapolating its signed gap also eventually fails.

An independent elimination keeps positive conductances. With shunt s, load b and upstream resistance R, transfer $s/(1+Rs)$ and $b/(1+Rs)$ to the next row, then add that row's volume and stored mass. Reconstruct its downstream concentration from the upstream one by the same positive factor. At 16,384 and 32,768 half-cells this version agrees on both clocks. At 32,768, gap estimates are $1.208\cdot10^{-10}$ and $-1.044\cdot10^{-10}$, with mass drift below $1.5\cdot10^{-14}$. The spatial results are numerical checks. The signs above follow from the continuum intervals.

The [finite reader](evidence/bundle.tsv) uses up to 44 digits per site and six shells. It proved all 80 clocks for 216 unknown apertures. For the two extremes and 64 pseudorandom examples, 43 needed only the central site. The nearest tested pair needed 4,699 and 4,674 digits across all sites. The [mesh challenge](evidence/bundle_mesh.tsv) includes the separate unit passage pair. One of the 82 clocks was still wrong at 4,096 half-cells with the original elimination. Test counts describe these inputs only.

~~~sh
cargo +1.95.0 run --release --locked --offline --example bundle
cargo +1.95.0 run --release --locked --offline --example bundle -- equal
cargo +1.95.0 run --release --locked --offline --example bundle -- redistributed
cargo +1.95.0 run --release --locked --offline --example bundle -- mesh
~~~
