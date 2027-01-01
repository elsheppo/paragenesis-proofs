# When can a crystal be revealed after the stone has formed?

## A sufficient condition

Let a realization assign one of two kinetic laws to each of N parallel lanes. A lane is an insulated slit between two well-mixed reservoirs. All lanes within a bundle have the same length, initial aperture, unit-depth transport law and aperture trigger. Depth enters as a multiplicative weight. Surface kinetics may vary along each lane as long as the law and state are the same within each class.

Suppose two assignments agree on **total depth per class at each pair of shared ports**. At the initial time, the shapes within a class coincide. The contribution to each port equation is a unit-depth response multiplied by the summed depth. Consequently both assignments have identical reservoir concentrations. Each member sees the same forcing as its representative, so a deterministic growth step gives it the same new shape. This argument applies at every step, including an event located from the class geometry. It also applies between events to a unique continuous solution. It assumes no interaction across the insulating ribs except through the ports.

This is an exact symmetry of the stated model. It works for spatially varying profiles too. It does not require a smooth seal-time distribution, independent fields in adjacent cells or a drift chosen after observing an endpoint. With a finite binary assignment the result gives a concrete sufficient statistic for the history. A full history need not uniquely determine that statistic, so the tape preserves it explicitly.

For the equal-depth experiment the sufficient statistic is the number K of fast lanes per bundle. Each lane independently chooses the fast reaction with probability 1/2. Sample K at formation from the binomial law. On reading a region, sample a uniform compatible assignment. Every assignment with k fast lanes then has probability

$$
P(K=k)P(X=x\mid K=k)={N\choose k}2^{-N}/{N\choose k}=2^{-N}.
$$

The dyadic splits in [BRIDGE.md](BRIDGE.md) implement the conditional law without a reveal-order cache. Sibling counts are negatively correlated conditional on their parent. A coordinate seed alone would satisfy repeatability while potentially violating conservation. For two depth groups, a prefix count supplies the extra weight before formation. For different manifold nodes even this can fail. [MANIFOLD.md](MANIFOLD.md) measures the irreducible conditional error. Discrete pseudo-random streams and floating arithmetic are implementation approximations.

## Uniform-slit transport

Take diffusivity and solid volume per unit of solute as one. Use µm for geometry, equivalent solid volume for integrated solute, and model time. With quasi-steady diffusion, the concentration is harmonic. End values are $c_A,c_B$ and both walls obey $\partial_n c=-c/\ell$ using the outward fluid normal and reaction length $\ell=D/k$. The depth faces reflect. For unit depth, positive currents into the slit are

$$
\begin{pmatrix}g+a&-g\\-g&g+a\end{pmatrix}\begin{pmatrix}c_A\\c_B\end{pmatrix}.
$$

Here g is transmitted current at unit left and zero right concentration. The sum of both currents is the wall loss $a(c_A+c_B)$. Asymmetric geometry can require two separate losses.

For width w and length L, let $q=w/(2\ell)$, $s_n\tan s_n=q$ on $(n\pi,n\pi+\pi/2)$ and $u_n=2s_nL/w$. Expanding a constant port against the even modes $\cos(2s_n y/w)$ gives the squared projection divided by its norm. Multiplying by the axial decay constant gives $p_n=4q^2/[s_n(s_n^2+q^2+q)]$. The two coefficients are

$$
g=\sum_n p_n/\sinh u_n,\qquad a=\sum_n p_n\tanh(u_n/2).
$$

Both are evaluated directly using decaying exponentials. As n grows, $p_n=4q^2[(n\pi)^{-3}-(q^2+4q)(n\pi)^{-5}+O(n^{-7})]$. The implementation sums the first two tail terms with an Euler–Maclaurin correction and drops the exponentially damped transmission tail. The mode minimum is raised to keep $q/(\pi m)\le1/(6\pi)$ and $2\pi m L/w\ge12\pi$. These are numerical guards. [REFERENCE.md](REFERENCE.md) describes the separate finite-volume control. Machine underflow of transmission is never a topological event.

## One exposure variable

Sum the depth-weighted g and a as G and A. A unit source feeds chamber A through conductance s and precipitation removes solute in B at rate $b c_B$. Both chambers have negligible storage. The balances are

$$
(s+A+G)c_A-Gc_B=s,\qquad -Gc_A+(b+A+G)c_B=0.
$$

Rapid redistribution **within** each wall pair keeps the width uniform along a lane, giving $\dot w=-a(w)(c_A+c_B)/L$. This physical assumption is separate from symmetry. Define

$$
E(t)=\int_0^t(c_A+c_B)\,dt,\qquad F_\ell(w)=\int_0^w L/a_\ell(u)\,du.
$$

Within a kinetic epoch the remaining exposure is $F_\ell(w_0)-\Delta E$. Invert it to recover the width. As $w\to0$, $a\sim\sqrt{2w/\ell}$, so F is finite with a regular integrand in $\sqrt w$. The first event is the crossing at 11 µm, at exposure $F_{15}(15)-F_{15}(11)$ for that length. The next event for each occupied class occurs after another $F_{\ell}(11)$. Birth counts determine which classes exist. Each seal removes a channel. **The last occupied path determines disconnection.**

If W is the geometrically deposited volume and B the cumulative volume in the downstream chamber, the balances give

$$
\frac{dB}{dE}=\frac{bG}{b+A+2G},\qquad
t=E+W/s+(1/s-1/b)B,\qquad
M_{in}=W+B.
$$

The time identity follows by integrating $c_A=1-\dot M_{in}/s$ and $c_B=\dot B/b$. Only B requires network quadrature. No timestep search across all lanes is needed. Conservation built into this identity cannot independently validate the physics. The full oracle integrates both currents separately in physical time. Additional tests differentiate the ledger between events and compare it with the physical rates.

## Numerical implementation and limitations

The default uses 256 intervals in square-root width, Simpson integration, cubic interpolation and a response table indexed by remaining exposure. Each event interval has 12 fixed panels. Six Gauss samples on a panel specify a degree-five rate polynomial. Negative Bernstein coefficients are clipped to zero, then the integrated polynomial is evaluated by de Casteljau subdivision. This introduces a small, measured approximation. The approach prevents queries from moving quadrature nodes through an already committed tail. Physical time queries use bracketed Newton inversion. The geometry and flux use the post-event convention at equality.

The compact archive stores inputs, version, seed, counts, events and totals. A forced experiment records the condition separately. Regeneration builds the constitutive tables and prefix data in memory. Exact replay is checked on the same build and architecture. A separately stored SHA-256 identifies a specific realization. An unpinned ledger only checks compatibility.

The film of deposition is divided at model times 100, 250 and 500. These are observation windows, with no extra chemical oscillation model. Arbitrary oblique cuts clip projected pixel parallelograms to age layers and lane intervals. Axial cuts integrate whole intervals through conditional counts. This is a box filter for section coverage. It does not solve multiple scattering, general specular optics or film-rate rendering.

The first mechanism that fails when removing rapid redistribution is the flat response itself. [NONPLANAR.md](NONPLANAR.md) measures a directional two-port response with spatially local growth. [PINCH.md](PINCH.md) follows its first inlet closure. [TOPOLOGY.md](TOPOLOGY.md) independently probes topology in genuinely three-dimensional constrictions. None of these checks establishes exact reconstruction of a general 3D dendritic aggregate.
