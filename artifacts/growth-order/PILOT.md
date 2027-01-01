# The same radius measurement is worth more before the scan

[The Lean project](../../lean/growth-order/README.md) proves an exact finite version for one terminal layer, including unknown squared thickness and a noisy rim. It also verifies the contrast guarantees on the 65 computed pairs. The general bounded-switch and coupled dynamics arguments below remain mathematical notes.

An early pulse can change the grain's final radius. That moves the location of the last, most compressed band. How much does it help to know where to look?

Take two labels, at most **two switches**, and a tracer that writes the final fraction $t$ of the common dose into $t^2$ units of squared radius. Put the same two instruments in both experiments. One measures the outer radius. The other measures A path lengths at selected offsets. Require enough contrast to distinguish any histories that disagree on $\delta$ or more of the dose, up to a constant factor of the continuous scan.

| When the radius is available | Necessary and sufficient number of A rays, up to constants |
|---|---|
| After choosing the offsets | $\delta^{-2}$ |
| Before choosing the offsets | $\delta^{-2/3}$ |

The reading can be exact in the first row. The second row still works with a small error of order $\delta^2$ in squared radius. The advantage comes entirely from changing which measurements get made. Both reconstructions can know the radius.

## Geometry and experimental rules

Use $t\in[0,1]$ for remaining dose, decreasing from seed to rim. Write $y=r^2-R_0^2$ for outward squared distance from the seed, $Y$ for its final value, and $P=p^2-R_0^2$ for a ray's offset coordinate. The binary history $f$ has at most $k$ switches. It leaves label $u_f(y_f(t))=f(t)$ on $[0,Y_f]$, extended by zero elsewhere. Measure

$$A_f(P)=\int_P^\infty \frac{u_f(y)}{\sqrt{y-P}}\,dy,\qquad P\ge-R_0^2.$$

The radius instrument reports $b$ with $|b-Y_f|\le e$. A diameter in a separate total-length channel would work in this ideal geometry. For each possible report compare every pair consistent with it whose dose disagreement $D=\int_0^1 |f-g|\,dt$ is at least $\delta$. Require at least one selected ray with $|A_f-A_g|\ge c\delta^{a/2}$. Constants below are positive, independent of $\delta$, with $c$ sufficiently small. Measure cost by the **largest** number of A rays needed. The two protocols allow either a single fixed set of offsets or a set depending on $b$ alone. There is no further adaptive querying.

Consider the following explicit growth law for $a\ge1$ and a fixed $\lambda>0$.

$$y_f(t)=\int_t^1 a v^{a-1}\big(1+\lambda\,{\bf1}_{v\ge1/2}\,f(v)\big)\,dv,\qquad Y_f=y_f(0).$$

During the early half A has a higher growth rate. During the late half, access declines and both labels write at the same rate. There is no jump of radius or loss of earlier labels. This is a controlled model. The switch in rate contrast at halfway can be replaced by a bounded, nonnegative function supported in the early half and positive over some early interval.

**Pilot theorem.** For every fixed $k\ge2$, the cost of preselected offsets is $\asymp\delta^{-a}$ even at $e=0$. If the radius report precedes placement and $e\le c_0\delta^a$ for a sufficiently small constant $c_0>0$, the cost is

$$n_{\rm pilot}(\delta)\asymp
\begin{cases}
\delta^{-(2k-a)/(2k-1)} & a<2k,\\
\log(1/\delta)&a=2k,\\
\log\log(1/\delta)&a>2k.
\end{cases}$$

These are worst-case contrast rates under absolute error. The target $\delta^{a/2}$ is itself smaller for larger $a$. The claim does not include general sequential algorithms that can place each next ray after looking at all earlier A readings.

## 1. Why fixed rays pay for every possible rim

Use a shared A-to-B switch at remaining dose $h$ in $[1/2,1]$. Both histories have the same

$$Y=1+\lambda(1-h^a),$$

which ranges over an interval of fixed positive length. In one history only, switch back to A for the last $\delta$ of dose. This is the second switch. The histories agree everywhere except for one terminal shell of squared width $m=\delta^a$. Their radii agree **exactly**. A ray with $P\ge Y$ sees no difference. For $P\le Y-m$ it sees

$$2\big(\sqrt{Y-P}-\sqrt{Y-m-P}\big).$$

The largest possible signal, $2\sqrt m$, occurs at $P=Y-m$. To see at least $c\sqrt m$ one needs $0<Y-P\le C(c)m$ by rationalizing. A fixed ray can serve only $O(m)$ of the possible rim interval. Covering that interval costs $\gtrsim1/m$ rays regardless of the precision of the radius readout at reconstruction time.

Conversely, the [access estimate below](#4-why-the-continuous-scan-scale-survives-coupling) gives continuous contrast $\gtrsim\delta^{a/2}$. A uniform mesh of pitch a sufficiently small multiple of $\delta^a$ throughout the bounded squared-radius range retains this by the half-Hölder estimate in [Resolution §1](RESOLUTION.md). This proves the fixed cost and sharpness of the benchmark. At uncertainty $e$ the same covering argument in one compatible interval of rims gives a pilot lower bound of order $\min(e,1)/\delta^a$ in addition to the next obstruction.

## 2. Why a perfect pilot still has work to do

Fix the common early label to B and use only the late half for a hiding packet. Then $Y=1$ for **all** these examples and the late clock is $Y-y=t^a$. The [alternating construction](RESOLUTION.md) can always agree on B on the earlier side of a packet. Flip both binary programs if necessary, which only reverses the sign of the difference. It uses at most $k$ switches in each, including entry and exit. The interior gap proof can use remaining dose in $[1/8,3/8]$ and the large-gap recurrence can run from $\delta$ to $1/2$ instead of 1. Therefore all lower bounds of the [design theorem](DESIGN.md) apply for a single fixed report $b=1$, even at zero error.

## 3. Matching placement from one noisy reading

Define a normalized dose coordinate for **each** history

$$s_f(t)=\left(1-y_f(t)/Y_f\right)^{1/a},\qquad F(s_f(t))=f(t).$$

In this coordinate the label geometry has the common power clock of [Resolution](RESOLUTION.md). Two facts let us transfer the design despite its unknown actual scale.

**Dose distortion.** Each $s_f$ has slopes uniformly bounded above and away from zero almost everywhere. In the late half $s_f=t/Y_f^{1/a}$. In the early half $s_f$ stays bounded away from zero, so differentiate the formula directly. For two histories,

$$|s_f(t)-s_g(t)|\le C\left(|Y_f-Y_g|+\int_t^1 |f-g|\,dv\right).$$

This follows from the explicit late formula and from the integral defining $y$ in the early half. On any dose interval $[l,h]$ of constant opposite labels, the two images overlap in length at least $c_1(h-l)-|s_f(h)-s_g(h)|$. The labels disagree throughout that overlap. Calling their normalized disagreement $D'=\int|F-G|\,ds$, each such interval thus contributes at most $C(D'+|Y_f-Y_g|+\int_h^1|f-g|\,dv)$ to $D$. Induct from the seed through at most $2k+1$ intervals to obtain $D\le C_k(D'+|Y_f-Y_g|)$. Hence $D'\gtrsim\delta$ for $D\ge\delta$ and sufficiently small $c_0$.

**Placement error.** Pretend both profiles have squared span $b$ by uniformly rescaling their radial $y$ coordinates. Each endpoint moves at most $e$, so each indicator changes on a set of width at most $(k+2)e$. Integrating the singular kernel over a set of width $w$ costs at most $2\sqrt w$ by taking that set immediately next to the singularity. Thus each ray's error from rescaling is at most $2\sqrt{(k+2)e}$.

Apply the [design theorem](DESIGN.md) with target dose a fixed sufficiently small multiple of $\delta$ to the rescaled profiles. Convert its sites to $P=b(1-z)$ and multiply normalized readings by $\sqrt b$. Use a fixed positive seed extension $\rho\le R_0^2/(2+\lambda)$ so that all offsets are physical. The resulting contrast is $\gtrsim\delta^{a/2}$ on the rescaled profiles. The placement errors use less than half of this margin for sufficiently small $c_0$. This proves the upper bound. □

## 4. Why the continuous scan scale survives coupling

The following separate estimate covers a broader class of pre-contact growth, including strictly positive smooth allocation laws on a compact set of separated grains. Time $u=1-t$ now increases. Suppose the full state $X$ follows one of two bounded, uniformly state-Lipschitz ODEs with common initial state. Let the selected squared radius advance as

$$\dot y=w(u)V_{f(u)}(u,X),\quad 0<c_1\le V_i\le C_1,$$

where the $V_i$ are uniformly state-Lipschitz and $w$ is bounded, positive almost everywhere and nonincreasing. Here histories are written in increasing time. They can drive the other grains differently. Put

$$M=\int_0^1 w(u)|f(u)-g(u)|\,du,\qquad
W(\delta)=\int_{1-\delta}^1 w(u)\,du.$$

For fixed $k$, the total radial disagreement width $\epsilon=\int |u_f-u_g|\,dy$ satisfies $\epsilon\asymp M$.

To see this, Grönwall bounds state separation at time $u$ by a constant times $\int_0^u |f-g|$. Write $M(u)$ for the partial weighted integral up to $u$. Integrating the radius equation gives $|y_f(u)-y_g(u)|\lesssim M(u)$ because

$$\int_0^u w(v)\int_0^v |f-g|(s)\,ds\,dv\le
\int_0^u |f-g|(s)(u-s)w(s)\,ds\le M(u).$$

Split the time axis at switches of either history. On matching intervals, images differ in width of symmetric difference by at most the sum of the endpoint errors. On opposite intervals, the sum of their image widths is bounded by a constant times the local contribution to $M$. This proves $\epsilon\lesssim M$. Conversely, on an opposite interval $[l,h]$ the common radial overlap is at least $c_1(M(h)-M(l))-C M(l)$, and its labels disagree. Thus $M(h)\le C'(\epsilon+M(l))$. Induct over at most $2k+1$ intervals to obtain $M\lesssim\epsilon$.

The signed difference has a bounded number of constant pieces, so one has width $\gtrsim\epsilon$. Reflect the radial axis about a common outer bound. The Abel double-integral estimate from [Resolution §1](RESOLUTION.md) gives continuous contrast $\gtrsim\sqrt\epsilon$. The kernel bound on a set of width $\epsilon$ gives the reverse inequality. Therefore

$$\boxed{\sup_P |A_f-A_g|\asymp\sqrt M,\qquad E_{\rm all}(\delta)\asymp\sqrt{W(\delta)}.}$$

The second claim uses monotonicity of $w$ and a pair differing only during the last $\delta$ of dose. With $w=a(1-u)^{a-1}$ this recovers the scale $\delta^{a/2}$. With $w=1$ the ideal signal distance is comparable to the square root of dose disagreement even with unequal final radii and competition. The constants can deteriorate with switch count, near contact or as a grain loses all access. The more specific pilot design rates above require their own hypotheses.

## 5. A coupled extension and a three-grain check

The pilot theorem extends to a **state-dependent** radial clock. Use the hypotheses of §4 with $w(u)=a(1-u)^{a-1}$ in increasing time. Impose two further conditions.

1. In the second half of the dose the two vector fields agree, including tracer advance. A and B still leave distinguishable labels. The allocation can depend on every grain.
2. Varying a single early A-to-B switch makes the final squared span $Y$ range over an interval of positive length.

Here is the transfer argument. Return to remaining dose $t$. The span still to come $Y_f-y_f(t)$ is between positive multiples of $t^a$. Thus $s_f$ in §3 has derivative above and below by positive constants almost everywhere. For $t\ge1/2$ the estimate in §3 follows from the state bound in §4. For $t<1/2$, the state gap throughout the late interval is bounded by a constant times $J=\int_{1/2}^1|f-g|\,dv$ because the two laws there coincide. Integrating the difference of tracer speeds over the remaining dose gives

$$|(Y_f-y_f(t))-(Y_g-y_g(t))|\le C J t^a.$$

Taking normalized roots gives $|s_f(t)-s_g(t)|\le Ct(J+|Y_f-Y_g|)$, sufficient for the same overlap argument. All of §3 carries over. For §2, fix the early phase to B. The entire late clock is now common, and its normalized coordinate contains a fixed interval at zero. Construct the packets there with normalized width in $s$ a sufficiently large constant times $\delta$, so that the dose disagreement is at least $\delta$ by the slope bound. Finally, in §1 the terminal shell now has squared width between two positive multiples of $\delta^a$, which leaves the covering argument unchanged. This proves the extension.

**Numerical instance.** [pilot.mjs](pilot.mjs) uses the [three unequal spheres](COMPLEMENTS.md). Write $q_i$ for the integrated diffusion capture on grain $i$ and $D_0=45$ for the total reduced mass. The first half uses the original coating and diffusion laws. In the second half the allocation in increasing dose fraction $u$ is

$$\frac{d r_i^3}{du}= D_0\frac{\alpha_i q_i}{\sum_j\alpha_j q_j},
\qquad (\alpha_1,\alpha_2,\alpha_3)=(1,1,2(1-u)).$$

The sum of the rates is exactly $D_0$. This is a post-capture redistribution model of declining access. The potential solver still sees three absorbing spheres. Both late phases use the same redistribution. Positive capture on the other spheres keeps the denominator away from zero on compact separated configurations. The test checks rim variation by computation, without an interval certificate for the exact exterior PDE. [Checks](CHECKS.md) reports the finite comparison. The fully coupled study in which A and B continue to grow differently to the end falls under the continuous estimate of §4 given its regularity assumptions. It does not automatically inherit the pilot theorem.
