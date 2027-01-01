# Spatial shifts in a specimen with changing baths

Start the [frozen finite-volume law](MINERAL.md) from clean on the unit
cube, with $h=1/n$, even $n\ge4$. Use any finite sequence of allowed
pulses of total duration $T$. The following bound holds in exact
arithmetic at every transport and reaction endpoint, including the
interior fields just before a change of baths. It compares **two
locations in the same experiment**. No smoothness across bath patches
is assumed.

Reflect all cell arrays evenly across the six faces and repeat with
period two in each coordinate. Thus indices are in
$(\mathbb Z/(2n\mathbb Z))^3$. In one coordinate the first $n$ values
are followed by the same values in reverse order. A shift by any integer
vector $z$ acts by $(S_z u)_x=u_{x+z}$. Put

$$
s_i=h\min_{q\in\mathbb Z}|z_i+2nq|,\qquad
r=\sum_i s_i,\qquad W=\sum_i\sqrt{s_i}.
$$

**Spatial bound.** For any one of the dissolved fields or the solid,
write $u$ for its reflected values at any of these times. Then

$$
\|S_z u-u\|_\infty
 \le \min\big(B,\ A(z)\exp(220LT)\big)
 \le \sqrt r\,\exp\!\big(O_T((\log n)^{3/4})\big).
$$

Here are explicit constants. Logarithms are natural.

$$
\begin{aligned}
B&=1.023, & d_*&=0.0015, & \alpha&=0.4,\\
I&=\alpha^{-1}\log(8n^3),&
R&=T/2+\sqrt{2TI/d_*},&
N&=\sqrt{2IR/d_*},\\
J&=108R+54T,&
C&=\sqrt{(B^2+2BJ)/\alpha}+2B/\alpha,&
L&=2+120C\sqrt I,\\
A(z)&=324NW+2000C\sqrt I\,r .
\end{aligned}
$$

In particular the bound for a displacement by one cell is
$h^{1/2}\exp(O_T((\log n)^{3/4}))$. The bound can lose all information
at fixed macroscopic distances. Its use is at distances shrinking with
the mesh.

## Plane traces for a general density

The next estimates require no evolution equation. Use time weights
$\delta_k>0$ with sum at most $T$ and nonnegative densities $p=p^k$
on the reflected grid with $h^3\sum_x p_x\le M$ at each time. Give
each nearest-neighbor edge a coefficient $d_{xy}\ge d_*$ which may
vary with time. Suppose

$$
\sum_{k,xy}\delta_k h\,d_{xy}
  \frac{(p_x-p_y)^2}{p_x+p_y}\le I_p.
$$

Count each undirected edge once, with zero contribution for $0/0$.
Set $R_p=MT/2+\sqrt{2MTI_p/d_*}$ and $N_p=\sqrt{2I_p R_p/d_*}$.
For the parallel planes $\Pi_l$ of constant coordinate along axis $a$,

$$
\sum_k \delta_k \max_l h^2\sum_{x\in\Pi_l}p_x\le R_p.
$$

Moreover, for any one such plane $\Pi$ and integer shift $z$,

$$
\sum_k\delta_k h^2\sum_{x\in\Pi}|p_x-p_{x+z}|
 \le N_p\left(\sqrt{s_a}+3\sum_{i\ne a}\sqrt{s_i}\right).
$$

Both results also bound sums over subsets of a plane. The plane index
may change with time.

**Proof.** The plane masses $h^2\sum_{x\in\Pi_l}p_x$ average at most
$M/2$ over the $2n$ layers. Their maximum exceeds the average by at
most $h^2\sum_x|p_{x+e_a}-p_x|$, where $e_a$ is a unit index vector.
Cauchy–Schwarz over edges and times bounds the integrated excess by
$\sqrt{I_p}$ times the square root of

$$
\sum_{k,x}\delta_k h^3
 \frac{p_x+p_{x+e_a}}{d_{x,x+e_a}}\le 2MT/d_*.
$$

For a normal shift by $q$ layers in either direction, $0\le q\le n$,
telescope across those layers. The same inequality restricted to the
$q$ successive layers of normal edges gives at most
$\sqrt{I_p}\sqrt{2qh R_p/d_*}=N_p\sqrt{qh}$. Each endpoint layer
contributes at most $R_p$ after time integration.

For a tangential shift by $q>0$ layers, insert a detour of $l$ steps
in the normal direction, the tangential displacement there, and
the reverse normal displacement. Average over $l=0,\ldots,q-1$.
The two normal terms cost at most $2N_p\sqrt{qh}$ since the tangential
shift permutes a full plane. On each detour plane telescope the
tangential displacement into $q$ one-step differences. On summing
over the full plane these $q$ sums are identical by translation, so
the average leaves one sum on each of $q$ planes. Cauchy–Schwarz on
this slab gives another $N_p\sqrt{qh}$. Negative displacements use
the reversed direction. The zero shift costs zero. Splitting a
general shift into its coordinate displacements proves the result
since translations send a full plane to a parallel full plane.

**Averaged shifts.** For any fixed probability distribution on shifts
one can take the average of these trace bounds. Jensen's inequality
allows each $\sqrt{s_i}$ on the right to be replaced by
$\sqrt{\mathbb E s_i}$. This also covers a real displacement with
trilinear interpolation of the reflected array. Use the same convex
combination of integer shifts at every point. In each coordinate the
shortest periodic distance is linear between successive grid offsets,
so its mean under the interpolation weights is the distance of the
real displacement.

**Restriction from a graph with baths.** If a nonnegative density on
the physical cells and attached baths has total volume mass at most
one, restrict it to the cells and extend by reflection. For the
unscaled extension take $M=8$ and $I_p$ equal to eight times any
bound on the original integrated edge sum including baths. On an
attached edge use the original conductance
$h^2/(1/8+h/(2D_{\rm cell}))$ in place of $h d_{xy}$. Indeed
each interior edge occurs eight times with its reflected coefficient,
the seam differences vanish and the discarded bath edges contributed
nonnegative terms. Equivalently divide the reflected density by eight
and use $M=1$ and the original edge bound, then multiply the resulting
trace estimates by eight for the unscaled density. This use of the
lemma does not require a stochastic evolution on the restricted cells.

## Cell transport and the exterior source

For solid $m$ and substrate $g$, let
$D=g[0.01+0.99(1-m/0.25)^3]$. Across a cell edge use the harmonic
mean $d_{xy}$ of its two diffusivities, so $d_*\le d_{xy}\le1$.
At a step of length $\delta=\delta_k\le1/(10n^2+256)$ the cell-only
transport operator on the torus is

$$
(P_k u)_x=u_x+\frac{\delta}{h^2}
             \sum_{y\sim x}d_{xy}(u_y-u_x).
$$

The reflected neighbor just across a physical wall has the same
value, so this adds zero transfer at that wall. The operator is
self-adjoint for $\langle p,u\rangle=h^3\sum_xp_xu_x$ and stochastic
with diagonal at least $\alpha$. The actual exterior transfer is
included separately. With $u=(a,b,\text{tracer})$ let

$$
\begin{aligned}
u_k^*&=P_k u_k+\delta_k f_k,\\
u_{k+1}&=u_k^*-\delta_k(\mathcal R_k,\mathcal R_k,0),\\
m_{k+1}&=m_k+\delta_k\mathcal R_k.
\end{aligned}
$$

The rate $\mathcal R_k$ is evaluated at $(u_k^*,m_k)$. At each exterior
cell face the source for a component is $h^{-1}$ times

$$
\frac{w_{\rm bath}-u_{\rm cell}}{1/8+h/(2D_{\rm cell})}
$$

on an attached port, zero otherwise. Use the actual concentrations
before transport. At a corner add the contributions of all incident
faces. On the torus these sources occupy twelve planes, four per axis
at indices $0,n-1,n,2n-1$. Each plane's source has absolute value
at most $9/h$.

For clarity, full cell and bath transport in the actual run is convex.
The step bounds on outgoing rates are $9n^2$ for cells and 40 for
baths. Reaction preserves $a-b$, whose magnitude stays at most one.
Writing $K=0.0225$, the extent $q$ to equilibrium satisfies
$ab-K=q(a+b-q)$ with $q\ge-0.15$. The numerical fraction of this
extent is at most $32\delta(a+b+0.15)<1$ on $[0,1.3]^2$. Hence the
larger concentration stays at most $(1+\sqrt{1+4K})/2<B$ by induction
from inputs in $[0,1]$. Tracer stays in $[0,1]$ and $0\le m\le0.25$
since precipitation and dissolution use at most fractions
$128\delta\,1.3^2$ and $128\delta K$ of the available capacities.
These bounds justify $9>8B$ in the face estimate.

The rate is $32(ab-K)$ times $1-m/0.25$ for positive excess and
$m/0.25$ otherwise. On the same ranges $|\mathcal R_k|\le54$ and

$$
|\Delta\mathcal R|\le
 220\big(\|\Delta u^*\|_\infty+|\Delta m|\big),
$$

since the product changes by at most $2.6\|\Delta u^*\|_\infty$,
the slope in excess is at most 32 and the absolute solid slope is at
most $128(1.3^2-K)$.

## Coefficient changes under reflection and translation

The reflected substrate obeys $\|S_zg-g\|_\infty\le75r$. To verify
the constant for [the sampled geometry](src/mineral.rs), the direct
derivative of each warped coordinate is bounded in magnitude by
$1+4(0.09)=1.36$ and its cross derivatives by $0.06$. Along any
coordinate the transverse speed in each of the six channel profiles
is below $1.5$. For the tilted pair $(x,z-0.2-0.6y)$ in warped
coordinates the squared speed is bounded by the largest of
$1.36^2+0.096^2$, $0.06^2+0.876^2$ and $0.06^2+1.396^2$.
The radial derivative of a profile has magnitude at most $8.88$,
by maximizing $(4/0.12)t^3/(1+t^4)^2$ at $t^4=3/5$.
The product rule gives the coordinate bound
$0.85\cdot6\cdot1.5\cdot8.88<75$. Folding each continuous coordinate
by reflection is distance nonincreasing from the period-two circle
to the unit interval. Restricting to cell centers proves the claim
even for shifts through several walls.

Write $Q_k=S_zP_k S_{-z}$, with translated coefficients $d'_{xy}$.
If $d_m$ bounds $\|S_zm_k-m_k\|_\infty$ over the times of interest,

$$
\eta=\max_{k,xy}\frac{|d_{xy}-d'_{xy}|}{\sqrt{d_{xy}d'_{xy}}}
 \le 2000 r+120d_m.
$$

Indeed $g\ge0.15$ gives a bound $500r$ on the substrate log difference.
For $v=1-m/0.25$ the absolute solid derivative of $\log D$ is
$11.88v^2/(0.01+0.99v^3)\le30$, by maximizing on $[0,1]$.
Thus the log difference of the diffusivities is at most $500r+30d_m$.
A ratio bound passes through reciprocals, sums of positive resistances
and inversion, so the same log bound holds at each face. The face log
difference $l$ in absolute value also satisfies $l\le\log(1/d_*)$.
On this interval $2\sinh(l/2)\le4l$ by convexity and the endpoint
values. This proves the relative estimate.

## Testing the translated solution against a backwards density

Fix an arbitrary prefix of $j$ steps, numbered $0,\ldots,j-1$, and
any target cell $i$.
Use the unit-mass density $p^j=e_i/h^3$ and propagate backwards with
$p^k=P_k p^{k+1}$. There is no reset of this density at pulse changes.
The **cell** trajectory is continuous across those changes. All bath
effects, including replacements, are already in the source arrays.
For each step below write $p=p^{k+1}$ and let $\Delta$ denote an edge
difference. Space-time edge sums count undirected edges once per step.

The backwards density has volume mass one and satisfies

$$
F=\sum_{k,xy}\delta_k h d_{xy}
       \frac{(\Delta p)^2}{p_x+p_y}\le I.
$$

To see this, apply Jensen's inequality to $x\log x$ in each row of
$P_k$. The gap dominates the variance of $\sqrt p$ in that row
because $x\log(x/y)-x+y\ge(\sqrt x-\sqrt y)^2$ for row mean $y>0$.
After setting $s=\sqrt{x/y}$ the difference is
$2ys(s\log s-s+1)\ge0$, with the limiting value at zero. A zero row
mean contributes zero. Pairing the diagonal entry with every other
entry in the variance gives at least
$\alpha\sum_y(P_k)_{xy}(\sqrt{p_x}-\sqrt{p_y})^2$ at vertex $x$.
Since $(\sqrt a+\sqrt b)^2\le2(a+b)$, summing in volume over both
orientations and in time bounds $\alpha F$ by the entropy loss.
The initial backwards entropy is $\log(n^3)$ and the final one
is at least $-\log 8$ by Jensen on volume eight.

Apply the trace lemma with $M=1$ and $I_p=I$ to any component of the
source. It gives

$$
\begin{aligned}
\sum_{k<j}\delta_k\langle p,|S_z f_k|\rangle &\le108R,\\
\left|\sum_{k<j}\delta_k\langle p,f_k-S_z f_k\rangle\right|
 &\le324NW.
\end{aligned}
$$

For the first line a shift simply moves each supporting plane. For the
second move the translation onto the density, pairing
$p-S_{-z}p$ with the original $f_k$. Each of twelve planes costs at
most $9\cdot3NW$. This is where it matters that both fields are from
one actual run. The source may vary arbitrarily across a plane within
its magnitude bound. Replacing a bath with another creates no extra
term.

Now take one scalar component of $v_k=S_z u_k$. It satisfies
$v_{k+1}=Q_k v_k+b_k$, where $b_k$ includes the translated source and
the signed reaction addition for this component. We have
$\sum_{k<j}\langle p,|b_k|\rangle\le J$. The same bound holds for
a prefix ending just after transport, with the last reaction omitted.
Define the weighted gradient sum

$$
Y^2=\sum_{k,xy}\delta_k h d'_{xy}(p_x+p_y)(\Delta v_k)^2.
$$

The diagonal variance bound now applied to $Q_k$ gives

$$
\alpha Y^2
 \le\sum_{k<j}\langle p,Q_k(v_k^2)-(Q_k v_k)^2\rangle
 \le B^2+2BJ+2B\eta\sqrt I\,Y.
$$

Indeed, replacing $(Q_k v_k)^2$ by $v_{k+1}^2$ costs at most $2BJ$
because both $Q_k v_k$ and $v_{k+1}$ are bounded by $B$. Replacing
$Q_k(v_k^2)$ by $P_k(v_k^2)$ costs at most $2B\eta\sqrt I\,Y$ by
$|\Delta(v_k^2)|\le2B|\Delta v_k|$, Cauchy–Schwarz and the edge formula

$$
\langle p,(P_k-Q_k)w\rangle
 =\sum_{xy}\delta_k h(d'_{xy}-d_{xy})\Delta p\,\Delta w.
$$

The remaining terms telescope by self-adjointness and the backwards
recursion. The same edge formula bounds the entire contribution of
$(P_k-Q_k)v_k$ to the final tested difference by $\eta\sqrt I\,Y$.
Solving the quadratic inequality for $Y$ shows that if
$\eta\sqrt I\le1$ then this contribution is at most $C\eta\sqrt I$.

## Closing the solid feedback estimate

Put $Z_0=0$ and

$$
Z_k=\sum_{l<k}\delta_l\|S_z\mathcal R_l-\mathcal R_l\|_\infty.
$$

Then $\|S_zm_k-m_k\|_\infty\le Z_k$ since the initial solid is zero.
Test the liquid difference up to and including transport of step $k$
with the density above. For each coordinate the initial difference is
zero. The earlier reaction terms cost at most $Z_k$ by unit mass.
The source difference costs at most $324NW$ and the transport
coefficient term at most $C\sqrt I(2000r+120Z_k)$ provided
$\sqrt I(2000r+120Z_k)\le1$. In total,

$$
\|S_z u_k^*-u_k^*\|_\infty\le A(z)+(L-1)Z_k .
$$

The rate bound then implies

$$
A(z)+LZ_{k+1}\le(1+220L\delta_k)(A(z)+LZ_k).
$$

If $A(z)\exp(220LT)\le B$, this induction is valid from the first
step. Indeed $\sqrt I(2000r+120Z_k)\le(A(z)+LZ_k)/C\le B/C<1$
at each use. Thus $A(z)+LZ_k\le A(z)\exp(220LT)$ for every prefix.
Including the last reaction in the tested liquid difference adds at
most $Z_{k+1}-Z_k$ and yields the same bound with $Z_{k+1}$. The solid
is already controlled by $Z_{k+1}$. When $A(z)\exp(220LT)>B$ the
field ranges alone suffice. This proves the explicit estimate.

Finally $R=O_T(1+\sqrt I)$, $N=O_T((1+I)^{3/4})$,
$C=O_T((1+I)^{1/4})$ and $L=O_T((1+I)^{3/4})$. Since
$W\le\sqrt{3r}$ and $0\le r\le3$, the stated asymptotic bound follows.

**One-step consequence.** Let $\omega_h$ denote the explicit bound
for a single cell shift. Each of the six internal neighbor differences
is at most $\omega_h$, and at most three exterior terms occur at a
cell. Hence $\|u_k^*-u_k\|_\infty\le0.6\omega_h+2.7h$. The subsequent
liquid and solid increments are each bounded by $54\delta_k$. Within
a pulse each bath component moves by at most $40B\delta_k$ per step.
Bath replacements have no such continuity requirement.
