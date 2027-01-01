# How much of a stone's history can you see through noise?

A grain can keep recording the history of a pocket right up to closure while becoming a terrible place to read the ending. This note gives sharp bounds on the contrast of the hardest pair of histories. The [design theorem](DESIGN.md) uses them to count the rays needed to match a continuous scan. [Reproducible checks](resolution.py) follow the proofs.

## One deliberate simplification

Let $t$ be the fraction of the common dose **remaining**, from 1 at the start to 0 at the end. A spherical tracer grows from radius $R_0>0$ to $R>R_0$. Its radial clock is known and independent of its binary label. Set

$$\Delta=R^2-R_0^2,\qquad x=(R^2-r^2)/\Delta=t^a,\qquad a\ge1.$$

For $a=2$ the last 1% of the dose writes just 0.01% of the squared-radius range. This is a model of declining access. Strict advance continues for every positive interval. A clock genuinely flat on an interval could lose that interval even with perfect data.

Each label history $f$ or $g$ takes values in $\{0,1\}$ with at most $k$ switches, $k\ge1$. The two programs can start in either phase. Write $D=\int_0^1 |f-g|\,dt$ for their disagreement in **dose**, and $H(x)=f(x^{1/a})-g(x^{1/a})$ on the shell, zero elsewhere. A ray at offset $p$ has depth parameter $z=(R^2-p^2)/\Delta$ in $[0,1+\rho]$, where $\rho=R_0^2/\Delta$. Zero grazes the outside. Values above one pass through the seed. The A-length difference in units of $\sqrt\Delta$ is

$$TH(z)=\int_0^z \frac{H(x)}{\sqrt{z-x}}\,dx.$$

For sites $Z$ define the worst detectable contrast

$$E(Z,\delta)=\inf_{D\ge\delta}\ \sup_{z\in Z}|TH(z)|,\qquad 0<\delta\le1.$$

At deterministic absolute error $\eta$ per measurement, $E>2\eta$ rules out two fits disagreeing on $\delta$ or more. If $E<2\eta$, the midpoint of a close pair's readings is consistent with both. These are ideal, phase-specific path lengths. Scattering, refraction and beam width are absent. The [earlier uniqueness theorem](RAYS.md) allows a label-dependent growth rate and an unknown final radius. Those freedoms are **not** assumed in the stability result here.

## Results

Throughout, $\asymp,\lesssim,\gtrsim$ allow positive factors depending on $k,a,\rho$ and any fixed mesh exponent $b$, independent of $N,\delta$. Put $q=k-1/2$.

**Full scan.** For all available rays, $E_{\rm all}(\delta)\asymp\delta^{a/2}$.

**Power mesh.** Fix $b\ge1$ and use $z_j=(j/N)^b$ for $j=0,\ldots,N+k+2$. Take $N$ sufficiently large that the last points fit inside the seed. Then

$$\boxed{E_b(N,\delta)\asymp
\min\left\{\delta^{a/2},\quad N^{bq}\delta^{ak},\quad N^q\delta^k\right\}.}$$

The three limits come from the ideal scan, a hidden packet right at the rim and a hidden packet well inside the shell. Taking more rays close to the rim helps only until the interior becomes the weak spot. Uniform steps in $z$ correspond to $b=1$, equal steps in dose to $b=a$. The mesh refers to **squared offset deficit**, not the physical offset itself.

## 1. Continuous data

Choose a longest interval $[s-L,s]$ on which the difference has one constant nonzero value in dose. There are at most $2k+1$ constant intervals, so $L\ge D/(2k+1)$. Its image $I$ has width

$$L^a\le Ls^{a-1}\le \ell=s^a-(s-L)^a\le aLs^{a-1}.$$

Two elementary Abel identities on any initial segment are

$$T^2H(z)=\pi\int_0^z H(x)\,dx,\qquad
|Tu(z+d)-Tu(z)|\le4\sqrt d\,\|u\|_\infty.$$

The first follows by interchanging the integrals and evaluating the inner beta integral. For the second, the new piece costs at most $2\sqrt d\,\|u\|_\infty$, as does the change of kernel on the old piece. Compare $T^2H$ at the ends of $I$. The change is exactly $\pi\ell$ in magnitude, hence $\|TH\|_{[0,s^a]}\ge(\pi/4)\sqrt\ell$. Conversely, histories differing only on $[0,\delta]$ in dose give at most $2\delta^{a/2}$ on any ray. This proves the first result.

## 2. How to hide a packet

Inside any interval of width $m$ in $x$, split it at fractions

$$u_j=\sin^2(j\pi/(2k)),\qquad j=0,\ldots,k.$$

Let $H$ alternate $+1,-1$ on those $k$ pieces and vanish outside. This is feasible. Starting both labels at zero in increasing $x$, let the first alone flip at entry, both flip at each interior division, and the second alone flip at exit. They then agree, both zero for even $k$ and both one for odd $k$. Each program uses at most $k$ switches. Boundary flips may be omitted.

All moments of degrees 0 through $k-2$ vanish. Substitute $u=(1-\cos\theta)/2$. The alternating sign becomes $\mathrm{sign}(\sin k\theta)$, whereas any polynomial of degree at most $k-2$ times the Jacobian is a linear combination of sines of frequencies 1 through $k-1$. Orthogonality gives the claim, vacuous for $k=1$.

Rays shallower than the packet see zero. A ray deeper than its far end by $g>0$ has

$$|TH|\lesssim m^k g^{-q}.$$

Use the kernel's Taylor expansion to degree $k-2$ and bound the derivative of order $k-1$ on the packet, or simply bound the kernel when $k=1$. All rays also have $|TH|\le2\sqrt m$.

- Place the packet in $[0,\delta^a]$. If $\delta^a\le N^{-b}/2$ the first positive site leaves $g\ge N^{-b}/2$. Otherwise the continuous bound already suffices up to a constant. This gives the second upper bound.
- For **any** $O(N)$ sites there is an empty interval of dose of width $\gtrsim 1/N$ within $[1/4,3/4]$, using the depth coordinate $t=z^{1/a}$. If $\delta$ fits in the first half, put the packet there. Then $m\asymp\delta$ and $g\gtrsim1/N$ for all deeper sites. Otherwise $N^q\delta^k\gtrsim\sqrt\delta\ge\delta^{a/2}$. This proves the third upper bound.

## 3. The local separation lemma

Suppose $I$ is as in §1. Take $k+1$ increasing sites to its right, at distances $O(h)$ from $I$, with spacings comparable to $h$, $\ell\lesssim h$ and $h$ bounded above. Suppose $H$ vanishes from a distance $\gtrsim h$ before the first site through the last site. Earlier intervening layers are allowed. Material beyond the last site is invisible. If the total nonzero width of $H$ is at most $1/2$, then

$$\max_j |TH(z_j)|\gtrsim \ell^k h^{-q}.$$

Constants here also depend on the fixed spacing and distance factors. Without the width condition the bound still holds with one additional factor $\ell/h$.

**Sign count.** Ignoring zeros, every reversal of $H$ uses a switch of **both** profiles. Thus at most $k$ reversals occur. If there are exactly $k$, all switches serve these reversals. The profiles must differ at both ends, and every positive-length zero gap lies at one of those reversals. If their total disagreement width is at most $1/2$, there is a gap of length at least $1/(2k)$. This saves an entire power of $\ell/h$ below.

**Kernel separation.** Keep the part of $H$ visible to all the sites. Let it have $d$ reversals. Select the first $d+1$ sites and put $Z=z_d$ with indexing starting at zero. In the coordinate $\tau=h/(Z-x)$ their kernels are

$$(Z-x)^{-1/2}G_j(\tau),\qquad G_j(\tau)=(1-\lambda_j\tau)^{-1/2},\qquad
\lambda_j=(Z-z_j)/h.$$

The $\lambda_j$ are bounded, separated and nonnegative. On the convex hull of visible support, $\tau$ is bounded, positive and $1-\lambda_j\tau$ is uniformly bounded away from zero by the clean margin. Choose one root $r_i$ in the $\tau$ coordinate at each sign transition, taking the midpoint in $x$ of any intervening gap.

There are unit Euclidean norm coefficients $c_j$ such that $G=\sum c_jG_j$ vanishes at these $d$ roots, has the sign of the visible difference, and satisfies

$$|G(\tau)|\gtrsim\prod_{i=1}^d|\tau-r_i|.$$

Here are the details behind uniformity even as roots coalesce. A nontrivial combination of $d+1$ such functions has at most $d$ zeros with multiplicities, including endpoints. Indeed divide by one term's basis function and differentiate. For basis exponent $-\nu$, the derivative of each ratio is
$\nu(\lambda_j-\lambda_0)(1-\lambda_0\tau)^{\nu-1}(1-\lambda_j\tau)^{-\nu-1}$.
Remove the common factor and induct by Rolle, starting at one term. Therefore the $d$ homogeneous conditions suffice, the selected zeros are simple and an overall sign works. If the displayed bound failed, take a convergent subsequence of the nodes, roots, evaluation point and unit coefficients. All kernels and derivatives converge on the limiting interval and a neighborhood, since denominators stay positive. Repeated roots in the limit impose zeros with multiplicity by Rolle. The quotient by the product is the divided difference of order $d$ at the roots and evaluation point, continuous through coincident arguments by the integral formula for divided differences. A zero limit would impose one further zero, counted with multiplicity, contradicting the bound for the limiting unit combination.

**Integration.** On the middle half of $I$, every transition is at distance at least $\ell/4$ in $x$. Its distance in $\tau$ is $\gtrsim\ell/h$ by the formula for $\tau$ and $Z-x\asymp h$ there. Indeed for a root at $y$ the distance is $h|x-y|/((Z-x)(Z-y))$, bounded below by a constant times $\min(1,|x-y|/h)$. When $d=k$ all reversals are visible and the midpoint of the large gap gives a constant lower bound for one factor. Thus at most $k-1$ small factors are needed. The combination of the measured integrals has one sign throughout the visible support, with magnitude at least a constant times

$$\frac{\ell}{\sqrt h}\left(\frac{\ell}{h}\right)^{k-1}.$$

The coefficient norm bounds this combination by a constant times the largest reading. Omitting the large-gap argument costs at most one additional power. This proves the lemma.

## 4. Matching lower bound on the power mesh

First suppose $b\ge a$. Take $s,L,\ell$ from §1 and define

$$h=N^{-1}(s^{a/b}+1/N)^{b-1}.$$

Up to $s^a$ the largest gap is $O(h)$. When $\ell\ge C h$ for a large enough fixed $C$, §1 and the half-Hölder bound on $TH$ give a mesh reading $\gtrsim\sqrt\ell$.

Otherwise $\ell\lesssim h$ and

$$L\lesssim N^{-1}(s^{a/b}+1/N)^{b/a-1}.$$

For $s\ge N^{-b/a}$ divide the width bound by $s^{a-1}$. For smaller $s$ use $L\le s$. In dose the grid has points $(j/N)^{b/a}$. Its spacings after $s$ are nondecreasing and at least a constant times the right side. Each of the at most $2k+1$ occupied intervals has length at most $L$ and hence blocks only a bounded number of cells after $s$. Consequently within a bounded number of successive cells there are $k+1$ consecutive empty cells. Use their right endpoints. If the grid hits the seed first, the extra $k+2$ sites there supply this group. In either case all these nearby spacings in $x$ are comparable to $h$, with distances $O(h)$ from $I$, by the power mesh formula. The total nonzero width is at most $a(2k+1)L$, below $1/2$ for large $N$ since $L^a\le\ell\lesssim h\lesssim 1/N$.

By §3 the measured contrast in the small-interval case is at least of order

$$\ell^k h^{-q}\gtrsim L^k N^q s^{(a-1)k}(s^{a/b}+1/N)^{-(b-1)q}.$$

The logarithm of the right hand side is concave as a function of $\log s$ since the log of a sum of exponentials is convex. Its minimum on $L\le s\le1$ lies at an endpoint. At 1 the bound is comparable to $L^kN^q$. At $L$, distinguish $NL^{a/b}\le1$ from $NL^{a/b}>1$ to get at least a constant times $\min(L^{ak}N^{bq},L^{a/2})$. In the large-interval case $\sqrt\ell\ge L^{a/2}$ already. Use $L\ge\delta/(2k+1)$ to finish.

For $1\le b<a$, change dose coordinate to $v=t^{a/b}$. The disagreement measure in $v$ is at least $\delta^{a/b}$, since the derivative is increasing and the smallest image measure occurs at the beginning of the coordinate interval. The clock is now $x=v^b$, so apply the case already proved. Its third term $N^q\delta^{ak/b}$ is at least the minimum of the first two, as is seen by considering $N\delta^{a/b}$ above and below one. This proves the claimed lower bound in all cases. □

## Related problems

[Deutsch, Notea and Pal](https://doi.org/10.1364/AO.28.003183) reconstruct piecewise constant radial profiles by peeling. [Zhang and Schaeffer](https://arxiv.org/abs/1806.09451) study Abel stability for bounded variation. [Batenkov, Goldman and Yomdin](https://academic.oup.com/imaiai/article/10/2/515/5820889) study near collisions for band-limited point sources. Here the target is the worst **sampled** path-length difference of two bounded-switch programs at prescribed dose disagreement. These comparisons locate the question. They do not establish priority for either theorem.
