# How far one more ray reaches at the quartic threshold

The earlier [finite bounds](../../lean/growth-order/GrowthOrder/Budget.lean) imply a logarithmic ray count at $a=4$. At the study threshold they placed the exponential base somewhere between 2 and 4097. The new [Lean proof](../../lean/growth-order/GrowthOrder/Quartic.lean) fixes the base at **17** and gives its dependence on the threshold. This is a result for two opposing equal halves in squared depth. See the [literature comparison](PRIOR-ART.md) for the preceding work on this response.

## The claim

Write $u$ for start position in units of one dose difference, $x=u^4$ for squared depth, $m=(u+1)^4-u^4$ for packet width, and $T\ge1$ for total squared depth. A packet fits when $u\ge0$ and $(u+1)^4\le T$. The same set of rays $z\in[0,T]$ must detect **every** packet that fits. Its location is unknown. A ray detects it when $D_m(z-x)\ge c$, where

$$D_m(d)=\left|\sqrt{d_+}-2\sqrt{(d-m/2)_+}+\sqrt{(d-m)_+}\right|.$$

Let $N(T,c)$ be the minimum size of such a set. For every $0<c\le1/64$, put $B=1+c^{-2/3}$. For every integer $n\ge0$ the checked implications are

$$T\le B^n \ \Longrightarrow\ N(T,c)\le n+4,\qquad
N(T,c)\le n \ \Longrightarrow\ T\le16 B^n.$$

In the second implication, a smaller nonempty design can be padded by repeated rays. The Lean theorem `quartic_threshold` uses $(1/c^2)^{1/3}$ for $c^{-2/3}$. It states the two bounds directly in terms of existence of scans. Reading off the ray count gives

$$\max(1,\lceil\log_B(T/16)\rceil)\le N(T,c)\le \lceil\log_B T\rceil+4.$$

For example, setting $c=1/64$ gives $B=17$. The checked corollary `quartic_window` rules out $n$ rays for $T=17^{n+1}$ and supplies $n+5$. Thus $T=17^{100}$ requires at least 100 rays and at most 104. This illustration concerns the leading constant. The exact integer optimum at each finite $T$ is still open here.

In the original units $T=\delta^{-4}$ and the threshold for the half-chord difference is $c\delta^2$. Thus the leading term is $4\log(1/\delta)/\log(1+c^{-2/3})$. The signal target shrinks as we refine the resolution. The base does not assert that each individual ray multiplies reachable depth by exactly 17, or that real detectors have this sensitivity.

## Where the constant comes from

For $d\ge m$ write $p=\sqrt d$, $q=\sqrt{d-m/2}$ and $r=\sqrt{d-m}$. Rationalizing twice gives

$$D_m(d)(p+q)(q+r)(p+r)=m^2/2.$$

Every factor lies in $[2r,2p]$. Bounding **both** ends this way sharpens the former upper estimate by a factor of 256 after squaring. [Doublet.lean](../../lean/growth-order/GrowthOrder/Doublet.lean) verifies

$$256D_m(d)^2(d-m)^3\le m^4\le256D_m(d)^2d^3.$$

Define $Q=(m^2/(16c))^{2/3}$. The range $m\le d\le Q$ guarantees detection. Any detection requires $0\le d\le m+Q$, including the part $d<m$ where the response has an internal zero. This brackets the outermost possible hit to within one packet width. At large $u$, $m\sim4u^3$, so $Q\sim c^{-2/3}u^4$ and $x+Q\sim Bx$. The 16 in the denominator cancels the square of the 4 in the width.

## How the bounds survive arbitrary placements

The next steps are finite. No large-$u$ approximation is needed. Put $v=z^{1/4}$ and $\lambda=B^{1/4}\ge2$. The inequalities $4(u+1/2)^3\le m\le4(u+1)^3$ and the preceding bounds give two convenient tests.

- Every successful ray obeys $u\le v\le\lambda(u+1)$. Therefore $v+2$ must hit $[u+2,\lambda(u+2)]$. As $u+2$ ranges from 2 to $T^{1/4}+1$, the [interval bound](../../lean/growth-order/GrowthOrder/Intervals.lean) forces $T^{1/4}+1\le2\lambda^n$. Taking fourth powers yields the claimed necessary bound.
- A ray with $u+1\le v\le\lambda(u+7/16)$ always succeeds. For the upper endpoint, expand $B(u+7/16)^4-u^4\le(B-1)(u+1/2)^4$ at $B=17$. The slack increases with $B$. This puts the ray at or beyond the packet but within $Q$ of its start.

Here is an explicit design when $4096T\le B^n$. Take $z_0=\min(T,5/2)$ to handle $0\le u\le1/4$. Then take

$$z_j=\min\left\{T,\left(9/8+\lambda^j/8\right)^4\right\},\qquad 1\le j\le n.$$

For $u\ge1/4$, the shifted start $y=u-1/8$ lies between $1/8$ and $T^{1/4}-9/8$. Geometric spacing puts a shifted ray $v-9/8$ in $[y,\lambda y]$, including after clipping to the endpoint. The sufficient test holds because $\lambda\ge2$. This uses $n+1$ sites. Since $B^3\ge17^3>4096$, allowing three more geometric steps proves the $n+4$ statement for $T\le B^n$.

## A control that changes the answer

**Separate paper argument.** What if the goal is a fixed fraction $\theta\in(0,1)$ of **each packet's own peak**? For any fixed $a\ge1$, this costs order $1/\delta$ rays. The change of scaling at four disappears.

To see this, set $x=u^a$, $m=(u+1)^a-u^a$ and $T=U^a$, where $U=1/\delta$. The peak is $\sqrt{m/2}$ at $d=m/2$. On $[m/2,m]$ the signed response decreases through zero to $(1-\sqrt2)\sqrt m$. Beyond $m$ the rationalized expression decreases in magnitude. Thus every $d/m$ in $[\theta^2/2,1/2]$ succeeds. In ray coordinates $w=z^{1/a}$ this gives a window inside $[u,u+1]$ of length at least $(1-\theta^2)/(2a)$, since $a w^{a-1}\le a(u+1)^{a-1}\le a m$ there. An equally spaced grid in $w$ suffices.

Conversely, insert $c=\theta\sqrt{m/2}$ into the necessary distance bound above. It gives $0\le d\le C_\theta m$ for a constant $C_\theta\ge1$. Convexity implies $(u+C_\theta)^a-u^a\ge C_\theta m$, hence a single ray can cover only starts in $[w-C_\theta,w]$. Covering $[0,U-1]$ takes order $U$ rays from below. This comparison identifies the importance of the common absolute threshold in the formal result. It has not been mechanized.
