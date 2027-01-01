# A second switch changes what a finite detector can see

Put a thin terminal shell of A where the other history wrote B. A detector averaging nearby rays sees a smaller signal than a single tangent ray. With two switches something else becomes possible. One history puts A on the outer half and B on the inner half. The other swaps them. The two changes largely cancel inside the detector.

This note quantifies that difference, even allowing the detector to move continuously across the stone. It uses the known, common radial clock of [Resolution](RESOLUTION.md). It is separate from the [pilot theorem](PILOT.md), which concerns ideal rays.

## Result for uniform averaging

Keep $x=t^a$ and $m=\delta^a$. Compare histories differing over at least $\delta$ of the dose. Set $F=TH$ for their normalized difference in A length, zero on negative depths. Let the detector report a moving average

$$Q_B(z)=\frac1B\int_{z-B}^z F(v)\,dv,\qquad 0<B\le1,\quad 0\le z\le1+\rho.$$

This is a uniform bin in **squared offset**, with rays outside the stone contributing zero. For a radial image this is an equal-area annular average. It is not the point spread function of a particular camera. Let $E_B$ be the infimum over eligible pairs of $\sup_z|Q_B(z)|$. Constants may depend on $a,k,\rho$ but are uniform in $B,\delta$.

$$
\boxed{
E_B(\delta)\asymp
\begin{cases}
m/\sqrt{m+B} & k=1,\\
m^{3/2}/(m+B) & k\ge2.
\end{cases}}
$$

When $B\lesssim m$ both scales recover the ideal $\sqrt m$. At fixed positive $B$ and $a=2$, halving a small disagreement divides the worst available contrast by about four in the one-switch class and eight in the two-switch class, in scaling exponent. An extra switch permits cancellation. Additional switches cannot improve that exponent for a uniform bin with sharp edges.

## 1. Oscillation lemma

Let $U(z)=\int_{-\infty}^z F(v)\,dv$ and $q=\|Q_B\|_\infty$. The function $F$ has a bounded number $J=O_k(1)$ of sign changes. Indeed, writing $H$ by its jumps at $x_j$ gives $F(z)=2\sum_j \Delta H_j\sqrt{(z-x_j)_+}$. On each open interval between jumps, a nonzero sum of $d$ active square roots has at most $d-1$ zeros. Divide by one basis function and differentiate as in [Rays](RAYS.md). The remaining exponent becomes $-1/2$ and the same Rolle induction applies. There are only $O(k)$ intervals and active terms per interval. Include the knots themselves in the count.

Consequently for any $v<w\le1+\rho$,

$$|U(w)-U(v)|\le C_k(B+w-v)q.$$

First let $w-v\le B$. Suppose the difference is positive and exceeds $(2J+5)Bq$. Translate the interval backwards by successive multiples of $B$. Each translation changes its increment by at most $2Bq$ since $U(z)-U(z-B)=B Q_B(z)$, including for negative endpoints. Thus the original and the next $J+1$ translates all have increment greater than $Bq$. The gap immediately preceding each must have negative increment, since the whole interval of length $B$ ending at its right endpoint has increment at most $Bq$. This forces more than $J$ sign changes of $F$. The same proof applies to negative differences. Partition longer intervals into lengths at most $B$ to finish.

## 2. Universal lower bound

As in [Resolution §1](RESOLUTION.md), some interval $I$ has constant nonzero $H$ and length $\ell\gtrsim m$. Write its right endpoint as $z$, put $h=\ell/2$, and let $\nabla_h U(v)=U(v)-U(v-h)$. Causal convolution commutes with backward differences. Since $(TU)''=\pi H$ almost everywhere by the Abel identity, with first derivative absolutely continuous,

$$\pi h^2=|\nabla_h^2 TU(z)|=|\nabla_h T(\nabla_h U)(z)|
\le4\sqrt h\,\|\nabla_h U\|_\infty
\lesssim\sqrt h\,(B+h)q.$$

Only values at or before $z$ are needed. Therefore $q\gtrsim\ell^{3/2}/(B+\ell)\gtrsim m^{3/2}/(B+m)$.

## 3. Why one switch is different

Take a longest signed interval in $x$ of length $\ell$. When $\ell\ge1/100$ or $B\le\ell$, §2 already gives $q\gtrsim\ell/\sqrt{B+\ell}$. Otherwise take $d=\min(1/100,\rho/2)$. Immediately after the interval's right end, for a distance $dB$, its own contribution to $F$ has magnitude at least $\ell/\sqrt{\ell+dB}$. If both signs occur, the two one-switch profiles must disagree at both endpoints and agree in the gap, so the only other signed interval is at the opposite end. Its contribution is either invisible or bounded by $2\ell$, since the two intervals are separated by at least $1-2\ell$. This cannot cancel even half the stated lower bound. If there is only one sign, all contributions add.

Thus $U$ changes by at least a constant times $B\ell/\sqrt{\ell+dB}$ over that short interval. Apply §1 to obtain the stronger bound. The seed allowance $\rho>0$ ensures those sites are accessible.

## 4. Examples that attain the bounds

For one switch take the single shell $H={\bf1}_{[0,m]}$. Its ideal contrast is at most $2\sqrt m$. Interchanging the order of integration bounds the average by $2m/\sqrt B$ since any bin integrates the one-sided kernel to at most $2\sqrt B$.

For two or more switches take $H=1$ then $-1$ on the two equal halves of $[0,m]$, zero elsewhere. Again ideal contrast is at most $2\sqrt m$. Now

$$U(z)=2\int H(x)\sqrt{(z-x)_+}\,dx.$$

Subtract $\sqrt{z_+}$ inside the integral, using $\int H=0$. Half-Hölder continuity gives $|U|\le2m^{3/2}$ everywhere. Hence $q\le4m^{3/2}/B$. These constructions and the lower estimates prove both rows. □

## 5. Edge shape matters

For a smooth averaging density $\phi_B(v)=B^{-1}\phi(v/B)$, for example a Gaussian on the depth coordinate, the same $k$-run packet from [Resolution §2](RESOLUTION.md) has

$$\|\phi_B*TH\|_\infty\lesssim m^k B^{-(k-1/2)}.$$

To see this, the smoothed one-sided kernel is $B^{-1/2}K(z/B)$ with $K(s)=\int_0^\infty v^{-1/2}\phi(s-v)\,dv$. Its unscaled derivatives through order $k-1$ are bounded when those derivatives of $\phi$ are bounded and integrable, by splitting the integral at 1. Taylor cancellation through degree $k-2$ gives the estimate. This calculation uses the ideal chord extended to all depths by its integral formula. For a detector with a hard physical endpoint use a smooth compactly supported bin that stays in the accessible range.

This is an **upper bound for a hiding pair**. It does not claim a matching minimax law for Gaussian optics. For $k=2$ and $m\ll B$ even this bound is smaller than the uniform-bin lower scale by a factor of order $\sqrt{m/B}$. A hard detector edge retains information that smooth averaging can suppress.

## 6. One exact example

For the two equal and opposite halves of total width $m$, the unaveraged signal is

$$F(z)=2\left(\sqrt{z_+}-2\sqrt{(z-m/2)_+}+\sqrt{(z-m)_+}\right).$$

It is positive until $2m/3$ and negative thereafter. Beyond $m$ the sign follows from concavity of the square root. Its primitive $U$ stays nonnegative because the first half of the packet contributes a larger square root than the second. Thus for $B\ge2m/3$ the **exact** peak absolute average is

$$\frac{U(2m/3)}B=\sqrt{\frac8{27}}\,\frac{m^{3/2}}B.$$

The bin ending at $2m/3$ attains it, since its other edge is outside the stone. This is the exact optimum for this example. The minimax statement in the box gives orders up to constants.

## Reproduction

Run [aperture.py](aperture.py) with Python 3.10 or newer. It checks the closed forms against quadrature, measures the powers across five decades of squared shell widths, and compares two detector profiles without sampling a rendered image. For the smooth bin it uses $30v^2(1-v)^2$ on $[0,1]$ in units of $B$ and zero outside.

For $m/B=10^{-4}$, measuring lengths in units of $\sqrt B$, the single shell peaks at 0.02 under ideal rays and 0.000199995 under uniform averaging. The opposite halves peak at about $5.4433\times10^{-7}$ under uniform averaging. The smooth bin at $z=B/2$ returns about $1.0104\times10^{-8}$ for those halves. That last number is one location. The 32 independent midpoint integrations agreed with the polynomial and square-root formulas within $3\times10^{-8}$ absolute error on the larger test widths 0.04 and 0.7.
