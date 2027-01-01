# Why arbitrarily weak screening can reverse the order

## The experiment

Three unit spheres sit at positions $(-d,0,d)$ along one axis in **three-dimensional** space. Each law deposits 15 units in total. One unit represents a cube of radius in our reduced units. A adds a common radial thickness. B diffuses from infinity to all the absorbing surfaces simultaneously. Each instant's net uptake is redistributed over its own sphere, keeping centres fixed and shapes spherical. This last assumption excludes local shape instabilities.

For $d=6$, coating first leaves the outer pair with 69.433535% of the final mass. Diffusion first leaves them with 69.935699%. The middle is smaller than the two outer grains in both results. Both top sums reverse the independent-grain bounds. Increasing the central seed radius to 1.13 even changes the identity of the largest grain between the two orders.

There is also a result for arbitrary configurations. It explains why separation alone cannot recover a universal ordering.

## A weak-interaction theorem

Place $n$ equal seeds of radius $R_0>0$ at distinct points $p_i/\epsilon$ in 3D, with $\epsilon$ positive and small. Define

$$g_i=\sum_{j\ne i}|p_i-p_j|^{-1},\quad h_i=\bar g-g_i.$$

Positive $h_i$ means less crowded than average. Take any fixed finite schedule of positive A and B doses, with fixed positive totals for each. Suppose $h$ is nonzero. **For sufficiently small positive $\epsilon$, B first maximizes every top mass share and A first minimizes every top mass share among those schedules.** Here each comparison with a distinct fixed interleaving has its own separation threshold. It holds simultaneously for any fixed finite list. No uniform claim over infinitely many schedules or close packings is required.

### 1. The first perturbation of flux

Write $u=1-c$, where $c$ is concentration normalized to one at infinity. Then $u$ is harmonic in the fluid, equal to one on every sphere and zero at infinity. The positive flux $q_i$ is the negative integrated outward derivative of $u$ on sphere $i$, divided by $4\pi$.

$$q_i=r_i\left(1-\epsilon\sum_{j\ne i}\frac{r_j}{|p_i-p_j|}\right)+O(\epsilon^2).$$

To verify the remainder, put point sources of the displayed leading strengths at the centres. Their combined potential on every sphere is $1+O(\epsilon^2)$ uniformly because varying the observation point across a sphere changes each remote inverse distance by $O(\epsilon^2)$. By the maximum principle this bounds the potential error throughout the exterior. In the shell from $r_i$ to $2r_i$, which is clear for small $\epsilon$, the spherical average of the harmonic error has form $a+b/\rho$. Its boundary values are $O(\epsilon^2)$, hence $b=O(\epsilon^2)$, which bounds the flux error on sphere $i$. The radii remain bounded above and away from zero throughout fixed doses.

### 2. A scalar records the order

Write $s=R^3=\sum_i r_i^3/n$ for mean mass, with the geometric density factor suppressed. Then

$$r_i=R+\epsilon h_i L/R+O(\epsilon^2),\qquad L_{\rm initial}=0.$$

Under A, radius differences stay fixed. An A dose of $a$ **per grain on average** sends $L$ to $K(s,a)L$ with $K(s,a)=((s+a)/s)^{1/3}$.

Under B the exact law is $d(r_i^3)/ds=n q_i/\sum_j q_j$. Set $r_i=R+\epsilon x_i+O(\epsilon^2)$, so $\sum_i x_i=0$. Substitution gives

$$\frac{dr_i}{dR}=1+\epsilon(-x_i/R+R h_i)+O(\epsilon^2).$$

Consequently $d(Rx_i)/dR=R^2 h_i$ to first order. A B dose of $b$ per grain on average sends $L$ to $L+b/3$. These expansions remain valid over finite doses by the usual Lipschitz error estimate for the bounded leading vector field. The uniform $O(\epsilon^2)$ remainder above supplies the forcing error.

### 3. Exchange a neighboring pair

The invariant $0\le 3L<s$ holds initially and is preserved by both maps. Compare BA with AB at the same incoming $s,L$. The extra $L$ for BA is

$$[K(s+b,a)-1]b/3-[K(s,a)-K(s+b,a)]L.$$

It is strictly positive. Substitute the upper bound $s/3$ for $L$ and use that $s[K(s,a)-1]$ increases strictly with $s$. This follows from strict concavity of $z\mapsto (1+z)^{1/3}$, whose secant slope from zero decreases as $z=a/s$ increases. All later maps preserve the sign of the comparison. Sorting the schedule therefore gives the two bounds on $L$.

The leading deviation in each mass is $3\epsilon R h_iL$. The sum of the largest $k$ components of a nonzero mean-zero vector is positive for every $k<n$. Taking the largest $k$ is continuous and Lipschitz even at ties. The strict term of order $\epsilon$ thus wins over the $O(\epsilon^2)$ error. This proves the claim. Equal crowding, including a pair of equal spheres, has no first-order signal.

**Prediction.** At fixed initial mean mass $s_0$ the ratio of the BA to AB leading mass deviations or radius differences is independent of arrangement wherever the denominator has a nonzero linear term.

$$\frac{L_{BA}}{L_{AB}}=\left(\frac{s_0+a+b}{s_0+b}\right)^{1/3}.$$

Here $s_0=1$, $a=b=5$, giving 1.2239034103. The computed outer-to-centre radius gap ratio at $d=50{,}000$ is 1.22389213. The gaps vanish as separation tends to infinity. This is a singular case of the [original result](ORDERING.md) because equal grains without shielding remain exactly equal.

## Solver and checks

[shield.mjs](shield.mjs) treats fixed collinear centres and the full exterior field in three dimensions. The expansion around each centre has terms $c_{il}(r_i/\rho_i)^{l+1}P_l(\cos\theta_i)$ with the common axis pointing toward increasing coordinates. Boundary values determine the coefficients by re-expanding other centres' terms in regular harmonics. Expanding on the axis gives binomial coefficients, and axisymmetric harmonicity determines the full expansion. The net capture is $r_i c_{i0}$. A finite degree and Gauss–Seidel iteration approximate the spatial solution. Fourth-order Runge–Kutta integrates normalized mass uptake. The code rejects contact and failed iterations. Close approaches require convergence checks.

[shield.test.mjs](shield.test.mjs) checks a separate bispherical series for two spheres, samples boundary values on three spheres, and refines spatial and integration parameters. Sampled residuals give numerical evidence only. The asymptotic proof uses the exact exterior problem.

For background see [Grebenkov and Traytak on disconnected spherical boundaries](https://arxiv.org/abs/1802.03312), [Banerjee et al. on two conducting spheres](https://arxiv.org/abs/2011.00090) and [Michelin et al. on collective dissolution](https://arxiv.org/abs/1803.07471). Our fixed-budget switching model has its own boundary and growth assumptions. No claim of priority or of mineralogical validation is made.
