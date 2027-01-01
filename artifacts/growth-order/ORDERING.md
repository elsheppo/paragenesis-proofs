# What order can change at fixed mass

Two regimes, any finite number of positive spherical seeds, any finite sequence of nonnegative doses. The two totals are fixed separately. All added material sticks, the density is common, and the spheres neither touch nor screen one another. A dose means **material deposited across the whole population**. Exposure time is allowed to differ.

Write the mass of grain $i$ as $v_i=r_i^3$ in units that absorb $4\pi\rho/3$. For a final population $v$ sorted largest first, write

$$P_k(v)=\frac{\sum_{i=1}^k v_i}{\sum_i v_i}.$$

**Claim.** Let A add the same thickness to every sphere. Let B add the same increment of squared radius. For every history $W$ made by interleaving their doses,

$$
P_k(B\to A)\ \leq\ P_k(W)\ \leq\ P_k(A\to B)
\qquad(1\le k\le n).
$$

Here $A\to B$ means all available A, then all available B. All histories have identical total mass. This ordering of every partial sum is called *majorization*. The result also bounds every convex measure of mass concentration such as the sum of squared mass shares. It does not assert a ranking of every pair of mixed histories, every middle grain or every possible statistic.

## Where the rules come from

With cumulative deposited mass $m$ as the independent variable, use

$$\frac{dv_i}{dm}=\frac{w(r_i)}{\sum_j w(r_j)}.$$

Summing the right side gives one. For surface reaction at a common rate per unit area, $w(r)=r^2$. Dividing by $3r_i^2$ gives the same $dr_i/dm$ for everyone. For diffusion to separated perfect absorbers in a common bath, $w(r)=r$. Multiplying the resulting radial rate by $2r_i$ gives the same $d(r_i^2)/dm$ for everyone. The weights change continuously throughout the dose.

A single A step therefore takes $r_i$ to $r_i+a$, with $a$ fixed by the sum of the new cubes. A B step takes $r_i$ to $\sqrt{r_i^2+b}$, with $b$ fixed by that step's budget. Both scalar solves are strictly increasing. Splitting a dose of one type into consecutive pieces has no effect on the endpoint, because the shifts in its own coordinate add. Both maps preserve rank.

## The exchange argument

Run the same two positive doses, in the two orders, starting from any shared population. Label their outputs for a seed of radius $r$ by

$$u(r)=\sqrt{(r+a)^2+b},\qquad v(r)=\sqrt{r^2+d}+c.$$

The A shift $a$ is larger than $c$, and the B shift $d$ is larger than $b$. The same shift costs more on larger spheres. For A the cost is $(r+a)^3-r^3$. For B it is $(r^2+b)^{3/2}-r^3$. Both costs increase strictly in $r$ for positive shifts.

The key fact holds **in two different coordinates**.

1. The radius difference $u-v$ increases strictly with initial radius. Its derivative is

$$\frac{r+a}{\sqrt{(r+a)^2+b}}-\frac{r}{\sqrt{r^2+d}}>0.$$

2. The squared-radius difference $u^2-v^2$ also increases strictly. Its derivative is

$$2a-\frac{2cr}{\sqrt{r^2+d}}>0.$$

In either coordinate a uniform shift in each history preserves the increasing difference, even if the two shifts differ. Thus appending **only A** preserves the first comparison. Appending **only B** preserves the second.

In each comparison the final mass differences have the same signs as the coordinate differences, since both coordinates increase with radius. Going from the smallest seed to the largest, the signs can switch only from minus to plus. The differences sum to zero. Consequently every largest-$k$ mass sum favors the history with A first. With at least two distinct seed radii and two positive doses, the comparison is strict for $k<n$.

### Why this covers arbitrary interleavings

Work from the right end. For the upper bound keep a suffix already sorted as a block of A followed by a block of B. Prepending A simply merges it with the first block. Prepending B gives

$$B_0\ A_*\ B_* \quad\longrightarrow\quad A_*\ B_0\ B_*.$$

Only B follows that exchange. The squared-radius comparison applies and every top sum can only rise. The unchanged prefix supplies the same starting population on both sides. Repeat until the entire word is sorted.

For the lower bound keep a suffix of B followed by A. The only exchange needed is

$$A_0\ B_*\ A_* \quad\longrightarrow\quad B_*\ A_0\ A_*.$$

Only A follows, so the radius comparison makes every top sum decrease or stay fixed. Zero doses can be dropped. This proves both bounds without assuming that arbitrary later dynamics preserve majorization.

## Beyond the two limiting laws

The same argument covers **any two fixed reaction lengths** $\ell_A>\ell_B\ge0$. With $w(r)=r^2/(r+\ell)$ the common shift is in $r^2+2\ell r$. Coating is the limit $\ell_A=\infty$, using $r$ after rescaling. These are idealized versions of the two resistances in [Grebenkov's account of partial surface reactions](https://arxiv.org/abs/1806.11471). A real population may violate the common-bath approximation.

Here is the more general sufficient condition. Choose two smooth increasing coordinates $x$ and $y=h(x)$ for a grain, each extending to infinity. A adds a uniform shift in $x$, B in $y$. Suppose mass is strictly increasing and convex in either coordinate. Suppose $h'>0$ is nondecreasing, and $K=(\log h')'$ is nonnegative and nonincreasing. The mass assumption gives $a\ge c$ and $d\ge b$ by the same shift-cost argument.

In $x$, B acts by $G_b(x)=h^{-1}(h(x)+b)$. Its derivative $h'(x)/h'(G_b(x))$ is at most one and decreases weakly with $b$. It increases weakly in $x$ since

$$\frac{d}{dx}\log G_b'(x)=K(x)-K(G_b(x))G_b'(x)\ge0.$$

Thus $G_b(x+a)-G_d(x)-c$ is nondecreasing. In $y$, A acts by $H_a(y)=h(h^{-1}(y)+a)$. Writing $x=h^{-1}(y)$, its derivative $h'(x+a)/h'(x)$ increases weakly with $a$ and decreases weakly with $y$ since $K(x+a)\le K(x)$. Hence $H_a(y)+b-H_c(y+d)$ is nondecreasing. The same suffix proof works.

For finite reaction lengths, choose $x=r^2/2+\ell_A r$, $y=r^2/2+\ell_B r$. The derivative of mass in either coordinate is $3r^2/(r+\ell)$, increasing in $r$. Also

$$h'(x)=\frac{r+\ell_B}{r+\ell_A},\qquad K(x)=\frac{\ell_A-\ell_B}{(r+\ell_A)^2(r+\ell_B)}.$$

For $\ell_A=\infty$ choose $x=r$, giving $K=1/(r+\ell_B)$.

A further corollary applies outside sphere growth. For continuously shared budgets with weights $v^\alpha$ and $v^\beta$, $0\le\beta<\alpha\le1$, choose $dx/dv=v^{-\alpha}$ and $dy/dv=v^{-\beta}$. Then $h'=v^{\alpha-\beta}$ and $K=(\alpha-\beta)v^{\alpha-1}$. **Spending the more size-biased budget first maximizes all top shares** under these assumptions. The numerical experiment tests the sphere laws. The power-law corollary follows by the argument above.

## Scope

This is a derivation for the stated model. No priority claim is made. New nuclei, dissolving grains, site-specific access, finite travel times, changing density, impingement and depletion by neighboring surfaces require separate analysis. The proof measures final mass concentration. It does not establish a mechanism for agate banding or recover a unique history from an observed stone.
