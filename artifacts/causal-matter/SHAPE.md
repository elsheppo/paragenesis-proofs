# The geometry of the information cost

Revision 1. [NETWORK](NETWORK.md) gives an additive bound by charging the last required digit to the actual, unknown history. Here we compute the **leading constant** in three dimensions and identify a random-medium limit. These are asymptotic statements in the ideal bit model. Uniformity or independence describes the input at which cost is evaluated. The algorithm has no such promise and must still work against adversarial alternatives.

## Two homogeneous corner banks

All tips are actually present with the same rate $r\in[1/2,1]$ at tick one. Assume the adverse-tail condition of NETWORK with $\mu$ fixed or inverse-polynomial in L, or let the continuous tolerance be the smallest scale. Mixed fast and persistent sites are allowed. The rate r and T stay fixed. In particular for r equal to one, take the continuous tolerance as the smallest scale unless every binding adverse direction is available. As $L\to\infty$ let $n/L\to\rho\in(0,\infty]$. With natural logs in the exponent define
$$
 m=\frac{8+5r}{5+3r},\quad
 \phi_m(x)=\max\left\{q\cdot x:\ \sum_{j=1}^3 2\cosh q_j\le 8m+6\right\}.
$$
For **both** the least sound reads C and the constructive Q,
$$
 \lim\frac{Q}{L^4}=2\int_{[0,\rho]^3}
             \left[1-\frac{\phi_m(x)}{\ln 2}\right]_+\,dx .
$$
If instead $n=o(L)$, the result is $Q\sim 2n^3 L$. For unbounded $\rho$ the displayed constant is the volume of the full norm ball $\{\phi_m\le\ln2\}$ divided by 16, or
$$
 A(m)=\frac{(\ln2)^3}{2}\int_0^1\!\int_0^1\phi_m(1,u,v)^{-3}\,du\,dv .
$$
Indeed there are three choices of largest coordinate in the octant, the change to $(t,tu,tv)$ has Jacobian $t^2$, and integrating the linear ramp gives one twelfth of its cutoff cubed.

### Why this norm appears

Compute the B column of the first inverse. At a lattice site with value U, elimination gives $v=U/(5+3r)$ and $u=(2+r)v$. The remaining onsite term is $(2U-u)/U=m$. Write $H=mI+L_{\rm cube}/8$ for the unweighted reflecting cube Laplacian with this shift. By symmetry the feeder-to-feeder link carries zero flux. Gate G feeds the origin through a unit link. Thus
$$
 k_i=(K_1)_{B,v_i}=\frac{(K_1)_{G,B}\,H^{-1}_{i0}}
 {(1+H^{-1}_{00})(5+3r)}.
$$
The prefactor is bounded above and below by fixed positive constants by row sums and a one-edge walk. Only the exponential rate of the lattice Green function is needed. The infinite-volume asymptotic is known in stronger form, including the prefactor, in [Michta and Slade, Sections 1.2 and 1.4.1, Theorem 1.3(i)](https://arxiv.org/pdf/2101.04717#page=5). Their nearest-neighbor denominator corresponds here to mass squared $8m/6$. We give a direct weaker estimate to make the boundary and uniformity explicit.

Let $b=8m+6$. In the infinite lattice the inverse entry is $8/b$ times the sum over all nearest-neighbor walks from zero to i of $b^{-\text{length}}$. For $i\ne0$ the maximizing q in the norm is unique. Strict convexity and the multiplier equation give $\sinh q_j=\alpha i_j$ for a positive scalar. Give unit steps probabilities $p_{\pm j}=e^{\pm q_j}/b$. They sum to one and the drift is parallel to i, of magnitude bounded below uniformly by compactness of the allowed m and directions and exclusion of zero from the maximizing surface. All six probabilities are bounded below. Multiplying the walk sum by $e^{\phi_m(i)}$ converts it to expected visits of that walk to i. Up to a constant times $1+|i|$ steps this is at most linear. Beyond that a bounded-step exponential deviation bound in the drift direction gives a summable tail.

For a lower bound take a real time h so the expected displacement is i. Round each $h p_{-j}$ to its nearest integer, then add $i_j$ to obtain the positive-direction count. By reflection take $i_j\ge0$. The resulting total step count differs from h by at most three, and the six counts differ by bounded amounts from their expectations at that integer time. Stirling's inequalities on this multinomial term give probability at least $c(1+|i|)^{-5/2}$, with finite small distances covered by a direct path. Indeed all large counts are proportional to the total, so the square-root factors contribute power $-5/2$ and the relative-entropy exponent is bounded by the quadratic Taylor remainder near the interior probability vector.

For reflecting boundaries sum infinite-lattice sources at $2n\mathbb Z^3+\{0,-1\}^3$. Reflection in the half-integer faces makes the missing finite-difference terms vanish. The only interior source is zero, which proves the representation by uniqueness, including $n=1$. Every image displacement has coordinate magnitudes at least the original ones. The norm is unconditional and increasing in those magnitudes. Images out to a large fixed multiple of $1+|i|$ number at most polynomially many. Farther ones have a summable exponential tail since $\phi_m$ uniformly dominates a positive multiple of Euclidean distance. The origin image alone gives the lower bound. Consequently
$$
 \ln k_i=-\phi_m(i)+O(\ln(2+|i|))
$$
uniformly in n. Substituting in NETWORK changes the sum by $O(M\log(2L))$ since only $O(M)$ sites can contribute. Homogeneity gives the Riemann limit. Compact support handles $\rho=\infty$. When $n=o(L)$ the log cost per tip is uniformly $L+o(L)$.

## Two disordered banks with interior feeders

Here the public cubes are centered at their feeders (odd side n), rather than starting there. Take $n/L\to\infty$. Couple each bank to a fixed infinite independent identically distributed field on $\mathbb Z^3$, with presence probability $\pi>0$, and conditional on presence independent uniform x. Let $r=0$ at absent tips and use the same onsite function $m_i=m(r_i)$. Define the killing potential
$$
 V_i=\ln((8m_i+6)/6).
$$
Let $\alpha$ be the deterministic Lyapunov norm of the weighted simple walk in this potential, with potential charged at the site before each step. For positive margins and $L\to\infty$,
$$
 \frac{Q}{L^4},\ \frac{C}{L^4}
 \ \longrightarrow\ \frac{\pi}{2}\operatorname{vol}\{x\in\mathbb R^3:\alpha(x)\le\ln 2\}
 \qquad\text{almost surely}.
$$
The centered geometry changes the octant factor by eight. Here $\pi$ denotes a probability. Comparing every killing potential to the two constant extrema places this coefficient in $[8\pi A(13/8),8\pi A(8/5)]$ by walk positivity. This is a theoretical extension. The corner-bank executable does not approximate this random limit by reflecting one octant of random samples.

**Proof.** The centered row at the feeder has diagonal at most $1+2+7/8<4$. The hypotheses and distance sandwich of NETWORK hold with the same dimension. After elimination, for either arm the solution away from the origin equals a scalar multiple of the origin Green column of $H=\operatorname{diag}(m_i)+L_{\rm cube}/8$. The multiplier is the actual feeder column value $(K_1)_{F,B}$ divided by $H^{-1}_{00}$, bounded above and below by path and diagonal bounds independent of the other arm. At v there is the extra bounded factor $1/(5+3r_i)$.

For the infinite matrix the Green entry from zero to i equals the expectation of $\exp(-\sum_{k<\tau_i}V_{X_k})$ on first hitting i, times the diagonal Green entry at i. This follows by expanding the row-normalized walk and splitting each path at its first hit. The diagonal is uniformly bounded above and away from zero. The potential is bounded and strictly positive. [Mourrat, Theorem 1.2(1) and Remark 1.3](https://arxiv.org/pdf/1106.3995#page=3) give almost surely $-\ln H^{-1}_{0i}=\alpha(i)+o(|i|)$ uniformly as $|i|\to\infty$. The moment condition holds by boundedness. Walks affected by the finite boundary must reach distance $(n-1)/2$ and have total weight $O(e^{-c n})$ by uniform killing, in either domain. For $|i|=O(L)$ this is negligible relative to an elementary shortest-path lower bound. Thus one can substitute the deterministic norm with error $o(L)$ uniformly on the contributing ball.

For the gate lower bound, among $O(j^3)$ positions at distance $O(j)$ and all prefixes of depth at most $2j$, the probability of any present uniform tail lying within $j^{-6}$ of either end is $O(j^{-2})$. Sum over integer j. Almost surely, eventually at $j=\lceil L\rceil$ all these depths are balanced. Deeper actual reads can simply be charged directly on those indices because $[\log_2(M F_i)]_+\le L+O_T(\log L)<2j$. Apply AM–GM only on the remaining indices, giving a loss $O(M\log L)$. This reasoning works even along environment-dependent scales because the eventual bound holds simultaneously. Finally the presence indicators, averaged against the deterministic continuous compactly supported ramp $[1-\alpha(x)/\ln2]_+$ at scale L, converge almost surely to density $\pi$ times its integral. Approximate by finitely many rational boxes and apply the strong law, or use bounded independent concentration at integer scales and uniform continuity between them. No independence between a tip's presence and its own actual Green function is assumed. Integrating the norm ramp contributes one quarter of the ball volume per bank.

The inherited facts here are Green decay and the random-potential shape theorem. The proposed link to scrutinize is the limit for **necessary and constructively sufficient geometry reads through irreversible events**, including the one-sided alternatives at a threshold.

## Numerical enclosure and independent verification

[Shape quadrature](examples/shape.rs) solves the multiplier equation by outward bisection. For positive z use the half-angle formula twice and a positive atanh series with a geometric remainder for asinh. Compute ln 2 as twice atanh of one third. Only basic binary64 operations and correctly rounded square root are required. Each square in u,v has a lower bound by evaluating the convex decreasing inverse cube at the average of the four corner norms. Convexity of the norm bounds its average from above by that corner average. For an upper bound, use the supporting plane of the norm at the center and average the four inverse cubes of that affine function at the corners. These two bounds include quadrature error. Compare the [mesh sequence](evidence/shape.tsv).

| Rate | Lower at 512 | Upper at 512 | Independent estimate |
|---|---:|---:|---:|
| 1 | 0.00331134433 | 0.00331135685 | 0.003311350932173 |
| 3/5 | 0.00332809477 | 0.00332810734 | 0.003328101397603 |

A separate reviewer used an 80-decimal fixed-point calculation with Gauss–Legendre orders 24 through 96 on the outward normals. For reproducibility take s on the unit sphere, put
$ q_j=2\operatorname{asinh}(\sqrt{2m}\,s_j)$,
$t_j=s_j\sqrt{1+2m s_j^2}$ and $D=\operatorname{diag}(dt_j/ds_j)$.
The direction of t is the normal, with solid-angle change $\det(D)(s\cdot D^{-1}t)/|t|^3$. Integrate $(\ln 2)^3\det(D)(s\cdot D^{-1}t)/(48(q\cdot t)^3)$ over the sphere. Equivalently use $s_3$ and the tangent w of azimuth on the unit square with factor $16/(1+w^2)$. Both independent estimates are inside the rigorous brackets. The high-precision convergence check is empirical. Neither integral is an experimental observation of the asymptotic regime at small input depths.
