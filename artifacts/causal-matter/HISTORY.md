# How much of the liquid's past has to be stored?

Revision 2. A connector can have infinitely many independent diffusion modes and still require surprisingly little memory at finite precision. This chapter solves a separate information problem from the price of acquiring a moving geometry. It measures the **state of one known connector**, with freely imposed end histories. There is no charge for describing the public equations. The state must work over arbitrarily long finite pasts.

## Experiment and result

Use the unit spatial continuum and unit backward Euler steps in [TRANSIENT](TRANSIENT.md). Initially empty, the tube has storage $0<\sigma\le1$ and known surviving height $0<h\le1$. First impose the same value in $[0,1]$ at both ends each tick. At the cut, switch the endpoints to zero. Predict the entire future sequence of return fluxes at one end with maximum **absolute error** $\epsilon$. Arbitrary past planar thinning is allowed, since every survivor saw the same history. Keeping the present height forever is an admissible worst case among known further nonincreasing schedules. A sealed tube has zero flux cost. The separate account of already entombed solute is excluded.

A finite code of B bits means at most $2^B$ messages. An analogue summary of j reals must be continuous in each finite input cube. Both allow arbitrary decoders. Write $B(\epsilon)$ for the least whole bit count and $E_j$ for the infimal worst error of an analogue summary. Use zero-based indices for singular values, largest first. Use + for **common** ends and − for the **differential** direction. A unit-width input interval in the differential direction can be realized as a variation about a fixed common history, subtracting its known response.
$$
 c_j^+=\frac{(2j)!^2}{2(4j)!(4j+1)!},\qquad
 c_j^-=\frac{2(2j+1)!^2}{(4j+2)!(4j+3)!},\qquad b_j=c_j^\pm\sigma^{2j+1}.
$$
Let $N=\#\{j:h b_j>2\epsilon\}$. Define $P_+(s)=\cosh(\sqrt s/2)$, $P_-(s)=\sinh(\sqrt s/2)/(\sqrt s/2)$ and abbreviate the chosen $P_\pm(\sigma)$ as P. In each direction,
$$
 \boxed{\displaystyle B(\epsilon)=\sum_{j\ge0}
  \left[\log_2\frac{h b_j}{2\epsilon P^2}\right]_++O(1),\qquad
 E_j\asymp h b_j/2 .}
$$
The ratio in the analogue estimate is $1+O(\sigma)$ as $\sigma\downarrow0$ **uniformly in j**. For the per-area past-to-future operator H on square summable sequences, its singular values obey
$$
 s_j(H)\asymp b_j,\qquad
 \lim_{j\to\infty}s_j(H)/b_j=P^{-2},\qquad
 \lim_{j\to\infty}\frac{2E_j}{h b_j}=\frac1{P_\pm(2\sigma)}.
$$
Each limit here is for each fixed storage. The small-storage ratio $s_j/b_j=1+O(\sigma)$ is uniform as well.

At fixed positive storage and height with $L=\log_2(1/\epsilon)\to\infty$, Stirling's formula gives
$$
 N\sim\frac{L}{4\log_2 L},\qquad
 \min\{j:E_j\le\epsilon\}\sim N,\qquad
 B(\epsilon)\sim\frac{L^2}{8\log_2 L}.
$$
Indeed $-\log_2 b_j=4j\log_2 j+O_\sigma(1+j)$ and summation gives the factor one half. For two independently set ends and both returns, both leading counts double. Under sum and difference divided by two, the input square fits inside a fixed product and contains a fixed product of positive widths. The output norm changes by at most a factor two. The product volume argument and the continuous lower bound below work on the corresponding rectangular block with both sets of coordinates.

For $\sigma=(\epsilon/h)^\gamma$, fixed $\gamma>0$, $\epsilon/h\to0$, the bit count in one direction is
$$
 \log_2(h/\epsilon)\sum_{j\ge0}[1-(2j+1)\gamma]_++O_\gamma(1).
$$
The analogue dimension eventually equals the number of strictly positive terms. At equality $c_j^\pm/2<1$ settles the boundary. More generally the j-real threshold is $h c_j^\pm\sigma^{2j+1}/2$ to relative error $O(\sigma)$. The exact common-channel zero-real error is $h\sqrt\sigma\tanh(\sqrt\sigma/2)/2$ by comparing empty and arbitrarily long saturated histories. Thus setting storage to zero before taking high precision can remove an unbounded state cost.

## From the heat equation to a positive moment problem

Let $K=(-\partial_y^2)^{-1}$ with zero Dirichlet ends on $[0,1]$. Use harmonic lifts $\phi_+=1$ and $\phi_-=1-2y$. The spectral measure of K at $\phi_\pm/\sqrt2$ is
$$
 \eta=\sum_k 4a_k\delta_{a_k},\qquad
 a_k=(\pi l_k)^{-2},\quad l_k=2k+1\text{ or }2k+2,\quad k\ge0.
$$
This follows by integrating against the normalized sine functions. For generating variable z let $q=\sigma(1-z)$. The transformed interior for a unit boundary amplitude is $(I+qK)^{-1}\phi_\pm$. Integration against the harmonic lift gives the input at the left end,
$$
 f_\pm(q)=f_\pm(0)+q\int(1+qa)^{-1}\,d\eta(a),\qquad f_+(0)=0,\quad f_-(0)=2 .
$$
The two functions are $a(q)\mp b(q)$ of TRANSIENT. Set $r_k=\sigma a_k/(1+\sigma a_k)$. The magnitude of lag $1+i$ is the ith moment of
$$
 \mu=\sum_k 4r_k(1-r_k)\delta_{r_k}.
$$
Thus the returns at a unit-height port are $Hx$ for the reversed past x padded by zeros, $H_{ij}=\int r^{i+j}d\mu$. This positive Hankel matrix is trace class. Its first row is summable. All the following positive moment identities follow also by finite truncation and passage to the limit.

## Exact scale of the orthogonal directions

Let $d_j$ be the squared norm of the monic degree j orthogonal polynomial for $\mu$. First the corresponding norm for $\eta$ is exactly $c_j^\pm$. Indeed $K^j\phi_\pm/\sqrt2$ is a polynomial of degree $m=2j$ or $2j+1$ with leading coefficient of magnitude $1/(\sqrt2 m!)$ or $\sqrt2/m!$. Prior vectors span all lower degrees of the same reflection parity. The residual is a multiple of the shifted Legendre polynomial with leading coefficient $\binom{2m}m$ and squared norm $1/(2m+1)$. This proves the constants without subtracting small moment determinants.

For $\Delta_n$ the leading n-row moment determinant, Cauchy–Binet expands it as a sum over n-element subsets of the nodes of a Vandermonde square times the selected masses. Under the fractional map $a\mapsto r$, each difference supplies $\sigma/((1+\sigma a)(1+\sigma a'))$, and each mass supplies $\sigma/(1+\sigma a)^2$. Consequently
$$
 \frac{\Delta_n(\mu)}{\sigma^{n^2}\Delta_n(\eta)}
 =P^{-2n}R_n,\qquad
 R_n=\mathbb E\prod_{k\notin S}(1+\sigma a_k)^{2n},
 \quad P=\prod_k(1+\sigma a_k).
$$
Here the probability of S is the normalized original term for $\eta$. Equivalently $\Pr(S)=\det(X_S)^2$ for X the first n normalized polynomial columns in the sine basis, by the preceding orthogonalization. The expressions for $P_\pm$ follow from the sine product or by integrating its logarithmic derivative. $R_0=1$.

**A uniform bound.** Put $\Pi=XX^\top$. Cauchy–Binet applied to $X^\top\operatorname{diag}(1+t_k)X$ gives the generating polynomial of inclusion indicators. In particular $\Pr(k\notin S)=1-\Pi_{kk}$, the squared projection error of the corresponding sine function. When $l_k\le n/4$, approximate the centered sine or cosine by its Taylor polynomial of the permitted parity through degree $2n-2$ or $2n-1$. Taylor remainder through degree $2n-1$ and $(2n)!\ge(2n/e)^{2n}$ give error squared at most $2(e\pi/16)^{4n}$. Except on an event of probability at most $2n(e\pi/16)^{4n}$ all missed a sum to at most $C/n$. Always they sum to at most $1/8$. Thus $\mathbb E\exp(2n\sum_{k\notin S}a_k)$ stays bounded uniformly. Convexity in storage gives $1\le R_n\le1+C'\sigma$. Taking determinant ratios yields
$$
 d_j=b_j P^{-2} R_{j+1}/R_j .
$$
This uniform cancellation matters. Bounding each transformed determinant separately by exponential factors would lose the small-storage transition constants.

**The fixed-storage limit.** Write $T_n=\sum_{k\notin S} a_k$. By the same generating polynomial, the mean is $\operatorname{tr}((I-\Pi)K)$ and the variance is $\operatorname{tr}(\Pi K(I-\Pi)K\Pi)$, since distinct occupancies have covariance $-\Pi_{kl}^2$. In the normalized shifted Legendre basis of the chosen parity with alternating signs, K is tridiagonal. Write $t=2m+1$ at index j. Its diagonal and next off-diagonal are
$$
 A_j=\frac1{4t}\left(\frac1{t+2}+\frac{\mathbf1_{j>0}}{t-2}\right),\qquad
 B_j=\frac1{4(t+2)\sqrt{t(t+4)}} .
$$
To see this take primitives of normalized Legendre polynomials, subtract the mean of each primitive and form their Gram matrix by integration by parts. The primitive has only degrees $m-1$ and $m+1$ before mean removal, with the negative degree absent at zero. Thus $\mathbb E T_n=\sum_{j\ge n} A_j\sim1/(32n)$ and $\operatorname{Var} T_n=B_{n-1}^2=O(n^{-4})$. On the good event above the sum of squares of missed a is $O(n^{-3})$. Hence $2n\sum_{k\notin S}\log(1+\sigma a_k)\to\sigma/16$ in probability and the exponential converges in expectation by the bounded good event and the exponentially small bad contribution. Therefore $R_n\to e^{\sigma/16}$ and $d_j/b_j\to P^{-2}$.

## What survives the choice of coordinates?

For monic $p_j$ of $\mu$, set $S_{ij}=\int r^i p_j\,d\mu/d_j$ (S now denotes a matrix). Then
$$
 H=S\operatorname{diag}(d_j) S^\top .
$$
S is unit lower triangular. If the roots of $p_j$ are $\xi_l$, interpolate $(1-zr)^{-1}$ at these roots and subtract the interpolant. Orthogonality gives
$$
 \sum_{i\ge j} S_{ij} z^{i-j}=
 \frac{\int p_j^2/(1-zr)\,d\mu}{d_j\prod_l(1-z\xi_l)} .
$$
The roots are eigenvalues of multiplication by r compressed to the first j orthonormal polynomials by the three-term recurrence. Their sum is at most $\sum r_k\le\sigma/8$. All the coefficients are nonnegative. The numerator after normalization has order-l coefficient at most $(\sigma/8)^l$. The same holds for the reciprocal product since the corresponding complete homogeneous polynomial is bounded by the lth power of the root sum. Thus $S_{j+l,j}\le(l+1)(\sigma/8)^l$. Both induced 1- and infinity-norms of $S-I$ are at most $15\sigma/49$. This also holds for principal sections, so S and its inverse have uniformly bounded norms $1+O(\sigma)$ including on square summable sequences. Since $d_{j+1}\le r_0^2 d_j$ by the monic trial $rp_j$, the singular estimate up to constants and the uniform small-storage ratio follow.

For completeness the **exact** fixed-storage singular equivalent requires controlling a triangular change of basis more carefully. At fixed offset the jth column tends as $j\to\infty$ to the coefficients of
$$
 \psi(z)=\prod_k(1-zr_k)^{-1}.
$$
Indeed the normalized integral in the numerator tends to one uniformly on $|z|\le2$ by compactness of multiplication by r on this atomic space and orthogonality. Polynomials are dense by uniform approximation on the compact support followed by density of continuous functions. The positive finite compressions increase in dimension, their ordered eigenvalues tend to each $r_k$ by the variational principle and are dominated by it. Summability gives uniform product convergence.

Let $l_j$ be the distance of column j from the span of earlier columns in the square norm. Shift the origin to row j, padding below the original row zero, and use Fourier coefficients on the circle. Each fixed prior shift converges in norm to $z^{-k}\psi$ for $k\ge1$. The limiting distance is one. Indeed $g=\psi/\bar\psi$ has norm one and is orthogonal to all these shifts, and $\psi-g=\psi(1-1/\bar\psi)$ is in their closed span. Finite prior combinations give $\limsup l_j\le1$. For the reverse, minimizing coefficients have uniformly bounded square norm by bounded invertibility. The inner products of g with each fixed prior column tend to zero, and with the current column tend to one. The prior inner products have uniformly summable squared tails, since g has exponentially decaying Fourier coefficients by analyticity on an annulus and the columns have the geometric bound above. Hence $\liminf l_j\ge1$.

Retain columns zero through j. The smallest positive eigenvalue of this finite-rank sum is the reciprocal of the norm of $D^{-1/2}G^{-1}D^{-1/2}$ with diagonal D of retained $d_i$ and G the column Gram matrix. Its last inverse Gram diagonal is $1/l_j^2$. The inverse Gram norms are uniformly bounded. After multiplication by $d_j$, the other blocks have norm $O(\sqrt{d_j/d_{j-1}})=o(1)$ by the factorial scale. The omitted positive operator has norm at most $\|S\|^2 d_{j+1}=o(d_j)$. The variational principle gives $s_j/d_j\to1$.

## Why even nonlinear summaries have a price

For the bit lower bound take N historical controls only. Their first N returns span a parallelotope of volume $h^N\prod_{j<N}d_j$. Each decoded sup ball covers at most $(2\epsilon)^N$. For the upper bound center all past coordinates at one half, including the zero padding before actual history. Quantize each coordinate of $h\operatorname{diag}(d_j)S^\top(x-\frac12)$ separately on its allowed interval to error $\epsilon/\|S\|_\infty$. Decode by S and add the known center. The jth interval has length at most $h d_j\|S\|_1$. Taking ceilings in the number of equal subdivisions costs $O(1)$ in the total log because consecutive $d_j$ decrease by at least a fixed geometric factor. Replacing the factors by $b_j$ and norms by one costs $O(1+\sigma N)$. Encode the tuple with a single integer label to avoid rounding each coordinate up to a whole bit. This gives the leading bit law. We remove the accumulating constant below.

For a j-real upper bound retain the first j centered coordinates without quantization. For the lower apply Borsuk–Ulam to the boundary of the length $j+1$ history cube. A continuous summary gives the same state to two antipodes whose maximum separation is one. Their returns differ by at least $h d_j/(\|S^{-1}\|_1\|S^{-1}\|_\infty)$ using the corresponding principal section. Half that separation is unavoidable even for an unrestricted decoder. This proves the analogue bounds. The common-channel one-half offset is a mathematical decoder constant for an infinite padded history, computable by a geometric series. A translated interval must include the padding value or have a known start time.

### A bounded total rounding loss at the cut

The preceding coordinatewise code costs $O(1+\sigma N)$ extra bits. To obtain the boxed uniform $O(1)$ result, use the volume lower bound on precisely the positive terms of the corrected sum. The determinant is $R_n\prod_{i<n}(b_i/P^2)$ with $1\le R_n\le C$.

For the matching upper bound let n be the least index with $h d_n\le\epsilon/2$. Quantize the **first n centered outputs** directly in cubes of side $2\epsilon$. Use $A=S_{<n,<n}$, $C=S_{\ge n,<n}$ and $D=\operatorname{diag}(d_i:i<n)$. Extend these outputs by $CA^{-1}$ applied to their decoded values and add the known center. Propagated error is at most $15\epsilon/34$. The omitted tail contributes at most $h d_n(64/49)^2/2$, so the combined error is below $\epsilon$. For $n=0$ the known center suffices.

Count only cubes meeting a feasible initial output block. Pull their union back by $(h A D A^\top)^{-1}$. The unit centered cube in n inputs is enlarged by $A^{-\top} C^\top$ applied to the centered remaining inputs, and by the inverse applied to $[-2\epsilon,2\epsilon]^n$. The first enlargement has bounded sum of coordinate widths because the sum of all entries of C is at most $\sum_{l\ge1}l(l+1)8^{-l}$ and the inverse norms are bounded. The second enlargement has total widths at most
$$
 (4\epsilon/h)(49/34)^2\sum_{i<n} d_i^{-1}=O(1)
$$
by the geometric ratios and minimality of n. Since $\prod(1+w_i)\le\exp(\sum w_i)$, the pulled-back volume is uniformly bounded. Therefore the count is at most a universal constant times $\prod_{i<n} h d_i/(2\epsilon)$. Substitute the determinant identity and discard negative log terms. A single integer label for the occupied cubes proves the upper bound including final rounding. Enumerating that codebook may be expensive.

### The sharp continuous-summary constant

Let $s_i$ denote a column of S here, $L_j=\|s_j\|_1$, $A=S_{0:j,0:j}$ including j, $\rho=e_j^\top A^{-1}$ and $a=\|\rho\|_1$. For
$$
 v=S_{:,0:j}A^{-1}\operatorname{sgn}(\rho)^\top/a
$$
the coefficient of $s_j$ is one. Its first block has supremum norm $1/a$ and later entries are at most $(15/34)/a$ by the same triangular bound. Replace column $s_j$ on the left in $d_j s_j s_j^\top$ by $s_j-v$ and keep all earlier terms. Drop later terms. The resulting map has rank at most j. On the centered input cube this gives the upper estimate
$$
 E_j\le (h/2)(d_j L_j/a+O(d_{j+1})).
$$

For necessity allow the first j controls to vary freely, and controls j through K to take a common further free value. Read only the first $j+1$ outputs. The per-height matrix is $A D C$, D now through j inclusive, with
$$
 C=\begin{pmatrix}
 S_{<j,<j}^\top & S_{j:K,<j}^\top\mathbf1\\
 0 & L_{j,K}
 \end{pmatrix},\qquad L_{j,K}=\sum_{i=j}^K S_{ij}.
$$
The same cross-block bound gives $\|C^{-1}e_j\|_\infty=1/L_{j,K}$ and $\|C^{-1}\|_\infty=O(1)$. The last component of $D^{-1}$ is dominant. The induced infinity norm of $(ADC)^{-1}$ is $a/(d_j L_{j,K})+O(1/d_{j-1})$ by bounding both ways around its last rank-one term. Apply the antipodal argument on this smaller cube and let K increase. The leading term matches because consecutive ratios vanish. Finally $\rho$ is the coefficient vector of $p_j$, so $a=\prod_l(1+\xi_l)\to P_\pm(2\sigma)/P$. The column generating function gives $L_j\to P$. Together with the norm limit this proves the displayed continuous-summary constant. The square-space and sup-error constants differ even though the leading factorial is the same.

## Two ways to keep the state current

**Positive, conserving analogue model.** Use j Gaussian nodes and weights for
$$
 \nu=\mu/(1-r)^2=\sum_k4\sigma a_k\delta_{r_k}.
$$
For $j\ge1$ update each node by $v^+=r v+(1-r)x$. The left input per area is $f_\pm(0)x+\sum w(v^+-v)$. Equal-end storage is $2\sum wv^+$. The common state stays in $[0,1]$ for allowed inputs. Both capacity and instantaneous common admittance are exact by degree-one quadrature. After a sweep entomb the removed height times the solved storage. These identities conserve exactly in real arithmetic. A signed differential channel carries no total mass. Positivity here concerns the common channel only.

For moments of $\nu$ the Gaussian errors $\Delta_i$ are nonnegative by Hermite interpolation of monomials on nonnegative nodes. Their sum equals
$$
 \frac1{p_j(1)^2}\int\frac{p_j(r)^2}{1-r}\,d\nu(r)
$$
with $p_j$ monic now for $\nu$. This follows on subtracting the degree $2j-1$ polynomial $(1-p_j(r)^2/p_j(1)^2)/(1-r)$. The sum is $O(b_j)$ by the monic variational principle, comparison of weights, and $p_j(1)\ge1-\sigma/8$. The actual lag errors are $\Delta_i-2\Delta_{i+1}+\Delta_{i+2}$, whose absolute sum is bounded by four times this expression. This gives an attainable flux guarantee for **all** histories with j positive modes. It matches the optimal dimension scale. It does not assert the minimax one-half factor for this constrained implementation.

**Finite alphabet updated online.** Let J be multiplication by r in the orthonormal basis of $\mu$, a nonnegative tridiagonal matrix, and let $u=\sqrt{\mu([0,1])}e_0$. Then $t^+=Jt+ux$ and the old contribution is $u^\top t$. The infinite state lies in $[0,V]$ for nonnegative controls, $V=(I-J)^{-1}u$ with $V_j=\sqrt{d_j}\sum_i S_{ij}$. Clamp each step and round with absolute error $\delta_j=6\epsilon/(\pi^2 h(j+1)^2 V_j)$, setting a coordinate to zero permanently when $\delta_j\ge V_j$. By positivity and symmetry, all propagated errors on any tick are at most $h\sum V_j\delta_j=\epsilon$, regardless of history length. Only finitely many states and their nearest-neighbor updates are needed. The number of binary labels in bits is bounded by the sum law plus $O((N+1)\log(N+2))$ by counting levels of each coordinate. Indeed the added factors are polynomial in j while $b_j$ decreases at least geometrically. Rounding can perturb conservation. This implementation certifies a flux error in exact arithmetic, separately from the conserving analogue model.

## Reproducible numerical checks

The [Rust construction](src/network/exchange/residence/history.rs) works with the Legendre tridiagonal K, applies $\sigma K(I+\sigma K)^{-1}$ and reorthogonalizes the transformed Krylov sequence twice. The starting vector is $\sqrt{\sigma c_0}e_0$ for capacity and its image under $(I+\sigma K)^{-1}$ for flux. Squared monic norms use log products of recurrence coefficients. The [spectrum](evidence/history_spectrum.tsv) compares two spatial padding depths, both parities and three storage levels through direction 96. The box-term column evaluates $(d_j L_j/a)/(b_j/P_\pm(2\sigma))$ by determinant pivots for $I\pm J$ and $L_j=[(I-J)^{-1}]_{jj}/p_j(1)$. These are numerical stability checks on monic norms and asymptotic terms. They do not measure the optimum code or the singular values directly. They never subtract rounded quantities to measure a $2^{-3000}$ flux directly.

[Rolling checks](evidence/history_rolling.tsv) use alternating, constant, draining, binary and fractional controls across 32,768 updates per row. The independent reference differentiates the exact transfer once, then sums 65,536 odd sine modes for each deeper lag through 20. Lag truncation for unit input costs at most $(\sum4r_k)r_0^{20}$ and the largest spectral truncation is bounded by $4\sum_{k\ge65536}a_k^2$. At unit storage a three-real positive model's largest one-port discrepancy was about $1.23\cdot10^{-13}$, while a four-real model reached the precision floor. A 106-bit rolling label at $L=44$ had a maximum measured error $4.32\cdot10^{-14}$. The former uses a linearly shrinking height, the latter the unit height. With a finite flux Jacobi chain of size j the online rounding allowance applies to that chain. Its additional unrounded truncation error is bounded by the Gaussian moment sum above for $\mu$ instead of $\nu$, since the individual lag errors are nonnegative. The example uses 12 coordinates before rounding. No chain length is guaranteed adequate for arbitrary precision. The implementation stores integer labels in unpacked words. Its public coefficients and arithmetic are binary64. The uniform mathematical guarantees rely on the real-arithmetic identities above.

These lower bounds allow independent end histories, with a known profile initially empty. The two-bank system reaches a restricted set of such histories. Its geometry bits and this state cost cannot be added without another argument. Refining time steps at fixed physical diffusivity changes $\sigma$ in the recursion. No uniform continuous-time memory limit follows from this result.
