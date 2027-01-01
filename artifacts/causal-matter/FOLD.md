# A liquid strip can change the leading price of geometry

Revision 2. [CURVATURE](CURVATURE.md) extends the result to disordered inputs and spatially varying residuals. Ask for the first downstream reading of a calibrated pair of growing banks. A small change in opening produces a **quadratic** signal. Let the banks deliver for one more tick, with the same residual geometry in every history. Even after removing the satellite solute, a **linear** signal returns through the remaining liquid. If we also remove that liquid's dissolved contents, the leading sensitivity returns to quadratic. The price has a transition when the surviving height is of order the square root of the requested precision, up to spatial weights. This is an exact cancellation constructed in the spatial continuum, with a specific chemical load.

## One family, three controls

Use [TRANSIENT](TRANSIENT.md) with $\sqrt\sigma=17/8$. Put
$$
 q=a-2,\quad J=b^2-q^2,\quad d(h)=4+qh,\quad
 D(h)=d(h)-b^2h^2/d(h),\quad h_*=\tfrac12,\quad z_i=h_i-h_*=x_i/2.
$$
The first right sides, including first release, are
$$
 e=4+J/16\quad\text{on banks},\qquad
 w=(4q-J-qJ/16)/b\quad\text{on satellites},\qquad
 2\quad\text{at gates and B}.
$$
Subtract $1/36$ for the initial solutes. All are positive. Use initial precursor $1/4$ everywhere in the stores. After the first solve, sweep down to the common height $0\le\rho\le1/4$, then hold. The first uptake pays for every sweep. This is a prescribed residual, separate from the previous feedback law. Choose both gate thresholds $3/4$ for early observation or both $9/8$ for late observation. These choices close both gates at one or both at two throughout the entire input cube.

* **Keep** retains the ordinary inventories.
* **Satellite** additionally transfers all satellite solute to inert inclusions immediately after tick one. It retains the precursor and the liquid remaining in the duct.
* **Both** also transfers the remaining duct solute to inclusions at that instant, leaving the same fluid volume empty of solute.

Each removal is a public intervention with a separate inert account. At every site the earlier swept liquid remains trapped in all three cases. No budget information is supplied to the observer. The signal from the old duct alone can be distinguished by comparing the last two experiments.

## What the observer pays

One bit buys the next consecutive digit of any one $x_i\in[0,1]$. Require exact gate clocks and the entire cumulative B curve through a fixed $T\ge2$ within full interval width $\epsilon$. Write $L=\log_2(1/\epsilon)\ge1$, $m=\min(n,L)$, $M=m^3$. Let $K_s$ be the reduced inverse with all heights s, both gates participating, and all satellites eliminated. Let $k_{si}=(K_s)_{B,i}$. Set
$$
 X_i=\log_2(M k_{si}/\epsilon),\qquad
 (s,r)=\begin{cases}
 (h_*,0)&\text{early},\\
 (\rho,0)&\text{late, Both},\\
 (\rho,\rho)&\text{late, Keep or Satellite}.
 \end{cases}
$$
At the actual input $x=0$, **without telling the observer that input**, the shortest sound prefix transcript C and one constructive reader Q both satisfy, uniformly in $\rho$,
$$
 \boxed{ C,Q=\tfrac12\sum_i \big([X_i]_++[X_i+2\log_2 r]_+\big)+O(M). }
$$
Omit the second term at zero r. The same theorem holds when the target is just the last live B concentration. For only the B increment on any subsequent tick t, replace $\epsilon$ by $\epsilon\,4^{t-\tau}/3$, including in L and M for adjusted $L\ge1$, where $\tau=1$ or 2 is the last live tick. This follows exactly from the isolated recurrence. No later store observation is needed.

For $\rho=1/4$, late Keep and Satellite, the **full linear** estimate $\sum_i[X_i]_++O(M)$ holds on **every** actual input, including extreme binary tails. The early half-price need not hold away from the tuned input. A generic first-measurement derivative can even have the opposite sign there.

### A pointwise bound against disordered alternatives

The following round inequalities suffice. They follow by bounding $\exp(17/4)$ by its positive series through order 36 and the first omitted term times two, or by the series bounds in TRANSIENT.
$$
 .18649<q<.18651,\quad .51493<b<.51494,\quad
 .23036<J<.23039,\quad .9961<w<.9962 .
$$
On $[0,1]$, D is increasing and concave. On $[1/2,1]$, $.062<D'\le.123$. Write $D_*=D(h_*)$. Then $D_*-D(1/4)>.0345$. These follow directly from $D'=q-2b^2h/d+qb^2h^2/d^2$ and $D''=-32b^2/d^3$.

Let $A(h)$ be the reduced first matrix and v be the first bank and core concentrations minus one. With g zero on the core,
$$
 A(h)v=g,\qquad g_i=e+bh_i w/d(h_i)-D(h_i)
     =J z_i^2/d(h_i).
$$
The numerator is exactly a complete square. Positivity gives $v\ge0$ and at its maximum $v<.004$ by row sums and $g_i\le.058 z_i^2$ on banks. This proves the sweep budget. The first gate concentration lies in $[1,1.004]$ and a gate still live on tick two receives at least $1/4$ more, proving the clocks. The satellite value is $y_i=(w+bh_i(1+v_i))/d(h_i)$. Its partial derivative in h at fixed v lies between .106 and .113 on the stated ranges.

Let $K_*=K_{h_*}$, $\Delta_i=D(h_i)-D_*$ on banks and zero on the core. The inverse order gives $v\le K_*g$. We need a uniform reverse bound on **all** rows even if every diagonal changes. For $A_*=K_*^{-1}$ and componentwise squares,
$$
 (A_*v^2)_i=2v_i(A_*v)_i-\kappa_i v_i^2-\sum_j c_{ij}(v_i-v_j)^2
$$
with $\kappa_i$ the row sum and $c_{ij}$ fixed link conductances. Therefore on each bank
$$
 (A_*(v-4v^2))_i\ge (1-8v_i)g_i-\Delta_i v_i+4(D_*+2\Delta_i)v_i^2
 \ \ge\ .95 g_i .
$$
Indeed $\Delta_i\le.123 z_i$ and completing the square costs at most $.123^2z_i^2/64$ while $g_i\ge .055 z_i^2$. The core lower bound is zero. Apply the positive inverse to obtain
$$
 .95 K_*g\le v\le K_*g .
$$
This comparison uses the size of the forcing at the very sites that change the screening. A uniform entrywise lower comparison of the two Green matrices would generally fail at large distance. At a site with $z_i=0$ but another perturbed opening, $\partial_{h_i}v_B=-A(h)^{-1}_{B,i}D'(h_*)v_i<0$.

### Which liquid remembers?

Let $m_1=(a-b^2)/2$, $\ell=b(a-1)/2$, $\alpha_s=bs/d(s)$. Use indicators $I$ for retaining the duct contents and $F$ for retaining satellite solute. The second forcing difference from the all-zero input after satellite elimination is
$$
 V v_i+U(y_i-y_*),\qquad
 V=1+I\rho(m_1+\alpha_\rho\ell),\qquad
 U=I\rho(\ell+\alpha_\rho m_1)+F\alpha_\rho .
$$
Here $y_*=(w+bh_*)/d(h_*)$. The three core loads change by v. The derivative estimate gives $.106z_i\le y_i-y_*\le .113z_i+.123v_i$. With Satellite the coefficient U remains at least $.305\rho$ even though the satellite contributes **zero** old mobile solute. With Both it is identically zero.

For the lower bound at B use $v_i\ge g_i/6$ and the direct linear term. For the upper bound let P project to the banks. The resolvent identity
$$
 K_\rho P K_*=(K_\rho-K_*)/(D_*-D(\rho))
$$
bounds the bank sum by a constant times $K_\rho$. For the three core entries in the column $K_*e_i$, the two gate values sum to four times the B value by the core equation. Every entry of $K_\rho$ is at most $1/2$ and $K_*\le K_\rho$. Thus core propagation adds at most $2.5k_{\rho i}$. It follows on the entire cube relative to zero that
$$
 c_{B,2}(x)-c_{B,2}(0)\asymp \sum_i k_{\rho i}(x_i^2+r x_i).
$$
The earlier signal is nonnegative and bounded by the same upper expression. For early capture alone it is comparable to $\sum k_{*i} x_i^2$. Constants are uniform down to zero residual. Explicit lower terms for the two cases are $k_{\rho i}(x_i^2/512+r x_i/128)$ and $k_{*i}x_i^2/128$, respectively. Cumulative measurements preserve these lower bounds. A single isolated **increment** scales them by the stated factor even if the solid and the earlier history remain unobserved.

### A stronger late result at fixed residual

Take $\rho=1/4$, Keep or Satellite. For any site set $w^{(i)}=A(h)^{-1}e_i$, $\beta_i=g'_i-D'(h_i)v_i$. Then $\partial_{h_i}v=\beta_i w^{(i)}$. The fixed link degree at most 1.5 gives $v_i\le g_i/4+.004(1.5/5.5)$. Since $g'_i\ge g_i$, we have $-.000135<\beta_i<.058$. Differentiating the late value gives
$$
 \partial_{h_i}c_{B,2}=k_{\rho i} U\,\frac{4b(1+v_i)-qw}{d(h_i)^2}+\beta_i R_i ,
$$
where $R_i$ is the B row of $K_\rho$ applied to $w^{(i)}$ weighted on banks by $V+U\alpha_{h_j}$ and on core by one. Here $U>.084$, $V+U\alpha_{h_j}<1.26$. By the preceding resolvent estimate and $A(h)^{-1}\le K_*$,
$$
 0\le R_i\le (1.26/.0345+2.5) k_{\rho i}.
$$
Since $.106(.084)-.000135(1.26/.0345+2.5)>.0036$, we obtain $.003 k_{\rho i}<\partial_{h_i}c_{B,2}<3k_{\rho i}$ everywhere. The first derivative in absolute value at B is bounded by $.058 k_{\rho i}$. Thus ordered endpoint alternatives always give the necessary linear variation on the second reading. For cumulative readings difference the first two doses to isolate it. Any two completions have the linear upper bound by integration. The late all-input conclusion uses both live gates. It does not assume the early derivative has a sign.

### Attainability and the crossover

At the zero input the upper endpoints of the surviving prefixes form one admissible alternative with $x_i=2^{-d_i}$, including dyadic names. Hence soundness requires
$$
 \sum_i k_{si}(2^{-2d_i}+r\,2^{-d_i})\le C_0\epsilon .
$$
The corresponding sufficient condition with a smaller constant follows by enclosing all completions relative to zero. Define $p_i=\max(0,X_i/2,X_i+\log_2 r)$. Partition contributing sites by which term wins. On the quadratic winners AM–GM gives at least $\sum X_i/2-O(M)$ reads, on the linear winners at least $\sum (X_i+\log_2 r)-O(M)$. This uses $N\log(M/N)=O(M)$ in absolute value for subset sizes $1\le N\le C M$. Exponential tails bound the total number of active sites by $O(M)$. Conversely read $\max(0,\lceil p_i+C_1\rceil)$ within a radius $C_2 L$, with sufficiently large constants. Outside that radius the entire tail fits a small part of the error budget. If all read digits vanish use the enclosure just proved. On any nonzero prefix one can fall back to the general linear width bound from the differentiated formula, whose absolute upper bound is uniform even when the derivative changes sign. This constructs one observer that has the displayed price at zero. At fixed quarter-height use the linear allocation directly for the all-input result. Large but finite volumes permit exact public columns. Grounding the exterior on a larger ball gives the same order using $O(M)$ rows, by taking the total omitted walk weight below $\epsilon$ times a small fixed constant. The identity $p_i=([X_i]_++[X_i+2\log_2 r]_+)/2$ gives the claim.

For $n/L\to\infty$, let $Y=L+2\log_2 L$. By the uniform spatial prefactor from [MEMORY](MEMORY.md), summing the two ramps gives
$$
 C,Q=\tfrac12 A(D(s))\left(Y^4+[Y+2\log_2 r]_+^4\right)+O(L^3).
$$
Both ramps have support inside $O(L)$. Replacing the radial logarithm by $\log_2 L$ there costs $O(L^3)$ even if the second ramp nearly vanishes. For $\rho=c\epsilon^\gamma$, $0<c\le1/4$ and $\gamma>0$, late Keep or Satellite has leading coefficient $A(4)(1+[1-2\gamma]_+^4)/2$. At the zero anchor for late Keep or Satellite, the fixed positive residual coefficient is $A(D(\rho))$, strictly more than twice the early coefficient $A(D_*)/2$ since $A$ decreases. At fixed n the asymptotic late to early price ratio at that anchor is two for these two controls and one for Both. Even a tiny positive surviving strip at fixed height in Keep or Satellite gives a different asymptotic coefficient from the completely closed passage. Taking the two limits in different orders matters.

## Checks and scope

[Signal data](evidence/residence_signal.tsv) use $x_i=2^{-d}$ on both sites at $n=1$. With quarter-height, Satellite and $d=12$, $\Delta B_1/x^2$ is about 0.000420, $\Delta B_2/x$ about 0.000141, and the **first post-isolation increment** changes by about $0.000106x$. [Independent spatial refinement](evidence/residence_mesh.tsv) also covers both ordinary and satellite-removal experiments. A fixed spatial mesh can introduce a small spurious first derivative. Estimating a quadratic coefficient by a secant then amplifies that bias like $1/x$.

[Measured reads](evidence/residence_prices.tsv) at $L=36$ and $n=2^{20}$ were 2,026 early, 3,286 after satellite removal, 2,032 after both removals and 2,052 at complete closure. The [centered reader](src/network/exchange/residence/fold.rs) encloses the quadratic residual directly, retains interval end histories, and accepts only a full-width certificate. The lower diagnostic charges the largest marginal reductions needed even with an optimistic grounded kernel and 52-term truncation. Its finite bounds are looser than the asymptotics. Timing is machine-dependent.

A small **uncalibrated** linear term can swamp the fold at sufficiently high precision. The claim is about an attainable family, with exact public loads and stipulated entombment. It supplies no estimate of how often natural rocks realize such a cancellation.
