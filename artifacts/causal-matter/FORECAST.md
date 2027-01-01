# Forecast the end of an evolving reaction

This [solver](examples/skip/forecast.rs) pays for the history up to a point in the **last** exposure. It can replace the remaining steps by a straight-line forecast inferred from one further step. Reaction, dissolution, finite baths and mobility changes all continue in the reference. This is a numerical shortcut for the [reported readings](SKIP_PROTOCOL.md). An intermediate calculated field from this forecast cannot be used as a physical restart.

## The comparison

Use exact arithmetic for the bound. Start at a paid state with dissolved fields $x$ including baths and mineral $m$ in cells. There are $k$ steps of size $\delta$ left including the first paid probe. Write $q=P_0x$ for that first post-transport state, $x_1=x+\delta v$, $m_1=m+\delta r$ for the actual step. Thus $r=R(q,m)$ in cells and $q=x_1+\delta r$ for each cell reagent. For elapsed time $s=j\delta$ compare the solution to $x+sv,m+sr$. For its next post-transport value compare to $q+sv$. The latest old time used is $T=(k-1)\delta$.

Track the global maximum liquid error $E$ over reagents, a separate tracer maximum, and bounds on mineral errors. Initially all vanish. Assume before a step that mineral error is at most 0.01. The true old mineral lies between

$$
 m_-=\max(0,m(1-2.88T),m+T\min(r,0)-0.01),\qquad
 m_+=\min(0.25,m+T\max(r,0)+0.01).
$$

The first lower bound from chemistry follows since dissolution is at most $2.88m$ per time unit. This interval also covers the clipped affine mineral. Given a bound $p$ on the new post-transport reagent error, require $p\le0.035$. For each dissolved reagent the true post-transport inputs lie between the two endpoints of $q+sv$, enlarged by 0.035, intersected with $[0,1.023]$. These bounds are checked inductively. A failed check cannot authorize a shortcut.

## Chemistry through a saturation switch

Compare the actual reaction inputs with the **first** post-transport state $(q,m)$. The straight segment joining these two physical points stays in the interval bounds, preserves $|a-b|\le1$, and need not stay on one side of saturation. Along each smooth part the derivative of $R$ is $(\alpha,\beta,-\gamma)$ with $\alpha=32 f b$, $\beta=32 f a$, $\gamma=128|ab-0.0225|$. Here $f=1-4m$ or $4m$ on the active branch. Define local bounds

$$
 D_i\ge|\alpha-\beta|,\quad H_i\ge\alpha+\beta,\quad C_i\ge\gamma,\quad
 J_i\ge|\alpha v_a+\beta v_b-\gamma r|.
$$

The routine reaction uses extrema of the intervals and the possible branches. For the dot product, $b v_a+a v_b$ is between the two extrema of $q_bv_a+q_av_b+2s v_av_b$ enlarged by $0.035(|v_a|+|v_b|)$. Every point on the comparison segment uses an intermediate elapsed time and a scaled error, so the same estimate applies. The joined branches are continuous. The affine extrapolation itself need not be a valid chemical state.

Let $M_i$ be a bound on the old absolute mineral error at a cell. Subtracting the two reaction updates and using $1-\delta\alpha,1-\delta\beta,1-\delta\gamma\ge0$ gives

$$
 E'_i\le p+\delta(D_i p+C_i M_i+sJ_i),\qquad
 M'_i\le M_i+\delta(H_i p+sJ_i).
$$

For the first inequality each reagent retains its negative self term and pays the other reagent's derivative in absolute value. For the second, discard only the damping of mineral error. This gives $M_i\le H_i U+J_i V$ where $U=\sum_{r<j}\delta p_r$ and $V=\sum_{r<j}\delta(r\delta)$. Use maxima for the global error and means of $H_i,J_i$ for the mean absolute mineral error. These coefficients are computed once per attempt.

## Bound transport without losing the cancellation

For a moment give each cell its affine mineral and extend diffusivity flat for mineral above 0.25. The affine value never goes below zero since $r\ge-2.88m$ and one attempted span is at most 0.04. With $u_i=1-4m_i$ its relative diffusivity has form

$$
 A_i(s)=1+\lambda_i s+\epsilon_i(s)s^2,\quad
 \lambda_i=\frac{-11.88u_i^2r_i}{0.01+0.99u_i^3},\quad
 0\le\epsilon_i\le c_i=\frac{47.52(1-4m_-)\,r_i^2}{0.01+0.99u_i^3}.
$$

This is Taylor's inequality from the second derivative on the interval, also valid across the flat extension. Let $a_i>0$ be the minimum ratio along this nominal path. Treat an exterior film as a second diffusivity with constant ratio one.

The new conductance divided by the original one is a weighted harmonic mean of the two ratios $A,B$. The initial resistance share $w$ at cell $i$ is $D_j/(D_i+D_j)$ inside and $4/(4+nD_i)$ on a film. With $z=1-w$,

$$
 \frac{1}{w/A+z/B}=wA+zB-\frac{wz(A-B)^2}{wB+zA}.
$$

Its slope is $l=w\lambda_i+z\lambda_j$. Bound the absolute quadratic remainder coefficient by

$$
 C=\max\left(wc_i+zc_j,\,
 \frac{wz\max_{\xi\in\{-Tc_j,0,Tc_i\}}|\lambda_i-\lambda_j+\xi|^2}{w a_j+z a_i}\right).
$$

The two remainder contributions have opposite signs. The true mineral can differ from the clipped nominal one by at most $M_i$. The derivative of log conductance is a resistance-weighted mean of log diffusivity derivatives. Therefore the **additional** error in the ratio is at most $R\max(L_i M_i,L_j M_j)$, with $R$ the larger maximum diffusivity ratio on the two intervals and $L_i$ an upper bound on $|\partial_m\log D|$ there. Use the derivative at $m_+$ if $1-4m_+\ge0.273$, otherwise 30. This follows by maximizing the derivative as in [the energy bound](JUMP.md).

For an oriented row let $g$ denote the original rate on each incident link including the appropriate volume divisor. Let $\Delta x,\Delta v$ be the neighbor minus center differences for a species and $P=\max(|\Delta x|,|\Delta x+T\Delta v|)$. The defect between the actual transport of the nominal liquid and $q+sv$ at that row is bounded by $\delta(sG+FU+BV)$, where

$$
 G=\left|\sum g(\Delta v+l\Delta x)\right|+
 T\sum g(|l\Delta v|+CP),\quad
 F=\sum g RP\max(L_iH_i,L_jH_j),\quad
 B=\sum g RP\max(L_iJ_i,L_jJ_j).
$$

Expand $(1+sl+s^2\epsilon)(\Delta x+s\Delta v)$ and apply $s^2\le sT$. The leading sum keeps its sign until **all** incident faces have contributed. Taking absolute values on individual faces loses the cancellation that makes this estimate useful. For baths use the reverse rate multiplied by $1/(0.05n^3)$. Since the actual transport contracts, adding the previous maximum liquid error to the maximum defect gives $p$. Use a separate calculation for tracer without any reaction.

## From error bounds to readings and work

In a bath-only maximum $b$ the previous error propagates by at most $b+40\delta(E-b)_+$ before adding the bath defect. Let $b_t,E_t$ denote the corresponding tracer bounds, $W$ the total attached bath volume, and $\bar M$ the mean absolute mineral bound. The two affine increments preserve the three total inventories because the first step did. Compute liquid means through this conservation relation. A sufficient bound for the full observation is

$$
 \max(b,b_t,\min(E,W b+\bar M),\min(E_t,W b_t),4\bar M).
$$

Require the bound to stay at most 0.00999 and the predicted readouts to be admissible. A failed attempt keeps the paid probe and takes more genuine steps. A spent bath outside the input range of the fresh-bath API triggers a charged replay of the last pulse. The meter counts the probe and two directed edge sweeps plus scans. The solver divides the original integration into chunks preserving the original step count. Binary64 chunk durations can be adjusted by up to four representable increments to enforce that count. Floating agreement is measured separately. This proof is for real arithmetic.

On the [42 blind trials](evidence/skip_late.tsv) every case reached at least 0.0864 normalized mean mineral. At 32³, 1,352 of the 9,496 **last-exposure** steps were avoided. The whole-history saving after charges was only 1.38%. Across all resolutions 25 trials skipped some steps and 11 saved charged work. See [the comparisons](SKIP.md).
