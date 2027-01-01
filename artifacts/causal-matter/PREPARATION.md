# Skip an early feed and retain its effect on later growth

Take the [original finite-bath law](MINERAL.md) and begin with a sequence of exposures admitting only A, or only B, together with any tracer. The first sequence can supply **all** of the limiting reagent for a later deposit. Accelerate it with a polynomial, keep the resulting spatial field and let the second reagent arrive under the original nonlinear law. The hard part is bounding how the first error changes later reaction, which changes mobility, which changes later supply. This [solver](examples/skip/preparation.rs) pays for that feedback in advance. The later nonlinear steps themselves are still run.

## Claim

Use weighted Euclidean norms with cell weight $n^{-3}$ and bath weight $0.05$. Take all operations in this section to be exact. Let $f$ be the number of initial exposures before both reagents have been supplied, counting their appearance anywhere in the schedule so far. From a clean start the solid and absent reagent stay zero through this prefix. Use the polynomial below on selected exposures and ordinary steps elsewhere. Reject and replay from clean if any polynomial endpoint in any cell or bath is outside $[0,1]$. The other reagent remains exactly zero by linearity. There is no clipping.

For each of the **later** steps, including those after a bath replacement, propagate these positive scalar bounds, starting at $X=1,M=0$. Put $\tau=1-132/(10n^2+256)$, $l=\delta n^2$ and compute

$$
 Y^2=X^2+\frac{896l}{\tau^2(2-12l)}M^2,\qquad
 X_{\rm new}=\sqrt{1+14\delta+4300\delta^2}\,Y+187\delta M,\qquad
 M_{\rm new}=M+46.3\delta Y.
$$

Let $G=\max(\sqrt{20}\,X,4M)$ at the end. For a prefix exposure with $k$ steps set $q=\max(1/3,6n^2\delta)$. Use polynomial degree $d$. Then the largest absolute error of **any** of the [76 observations on any exposure](SKIP_PROTOCOL.md) is at most

$$
 6G\sum_{\text{accelerated exposures}}\exp[-d^2/(2kq)] .
$$

This includes the effect of changing a deposit on the future tracer, even if a later bath program replaces every connected bath. The predicted totals obey the same three inventory identities as the reference. The result does not guarantee the same precipitate at every point.

## First part of the proof, accelerating a finite bath

Use the self-adjoint transport matrix $P=I+\delta A$ including the connected baths. Each interior edge has mass conductance $K=hH(D_i,D_j)$ where $h=1/n$ and $H$ is the harmonic mean. On an exterior patch $K=h H(D_i,4/n)$ from the film resistance. Each conductance is at most $h$ for $n\ge4$. Each cell's row rate is at most $6n^2$ and a bath's at most 40. Thus $S=I+\delta A/q$ is a stochastic self-adjoint contraction and $P=(1-q)I+qS$.

A step of a symmetric lazy walk takes $\pm1$ with probability $q/2$ each and zero otherwise. For its displacement $J$ after $k$ steps, $P^k=\mathbb E T_{|J|}(S)$ by the cosine identity in [the passive case](HEAT_SKIP.md). The generating function of one step satisfies $1-q+q\cosh t\le\exp(qt^2/2)$ term by term since $(2j-1)!!\ge3^{j-1}$ and $q\ge1/3$. The two-sided tail beyond $d$ is at most $2\exp(-d^2/(2kq))$. Fold this probability into $T_0$. Every $T_j(S)$ preserves constants and the weighted sum. The polynomial has norm at most one. Its discrepancy from $P^k$ has norm at most twice the omitted probability.

The code computes the nonnegative probabilities without factorials. With $p_j=\Pr(J=j)$, logarithmic differentiation of $(1-q+q(z+1/z)/2)^k$ gives

$$
 (k-j+1)p_{j-1} = 2j(1-q)p_j/q + (k+j+1)p_{j+1}.
$$

Work backwards with ratios $p_j/p_{j-1}$ starting with $p_{k+1}=0$, then normalize by $p_0+2\sum_{j>0}p_j$. Evaluate by a backward Clenshaw recurrence. The total active volume is at most 2.2, and only one reactant can be present. For the pair of reactants together and independently for the tracer the exact input norm is at most $\sqrt{2.2}$. Thus each accelerated step block costs at most $4\sqrt{2.2}\exp[-d^2/(2kq)]$ in either norm. These discrepancies add, since the exact and truncated powers contract, and replacing baths deletes error. The coefficient 6 rounds up. Every prefix reading has dual norm at most $\sqrt{20}$.

## Second part, the price of changing an earlier field

Interpolate on the straight line between the two **end** fields of the prefix. Each point starts with zero solid and admissible liquids. Evolve each under the full remaining schedule. This is an argument about a family of solutions, requiring no intermediate runs in the predictor. All trajectories obey $0\le a,b\le U=1.023$, $|a-b|\le1$, $0\le m\le1/4$ and $0\le t\le1$. The finite composition is Lipschitz on the segment. Differentiate along its parameter wherever the derivatives exist. At the saturation switch the two continuous branches have the same derivative along a segment confined to the switch, and the bounds apply almost everywhere. Integrate the resulting derivative bounds over the unit segment.

Use a dot for this derivative. At a step let $X$ bound the norm of the combined two reactant derivatives and also, separately, that of the tracer derivative. For the mineral let $M$ bound the norm of $w_i\dot m_i$ with

$$
 u_i=1-4m_i,\qquad w_i=\max(1,\tau/\max(u_i,1-u_i)).
$$

The displayed recurrence starts from unit incoming error. Multiply all bounds by the actual prefix error. New baths contribute zero derivative.

**Energy of one transport.** Orient each active edge once, write $\nabla$ for raw differences, and take $B=\sqrt{\delta K}\nabla$ using counting norm on edges and the volume norm on vertices. Then $P=I-B^*B$ and $0\le B^*B\le12l I$ by the row rate bound. For either the reagent vector or the tracer $v$, the derivative after transport is $P\dot v-B^*z$, with $z_e=\sqrt{\delta}\,\dot K_e\nabla v_e/\sqrt{K_e}$. At $c=1/(2-12l)$ the row operator $[P,-B^*/\sqrt c]$ contracts since

$$
 PP^*+ B^*B/c=I-B^*B(12l I-B^*B)\le I .
$$

Its result has squared norm at most $X^2+c\|z\|^2$. This absorbs part of the face error in the dissipation of the **same step**.

**Mobility derivative.** An incident cell's share of an edge resistance is $s_i=K/(2h D_i)$. The shares sum to one inside and at most one at a film, whose remaining resistance is fixed. Thus $\dot K/K=\sum s_i(D_{m,i}/D_i)\dot m_i$. Jensen bounds its square by the sum of the corresponding squares with the same shares. Since $K/h\le2D_i/(1+D_i)$, the contribution to $\|z\|^2/\delta$ from each cell, per unit volume, is at most

$$
 24n^2 U^2\frac{D_m^2}{D(1+D)^2}\dot m_i^2.
$$

Indeed $K s_i/h^3\le2n^2D_i/(1+D_i)^2$, there are at most six incident edges and each two-species squared jump is at most $2U^2$. A tracer jump alone costs less. With $D=gp$, $p=0.01+0.99u^3$, the ratio is bounded by

$$
 \frac{11.88^2 u^4 g}{p(1+gp)^2}\le
 \frac{142.56u}{(1.01+0.99u^3)^2}.
$$

The first expression increases with $g\le1$. Dividing by $w^2$ replaces the numerator factor $u$ by at most $\max(u^3,u(1-u)^2)/\tau^2$. The first term gives at most $35.64/\tau^2$ by maximizing over $0\le u^3\le1$. The second gives less, since $u(1-u)^2\le4/27$. As $24U^2\,35.64<896$, this proves the bound on $Y$.

**Reaction.** At a cell write $r=32q_r(b,a)$ at the post-transport values, where $q_r$ is $u$ in precipitation and $1-u$ in dissolution. Put $C=128|ab-0.0225|\le132$. The derivative of the rate is $r^\top\dot v-C\dot m$. With $e=(1,1)^\top$ the liquid derivative uses $I-\delta e r^\top$ and the addition $\delta e C\dot m$. The squared operator norm is at most $1+14\delta+4300\delta^2$. The linear coefficient is bounded by $\sqrt2\|r\|-r_1-r_2\le(\sqrt2-1)32U<14$, by convexity on the square $[0,32U]^2$. The quadratic coefficient is at most $4(32U)^2<4300$. The addition has coefficient at most $\sqrt2\,132<187$. Baths keep their transported derivatives. This proves the bound on $X_{\rm new}$.

For solid, either $u$ or $1-u$ is multiplied by $1-\delta C$ and the other increases. Hence $w_{\rm new}(1-\delta C)\le w_{\rm old}$ and $w_{\rm new}q_r\le1$. Multiplying the new derivative by its new weight gives $M_{\rm new}\le M+32\sqrt2 U\delta Y$. This is below the stated bound. No derivative of the weight is taken. The scalar bounds increase, and each observed bath has dual norm $\sqrt{20}$, each specimen mean one, and the normalized solid mean at most four. This finishes the proof.

## Algorithm, costs and numerical limits

Choose the next integer above or equal to $\sqrt{2kq(\log G+\log(6f/0.004))}$. Take ordinary prefix steps if $2d+16\ge k$ or $\log G>560$. The stricter comparison also declines when $G>5\times10^7$. It leaves room for an **additional** handoff perturbation of $10^{-10}$ in each specified norm within the admissible segment, which costs at most 0.005 at the output. These are two independently reported policies run on every schedule.

Planning uses one scalar pass over later step counts, and coefficient construction uses $O(k)$ scalar work. Each accelerated pulse pays $d$ full-grid stencil applications and the recurrence buffer visits, assembly once, plus checks and output scans. Later nonlinear steps are all charged. Storage stays cubic. A restart repeats the whole solve at additional cost. In the tables, prefix_steps counts only the ordinary steps replaced by the accepted polynomials. The [scorer](examples/skip_preparation.rs) also runs a separate counterfactual removing just the first reagent and holding the tracer and subsequent baths fixed. The largest resulting change in later normalized mean mineral is load_effect. This is a test of the significance of the skipped calculation. Neither reference feeds the algorithm.

**The precision warning matters.** The norm bound describes truncation in real arithmetic. At 32³ a 0.06 active exposure alone can give a worst-case amplification bound around $1.46\times10^{28}$. Binary64 cannot be relied upon to deliver that many correct incoming digits. The stronger guard makes an allowance, without proving a binary64 error estimate. Empirical comparisons against ordinary Rust arithmetic and the interval checks for a [different measurement](ADDRESS.md) do not close that gap. See the [results](SKIP.md) for both policies. The growth bound is a ceiling, not an observed amplification.
