# When is an unseen region allowed to stay unseen?

Consider an irreversible sequence of fluid domains. Each growth decision removes a site and changes the next diffusion problem. This note gives two tests for preserving the entire discrete history. The first locates exact extrema under uncertain reaction coefficients. The second transfers one solved history to many different hidden worlds, including worlds with unspecified geometry, by bounding their flux at the interface. Both preserve events exactly and continuous outputs to specified intervals.

## 1. A fixed prefix

Use the [interacting experiment](INTERACTION.md) with unit time steps. On the fluid set at the **start** of tick $t$, let $V$ be diagonal cell volume, $F$ the nonnegative feed coefficient, $L_t$ the symmetric conductance Laplacian, and $q_t$ the total geometric capture coefficient. The local surface response $r_i$ is shared across time. Write products of vectors componentwise, and extend vectors by zero outside a tick's fluid set.

$$
A_t(r)=V+F+L_t+\operatorname{diag}(q_t r), \qquad
A_t(r)c_t=V c_{t-1}+s_t .
$$

The load $s_t$ includes the bath and conversion of precursor. It does not depend on the surface responses once the prefix is fixed. A negative minimum of $x$ would give $(A_t x)_i<0$ at that minimum. Thus $A_t^{-1}$ preserves nonnegativity. In particular, all-low rates give an upper solution for concentration and all-high rates give a lower solution. The same statement holds with nonnegative intervals for the loads. Backward Euler and $V>0$ ensure this even inside a sealed body without a bath.

## 2. Sharp cumulative deposition, including competition

Select any fixed set of sites using its binary indicator $w$. At any horizon $T$ define

$$
J_w(r) = \sum_{t=1}^T \langle w,q_t r c_t(r)\rangle .
$$

Take a second response $r^0$ and solve backward from $z_{T+1}=0$,

$$
A_t(r^0) z_t= w q_t r^0+ V z_{t+1}.
$$

Induction gives $0\le z_t\le 1$ since $A_t(r^0)\mathbf1=V\mathbf1+F\mathbf1+q_t r^0$. Lost sites receive zero continuation. Subtract the two forward equations, leaving the changed concentration on the rate-difference term. Multiply by $z_t$, sum, and cancel consecutive volume terms. Symmetry gives the finite-change identity

$$
\boxed{J_w(r)-J_w(r^0)
=\sum_{t,i} (r_i-r_i^0) q_{ti} c_{ti}(r)(w_i-z_{ti}).}
$$

No infinitesimal change or linearization is required. Each term has a fixed sign with respect to its own rate change because $w_i$ is either zero or one. On a rectangular rate set, the maximum sets selected rates high and all competing rates low. The minimum reverses the assignment. The same two trajectories give the extrema **simultaneously for every prefix horizon**. This remains an outer bound for correlated subsets of that rectangle. Attainability requires admissible endpoints. The proof does not give fixed signs for arbitrary weighted optics, for the difference between two cumulative readings or for a freely changed geometry.

The numerical implementation in [influence.rs](src/influence.rs) certifies the two forward endpoints using directed residual bounds. The adjoint uses midpoint loads to rank individual effects. Its numerical sum is a diagnostic, never a certificate.

## 3. When the moving history is forced

For each site, compare its cumulative uptake with its fixed threshold. On a proposed history test only

* the maximum at its last exposed tick before capture, or at its last exposure if never captured, strictly below threshold
* the minimum on its capture tick, if present, greater than or equal to threshold.

Uptake is nondecreasing. Earlier survival inequalities follow from the first test. If both comparisons hold for every site, no alternative can have a first differing tick. Equal prior masks imply equal geometric rates and the same deterministic parents. Conversely, on a full rectangular rate set in exact arithmetic, failure of one comparison yields a mixed-corner witness. Either its trajectory has already diverged, or it reaches the tested tick and diverges there. Thus the comparisons are necessary and sufficient for that **box**. They do not decide feasibility for a strict subset of the box. Failure due to floating-point slack only says the enclosure was inconclusive.

[certificate.rs](src/certificate.rs) first screens many sites together by multiplying positive concentration and reaction intervals. Unclear decisions can be tested by the mixed corners. A speculative pass is discarded unless all decisions are certified. If needed, the solver reads deeper branches and repeats. A remaining tie produces an explicit refusal. The tests in [fork.rs](tests/fork.rs) pair consensus proofs with concrete allowed completions of one branch. This distinction matters because a loose upper endpoint can be impossible.

Once a fluid component has no route to any queried B cell, future deletion cannot reconnect it. Removing it preserves every subsequent B decision. The retained B inventory still includes all *earlier* influence from that component. The [guest counterexample](POCKET.md) shows why deleting its past influence would be wrong.

## 4. Omitting a whole reacting compartment

A membrane passes both dissolved species and excludes crystals. Each hidden component communicates with the host at only one site. It can consist of any number of coupled, moving sites obeying the concentration ceilings below. No crystal can extend across the membrane. These conditions allow unknown births, competition, internal disconnections and arbitrary internal diffusion without creating a hidden route between two host sites.

Suppose every initial precursor is at most $P_0^*$ and every initial monomer at most $C_0^*$. With uniform conversion $\lambda\ge0$, bath concentration $b_t$ and no other sources, the maximum principle proves

$$
P_t^*={P_{t-1}^*\over1+\lambda},\qquad
C_t^*=\max\{b_t,C_{t-1}^*+\lambda P_t^*\}.
$$

A port with conductance at most $g$ contributes $g'(u-c)$ for $0\le g'\le g$. Rewrite it as $g(v-c)$ with $v=(g'/g)u+(1-g'/g)c$. Both endpoints lie in the allowed interval. This includes a closed port. The precursor has its own scaled conductance. Therefore one can add the maximum port diagonal and let the unknown right-hand trace range from zero to the ceiling. The same prefix certificate now covers **all** eligible guests. It never builds the guest. An inconclusive result invokes the actual guest constructor in World::decide and repeats the proof on the expanded graph.

## 5. A reusable region of safe couplings

The previous test solves again for each conductance. Instead start from the no-guest history. For each distinct port $p$ compute two positive response fields, initially zero, using a unit source at its address $e_p$. The precursor operator is $A_t^P=(1+\lambda)V+0.42 L_t$ with the actual stored precursor conductances. Let $\alpha$ bound its port conductance relative to the monomer port.

$$
A_t^P H^p_t=V H^p_{t-1}+\alpha e_p P_t^*,\qquad
A_t(r^- ) K^p_t=V K^p_{t-1}+\lambda V H^p_t+e_p C_t^* .
$$

For the same latent rates, subtract the guest-free trajectory from a trajectory with guests. Keep the port currents on the right. Regardless of their signs and memory, their magnitudes are bounded by $g_p C_t^*$ and $\alpha g_p P_t^*$. Positivity and induction imply $|\delta P_t|\le\sum_p g_p H^p_t$ and $|\delta c_t|\le\sum_p g_p K^p_t$ until a first different decision. Define

$$
Y^p_{it}=\sum_{s\le t}q_{si} r_i^+ K^p_{si}.
$$

If the no-guest uptake interval lies at least $m_{it}$ from crossing the wrong way, impose $\sum_p g_p Y^p_{it}<m_{it}$ at the two comparisons above. For cumulative B width allowance $\epsilon$ and baseline width $W_t$, impose $2\sum_p g_p\sum_{i\in B}Y^p_{it}<\epsilon-W_t$ at every tick. This again excludes a first disagreement. It gives a **sufficient convex region** of joint budgets. On direction $d\ge0$ its limiting scale is the smallest margin divided by its row's dot product with $d$. A violated inequality identifies a threatened decision, without proving a real guest can reverse it. Time variation and correlation of the currents do not enter the argument.

[budget.rs](src/budget.rs) constructs at most two event rows per exposed site plus one chemistry row per tick. With $P$ distinct mouths, $E$ exposed sites and $T$ ticks, the final inequalities occupy $O(P(E+T))$ numbers. Assembly pays a full host certificate, template reconstruction and a pair of response trajectories per mouth. Evaluation uses dot products. Neither step reads the internals of the omitted guests. Many guests on one mouth share a summed bound. The baseline patch intervals apply to the no-guest world. Only the discrete host events, seal history and widened B intervals transfer under these inequalities. Use a fresh direct screen for individual perturbed patch queries.

## Limits and related work

The exact-arithmetic statements above concern the specified discrete equations. The numerical code encloses solves on represented coefficients using [directed residual arithmetic](FLUX.md) and an [analytic rounding allowance for rate trees](CARPET.md). They do not bound the error between the polyhedral model and continuum growth. The full solver and the independent integrator provide numerical checks. No uniform runtime guarantee follows if many sites are near thresholds.

Related work already studies [goal-oriented model adaptation](https://epubs.siam.org/doi/10.1137/050632488), [adjoint error estimates for threshold times](https://arxiv.org/abs/2111.09834) and [monotonicity in parametric Markov chains](https://arxiv.org/abs/1907.08491). The research claim here is the specific combination of binary cumulative deposition, first-disagreement tests and reusable conductance inequalities for this moving model. Priority in the literature has not been established.
