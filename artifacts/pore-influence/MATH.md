# What can a mineral simulator safely forget?

Consider a small passage between two parts of a growing stone. Closing it may send a large amount of material elsewhere. It might also send everything around a short detour to the same destination. Its diameter alone cannot distinguish those cases.

Choose the prediction first. Here it is the share of the next fixed dose captured in one part of a stone. Pick a different part, or ask about a different reaction, and the answer can change.

## Two fields predict the effect of every small edit

Use an undirected graph of fluid sites. Combine the common feed into one node. Each link $e=(i,j)$ has conductance $g_e$ and incidence vector $b_e=e_i-e_j$. The nonnegative vector $w$ gives absorption at walls. Every component must have some absorption. Put

$$
A=\sum_e g_e b_e b_e^T+\operatorname{diag}(w).
$$

Supply a unit of material at the feed with source vector $s$. Let $q_i=w_i$ in the chosen region and zero elsewhere. More generally $0\le q\le w$. Solve

$$
Au=s,\qquad Az=q.
$$

The first solve gives supply and flux. Since $A\mathbf 1=w$, the total captured amount $w^T u=1$. Using a unit injection at a common reservoir normalizes the budget even when a passage changes. The target share is $F=q^T u=s^T z$.

The second solve gives the probability of eventual absorption in the chosen region for a walker starting at each node. At node $i$, choose a neighbor with weight $g_{ij}$ or stop there with weight $w_i$. If stopped, record success with probability $q_i/w_i$ wherever $w_i>0$. Conditioning on the first step gives exactly $Az=q$. The common reservoir is part of that walk.

**Signed prediction.** Reduce conductance by $t_e\ge0$ on each affected link. The derivative at zero along this intervention is

$$
\frac{d}{d\alpha}\,q^T\left(A-\alpha\sum_e t_e b_e b_e^T\right)^{-1}s
\bigg|_{\alpha=0}
=\sum_e t_e (u_i-u_j)(z_i-z_j).
$$

Differentiate the linear system and multiply by $z^T$. For a fractional loss $t_e=\rho_e g_e$, each term is the fraction obstructed times the signed flow times the difference in the two endpoints' chances of feeding the target. A high-flow passage can have almost no influence if both endpoints lead to the same destination. A positive total predicts more capture in the target. A negative total predicts less.

This takes two linear solves for one target and a pass over the links. It is a first-order score. It can underestimate large changes and miss interactions.

## One finite change and the role of detours

For a single link with loss $t$, write $R=b^T A^{-1} b$. This is effective resistance with the wall drains grounded. Subtract the two systems to get $u'-u=t A^{-1} b (b^T u')$. Solving for $b^T u'$ gives

$$
F'-F=\frac{t(b^Tu)(b^Tz)}{1-tR}.
$$

The denominator is positive while the modified matrix is positive definite. Near isolation it can amplify a tiny slope. The sign is exact for one link, even for a large change. Computing an exact resistance for every link can be costly. The two-field screen omits it. A membrane in the experiment spans many links.

This is a use of the [Sherman–Morrison identity](https://epubs.siam.org/doi/10.1137/1031049). Related [work on network disruptions](https://arxiv.org/abs/1303.6241) studies how flow redistributes when connections fail.

## Four solves bound arbitrarily many simultaneous changes

Suppose each uncertain link may lose anywhere from zero up to a known amount. Let $A_0$ be fully open and $A_1$ maximally restricted. Assume $A_1$ remains positive definite and all scenarios share the same source and target. In the quadratic-form order,

$$
0\prec A_1\preceq A_\theta\preceq A_0.
$$

That follows because each lost link subtracts a positive semidefinite matrix. It also works for any family with such matrix bounds, including uncertain subregions represented by their boundary responses.

Set $D=A_1^{-1}-A_0^{-1}$ and compute

$$
a=s^T Ds,\quad b=q^T Dq,\quad m=q^T Ds.
$$

Two right-hand sides on each of two operators suffice. If the open fields are available, the extra work is two solves for the entire group. **Every admissible combination of partial restrictions** obeys

$$
\boxed{\frac{m-\sqrt{ab}}{2}\le F_\theta-F_0\le
\frac{m+\sqrt{ab}}{2}}.
$$

**Proof.** Inversion reverses the order on positive definite matrices. This follows by maximizing $2v^Tx-x^TAx$ over $x$, whose maximum is $v^TA^{-1}v$. Thus $T=A_\theta^{-1}-A_0^{-1}$ obeys $0\preceq T\preceq D$. For any $r>0$, polarize

$$
4r\,q^TTs=(s+r q)^TT(s+r q)-(s-r q)^TT(s-r q).
$$

Bound the first term by the corresponding $D$ term and the second by zero for the upper bound. Reverse these choices for the lower bound. The interval has center $m/2$ and radius $(a/r+rb)/4$. Minimize at $r=\sqrt{a/b}$ or take a limit if either value vanishes. The resulting radius is $\sqrt{ab}/2$. This is related to the [Buzano inequality for positive contractions](https://arxiv.org/abs/2204.14233).

**Decision rule.** If $(|m|+\sqrt{ab})/2$ is smaller than the allowed error, all these closures together are harmless for this objective within this model. For a choice between two cuts, take $q$ to be the difference of their capture weights. If the resulting interval added to the original margin excludes zero, the choice is stable. If the interval is too wide, split the uncertain group or examine its geometry. A wide interval alone proves no large effect.

The formula assumes fixed capture weights and a common source. A disconnected, undrained component, changing absorption, or evolving geometry needs a new model or new bounds. In particular, a bound on one group with everything else fixed need not survive simultaneous edits outside the group. Bound the union when that is the intended change.

## Why the endpoint difference alone fails

A source leads to two chambers through gates of conductance $g_L,g_R$. Each chamber has a unit wall sink. The effective conductance of each branch is $c_i=g_i/(1+g_i)$, so the left share is $c_L/(c_L+c_R)$. Start with both gates at one. If both fall to 0.1, the left share remains half. If only the left falls, its share is $2/13$. If only the right falls, it is $11/13$. The two extreme configurations agree exactly while the intermediate ones differ by almost 70 percentage points.

[Exact checks](checks.py) exercise this counterexample and 11,664 configurations of 16 other networks. These finite tests check implementation. The inequality above follows from the proof.

## What if the passage is too small to simulate?

A coarse cell that records only total porosity throws away the connections between its faces. Keep a small set of boundary ports instead. For a source-free interior with no target measurement inside, eliminate the interior unknowns. The exact boundary response is

$$
K=A_{BB}-A_{BI}A_{II}^{-1}A_{IB}.
$$

Here $B$ denotes the ports and $I$ the interior. This is [Kron reduction](https://arxiv.org/abs/1102.2950). Computing an exact $K$ from a full geometry would still require that geometry. The shortcut is to bracket it. For instance, bound a passive unresolved passage between two known ports by zero conductance and the conductance of its widest plausible opening. Assemble lower and upper operators, then apply the group test. A narrow interval means the actual interior need never be constructed for this decision. A wide interval identifies where to look. Plausible connections and defensible upper limits must come from somewhere. No calculation can detect a missing path that the model rules out by construction.

If the target or feed lies in the eliminated interior, its contribution must also be reduced or the corresponding nodes retained. The engine experiment below scores resolved passages. It does not yet infer subgrid bounds or implement adaptive meshing.

The larger direction is [goal-oriented refinement](https://arxiv.org/abs/2101.11407). The work here connects a normalized growth budget, signed steering and simultaneous uncertainty to a creative decision. It makes no claim to priority for a theorem or a computational method.

[Engine experiment and limitations](README.md)
