# Information bounds when every unmeasured wall can move

Revision 1. The fixed diagonal-parameter proof in [NETWORK](NETWORK.md) has a gap if applied directly to a growing passage. Even after all queried thresholds and all presences agree, a different input can now change the operator at every subsequent tick. At a locally sealed passage the derivative of its remaining aperture can vanish altogether. This chapter gives a separate comparison.

## A physical instance and the theorem

In the two-bank model take all v stores to be persistent. At an absent coordinate there is no loss on v. At a present one there is unit wall loss plus a steady conducting passage to a perfect absorber. Its transverse height and hence conductance at the start of tick t are

$$
 h_{i,t}=\left[(1+x_i)/2-\sum_{a<t}c_{a,v_i}\right]_+ .
$$

Use a unit-length, unit-span three-dimensional prism of diffusivity one, reflecting sides and well-mixed upstream end. Constant concentration zero at the far end gives an exactly linear axial profile and integrated flux $h_{i,t} c_{t,v_i}$. Zero height means the open connection has disappeared. During the update the unit wall loss at v provides material of unit solid density. Sweep a planar face through $\min(h_{i,t},c_{t,v_i})$ of height, and retain all surplus deposit on the bank. The far-end absorber has its own deposit account. Its uptake does not grow this face. There is no transit storage or wall motion during the elliptic solve. The mixing volume stays fixed. This is a stepwise quasi-static moving geometry with exact swept volume, together with the original two irreversible gates. Local closures require no event labels. Reopening, finite transport time in the prism and moving an arbitrary unscreened continuous fluid domain are outside this instance.

Require uniform polynomial ball growth about **every** site. The general extension uses the fixed-horizon, uniform spatial metric, growth of balls, storage, bounded source, measured-event and access hypotheses of NETWORK. On a certified branch and at fixed local presences allow each participating diagonal rate to depend on its **own row's** past concentrations $(c_{a,v_i})_{a<t}$ and its own x only. Assume exact evaluation of these rate functions in the theorem. Assume it increases weakly in its own input x and decreases weakly in each past concentration, and has a common Lipschitz bound C in their sum norm. It need not be differentiable. At the first tick every present variable participates and the first rate increment is bounded below by $c_0\Delta x$ for $c_0>0$. Participation can end according to the certified branch, or continuously under that same Lipschitz rate law, as happens at zero aperture. Local row and source data other than these rates are common on a certified branch once presences have been paid for. A live row was live at every previous tick. Use nonnegative dose coefficients and the same bounded exterior loads. All matrix and concentration bounds hold also for intermediate rates used by the algorithm. The prism law satisfies these properties with $c_0=1/2$, diagonal at most four, and first-tick concentration at least $37/108$. Other local Lipschitz laws can be evaluated by exact real arithmetic in this model.

Let $K_t$ be the actual inverse at t, and $W_{s,t}$ the same product adjoint as in NETWORK, **holding the realized matrices fixed in that definition**. Replace its sensitivity weight by
$$
 H_{s,i}=(W_{s,1})_{v_i},\qquad F_i=\max_s H_{s,i}/\eta_s .
$$
With this replacement, the same additive theorem holds
$$
 S-O_{T,\mu}(M)\ \le C_{\rm shortest}\le Q\le S+O_T(M),\qquad
 S=\sum_{i\ {\rm present}}[\log_2(M F_i)]_+ .
$$
Constants can depend on the regularity bounds. The first-tick derivative of a future response through all moving geometry is **not** assumed available. The proof prices the first frozen column even if future passages pinch off at very different times. The sum of all participating adjoints is comparable to this first term by the stay bounds below. There is no requirement that the positions of local interfaces be recovered to width $\epsilon$.

### Necessary reads

Fix the actual presences and vary every length toward the same end of its prefix. Any change of a required gate decision already contradicts a sound answer. On the common gate branch an increase in x raises the first rates and lowers the concentrations. The next rates are again larger since there was less growth. Induction orders all ticks, including intervals where a passage disappears in only one realization. In the exact telescoping identity of NETWORK use the actual time-dependent matrices, with the alternative concentrations in the source terms. Every term has the same sign. Keep just the first-tick injection, which is at least $c_*c_0$ times each length difference. The same endpoint and adverse-margin arguments give the claimed lower bound. This remains true for [the hidden-decision extension](HIDDEN.md) when its branch-separation hypotheses hold. It is unnecessary to fix the individual passage shutoff times.

### Local endpoints and the upper bound

Work on a ball with local presences known. Use lower x and maximal exterior forcing for the upper solution and upper x with zero exterior for the lower. Inductively these enclose the real solutions on the common decision prefix. Let $J_j$ be the inverse at the upper solution, so it dominates every actual **local principal inverse** $V_j$. Define U as the adjoints formed from J for the test currently failing. Suppress s. External uncertainty can be written as row injections of width $b_{t,l}$ at boundary rows l, including the known upper bounds on the outside concentration times the missing coupling. Treat each length width as one more injection $\Delta x_i$ at $(1,v_i)$. Call all these nonnegative widths $z_{t,l}$, keeping separate terms for coincident inputs with bounded multiplicity. They are uniformly bounded. Set
$$
 w=\max_i U_{1,v_i}\Delta x_i,\qquad e=\max_{t,l} U_{t,l} b_{t,l}.
$$
If $e>w$, expand the ball. Otherwise mark every tip at least three quarters of the maximum w and take one digit there. All prior probes are retained. For branches with only one type of uncertainty use zero for the missing maximum.

For $j\ge t$ put $P_{j:t}=J_j\cdots J_t$. The forward width d on any common active row y satisfies
$$
 d_j(y)\le C_T\sum_{t\le j,l}P_{j:t}(y,l)z_{t,l}.
 \tag{1}
$$
Indeed subtract the two balances and use the larger J, the bounded other concentration and Lipschitz continuity. The resulting positive recurrence bounds $d_j$ by $C J_j$ applied to the sum of earlier widths, current exterior widths and the vector of input widths. Upon unrolling, skipped times can be inserted by staying on the same row. Each inserted diagonal inverse entry is at least $1/a$ by the Neumann series, and those rows existed at all intervening times. Later input terms can likewise start at time one. There are only a bounded number of terms at fixed T. This proves (1), also for the gap from the upper solution to the actual restricted solution. Consequently the failing margin or width satisfies
$$
 \eta_s\le C_T\sum_{t,l}U_{t,l} z_{t,l}
       \le C_T N_R\max(w,e)
$$
where $N_R=O_T(\min(n^D,(R+1)^D))$ counts the local rows and injections. Each exterior weight decays exponentially in distance from the test up to the fixed polynomial of NETWORK. Hence expansion only occurs at $R=O_T(L)$. If both maxima vanish the test must succeed.

### The comparison with the unknown moving history

Two nonnegative-kernel facts prevent a factor proportional to the number of possible sources from contaminating the digit price.

1. Every product of at most T inverses has uniformly bounded row and column sums of its **entrywise square roots**. Each entry is bounded by the walk tail $D_k(r)$ of NETWORK at distance r. Sum its square root over shells of at most polynomial size about **any** site. This requires the volume-growth bound uniformly over centers.
2. For any one such inverse J and all active indices,
$$
 J_{xy}J_{yz}\le J_{yy}J_{xz}.
$$
For $x,z\ne y$, subtract the left side divided by $J_{yy}$ from $J_{xz}$. The result is the $(x,z)$ entry of the inverse with row and column y deleted from the original matrix, nonnegative by the same walk expansion. Equality holds if an endpoint is y. In particular, since $U_j$ is a nonnegative row times $J_j$ and $J_{j,yy}\le1$,
$$
 U_{j,y} (V_j\cdots V_1)_{yi}
 \le U_{j,y}(J_j\cdots J_1)_{yi}
 \le U_{1,i}. \tag{2}
$$

Consider a marking step. Then $U_{t,l}z_{t,l}\le w$ for each individual injection. For $a'<j$, $U_{j,y}P_{a':t}(y,l)\le C_T U_{t,l}$ when y lives at j. Insert stays between the times and use the adjoint recurrence. Hence each weighted summand of $U_{j,y}d_{a'}(y)$ is bounded both by $C_T w$ and by $C_T U_{j,y}P_{a':t}(y,l)$. Bound it by the geometric mean and sum by fact 1. The direct length term uses the same stay argument. Thus, for the difference of upper-solution and actual diagonal rates at y,
$$
  U_{j,y}|\Delta r_j(y)|\le C_T \sqrt{w\,U_{j,y}} .
$$
Let $W^{\rm loc}$ use the actual principal inverses. The telescoping resolvent identity, (2), then fact 1 for columns give
$$
\begin{aligned}
 0\le U_{1,i}-W^{\rm loc}_{1,i}
 &=\sum_{j,y}U_{j,y}|\Delta r_j(y)|(V_j\cdots V_1)_{yi}\\
 &\le C_T\sqrt{w U_{1,i}}\sum_{j,y}\sqrt{(V_j\cdots V_1)_{yi}}\\
 &\le C'_T\sqrt{w U_{1,i}} .
\end{aligned}
$$
The actual full adjoint dominates the local one. Once the marked site's own $\Delta x_i$ is below a fixed constant, $w\le4 U_{1,v_i}\Delta x_i/3$ makes the right-hand error at most half its estimated weight. Charging the last digit to the actual normalized $H_{s,i}$ yields the upper bound. Initial digits and presences at visited sites cost $O_T(M)$. At fixed R tightening the lower length endpoints only decreases the upper solution and all of its adjoints. Every marking batch reduces the largest w for that test by a factor at most 3/4. Thus a fixed output incurs $O_T(L)$ batches per scale. With radius doubling this gives $O_T(L\log(2L))$ batches, each a bounded number of local solves. These are arithmetic bounds in a real-arithmetic model, separate from the geometry reads.

This is a nonlinear extension of the gap result. It does not require that a frozen adjoint equal a derivative through the moving front, or that products of the successive inverses commute. The proof does require one-sided feedback, bounded local kinetics, fixed horizon, well-conditioned storage and sufficient first-tick response. If a passage has no initial influence and can suddenly switch on later, the first-injection lower bound can fail. The homogeneous constant from SHAPE uses domination of later kernels by the first one. Here later inverse entries can grow. The next result identifies which kernel matters.

### A broader coupling condition and a counterexample

The proof also permits a bounded number of **other** past concentration entries $c_{a,z}$ at a rate row y, provided that a uniform comparison $J_a(z,l)\le C J_a(y,l)$ holds for every l at that earlier solve on the same local branch. A sufficient condition is a path of bounded length from y to z at tick a with every conductance bounded below, contained in the local domain. Indeed $J_a(y,z)$ has a uniform positive lower bound by that path. Apply the path-product inequality with intermediate z and $J_a(z,z)\le1$. In the recurrence leading to (1), replace every past width at z by its right-hand side from (1) and compare the leading $J_a(z,l)$ of each product to $J_a(y,l)$. Insert stays at y as before. The geometric-mean proof uses this identical comparison. A known boundary dependency outside the ball may instead be charged as a bounded external injection at y **at the later rate-update tick**, using zero and the exterior ceiling for the missing history, provided such rows remain in a shell of fixed thickness. Thus chemical feedback along a bounded number of well-conducting contacts is allowed, even when the feedback matrix itself is not symmetric.

Proximity alone fails. Take two stores A and B with no hydraulic link, solute one and no new sources. Set $r_{i,1}=x_i$, $r_{A,2}=1-c_{B,1}$ and $r_{B,2}=0$. Then $c_{A,2}=(1+x_B)/((1+x_A)(1+2x_B))$. On the unit square both input derivatives have magnitude at least $1/18$, but the frozen weight at B for this observation vanishes. Omitting its bits loses an unbounded amount as accuracy increases, even at fixed size. This counterexample also explains why the regularity of a dependency across a newly formed barrier matters.

## A finite loss of shape memory and a persistent information cost

In this two-bank law, an entire population of unknown heights can lose its effect on the **current geometry** while the number of bits needed to recover the chemistry keeps growing. The following conclusions are uniform over arbitrary initial arrangements, without smoothing the closure times.

**Sharp extinction bound.** At the start of tick four **only the two feeders** can have prisms still conducting, regardless of n. Each remaining height is less than $1/8$. At the start of tick five all such passages are shut. This bound is attained at both feeders. It concerns side passages. The two gates into B obey their own kinetics.

Consider a single column consisting of lattice site, u and v, with first height one. Its three rows have diagonal $(b,3,3+h)$ and consecutive off-diagonals $-1$. Start with the same inventory and update h by subtracting the local v concentration down to zero. At $b=2$ repeating this column gives the solution for disconnected uniform banks without gate contacts. Its start heights are
$$
 1,\quad 44/81,\quad 46495/206226,\quad 0 .
$$
The sum of the first three wall doses exceeds one by $14021024150/300410754669>0.0466$. At $b=3$ a unit absorbing connection at **every** lattice site gives a lower bound on the concentrations in any admissible bank. Indeed the repeated column has zero axial differences, maximum tip height and an extra sink instead of any positive gate input. It starts as a subsolution. Smaller v values make the next model heights stay above the actual ones, preserving the comparison. This column's first five doses exceed 1.033 in sum, giving the preliminary bound of extinction by the sixth solve.

To obtain a first bound on the number of survivors, use a less pessimistic comparison. Put maximum height one at every tip and just two unit sinks at the feeders, regardless of gate state. This again lowers concentrations and delays closure. Compare that bank solution to the repeated $b=2$ column. Let $e_j$ be the sum of absolute concentration differences across all bank rows and both arms at tick j. The extra feeder residual has one-norm at most $5/2$. The difference of heights has one-norm at most the sum of past concentration differences. The inverse has column sums at most one. Thus
$$
 e_j\le e_{j-1}+5/2+(5/4)\sum_{a<j}e_a,\qquad e_0=0 .
$$
This gives $e_1+e_2+e_3\le34.53125$. Each present tip still open after three ticks spends more than 0.0466 of that bound. The comparison covers absent tips as well because their rate is zero. This first bound of 750 is loose. It illustrates a comparison that also works for nonuniformly perturbed operators.

For the sharper result run two lower columns from the maximum height one. At each tick first compute the feeder column with $b=3$ and an extra load $37/108$ at its lattice row on tick one only. This bounds the actual gate input from below, since the two gates start live. Then compute a second column with $b=17/8$ and extra lattice load one eighth of the current feeder column's lattice value. The [directed calculation](src/network.rs) verifies on all four ticks that the latter column has the larger lattice value. Use that column at every non-feeder site. Each has at most one direct link to a feeder. Replacing a missing such link by the stated weaker neighbor only lowers the solution. At each feeder other lattice links give nonnegative net input by the ordering, including the equal opposite feeder. The repeated profiles are therefore subsolutions on every bank and remain so by the growth comparison. The same proof works at an interior feeder.

| Tick | Feeder cumulative lower dose, rounded down | Other lower dose, rounded down |
|---|---:|---:|
| 1 | 0.437100 | 0.455392 |
| 2 | 0.697930 | 0.768035 |
| 3 | 0.875110 | 1.029400 |
| 4 | 1.002326 | 1.264604 |

For absent sites these are concentration sums used only for comparison. For present sites they are wall doses. To see sharpness set $n=1$, both heights one, both gate thresholds 0.01. By symmetry the feeder cross-link carries no flux. Both gates close at tick one and each initial gate value is at most $37/48$ by its row. Using that as a first-tick load and zero thereafter in a $b=3$ column gives a supersolution including the resulting smaller heights. Its first three doses sum to less than 0.94, verified by the same interval test. Both passages survive to the fourth solve.

### Which geometry sets the price?

Fix an arbitrary actual presence set P, allowing adversarial heights. Suppose $T\ge4$ and at least one gate is live in the fourth solve, including a gate captured at the end of that tick. Require B accuracy at least as demanding as every gate margin ($\epsilon\le\min_s\eta_s$). Take $L=1+\log_2(1/\epsilon)$ for $\epsilon<1$. Form a reference kernel K with **both gates open**, all present prisms closed but their unit wall losses retained, and zero losses on absent v sites. Put $k_i=K_{B,v_i}$. In this regime
$$
 C, Q=\sum_{i\in P}[\log_2(k_i/\epsilon)]_+
               +O_T(M\log(2L)).
$$
Here and below a formula with C and Q means it holds separately for each. There is **no** adverse-tail restriction on heights in this regime.

For the upper estimate every actual inverse is dominated by K, since its rates are at least the reference rates and its active rows form a principal subset. Bound the products by powers of K and use the walk-length split of NETWORK. For the lower estimate keep the tick-four B contribution to the terminal curve. Earlier ticks can stay on v with product at least $4^{-3}$. At tick four at least one gate reaches the banks. The actual inverse for that tick is comparable on connected sites to the inverse at zero heights and the same gate mask. Indeed interpolating positive diagonal perturbations with total size A changes a positive inverse entry by at most a multiplicative $e^A$, since
$$
 \left|\partial_\theta\ln K_{ab}\right|
 \le\sum_y |\partial_\theta r_y|\,K_{ay}K_{yb}/K_{ab}
 \le\sum_y|\partial_\theta r_y|
$$
by the path inequality. The height sum at that tick is less than $1/4$. Thus even the worst entrywise factor is at most $e^{1/4}$ for this step. With any surviving gate, eliminating u and v in each reference bank leaves $H=\operatorname{diag}(m_i)+L_{\rm cube}/8$, where $m_i=13/8$ at present sites and $8/5$ otherwise. The entire B column on a bank is proportional to the origin column of $H^{-1}$ with the appropriate factor $1/(5+3r_i)$ at v. The multiplier is bounded above and below by uniform constants since B reaches both feeders in at most three links. Thus the fourth tick gives at least a fixed multiple of $k_i$. Use only the continuous output in the endpoint lower bound. As $L\to\infty$, the integral formula of SHAPE follows for all tips present, with **the same coefficient $A(13/8)$ for every actual height arrangement** when $n/L\to\infty$. A single unreported moving history need never be reconstructed. For interior feeders and independent presences of density p the same reasoning gives the random limit of SHAPE with the potential for the binary presence field, replacing its density by p. No distribution of the heights is needed. Both results concern the competitive observer facing the full product of possible heights.

### Earlier gates can have a different constant

For completeness let all tips be present with a common actual x. Run the $b=2$ column with that height and write $\bar r_t=1+\bar h_t$, $m_t=(8+5\bar r_t)/(5+3\bar r_t)$. These masses decrease weakly. For each active gate test take $\tau_s=t_s$. For B take the lesser of its output tick and the last tick on which at least one gate participates in the solve. Then
$$
 \ln H_{s,i}=-\phi_{m_{\tau_s}}(i)+O_T(\ln(2+|i|)).
$$
To see this, compare actual bank values to those of the uniform column as in the extinction estimate. The residual at the two feeder links is bounded by $5/2$ including the input from the gates, so the difference in rates has bounded one-norm at each fixed tick. Apply the path inequality above with the same gate mask. For the upper exponent replace all kernels before and through $\tau_s$ by constant multiples of the all-open kernel at $\bar r_{\tau_s}$. Later terms for B propagate only on its isolated scalar. The polynomial kernel-power bound of NETWORK and the homogeneous norm estimate of SHAPE apply. For the lower exponent keep just the last reachable term, pad the earlier ticks at v and use the same bounded feeder factors.

Restore $\eta=\min(1,\min_s\eta_s)$ over all accuracies and margins, $L=1+\log_2(1/\eta)$, with $L\to\infty$. Under the balance assumptions of SHAPE, put $\lambda_s=[\log_2(1/\eta_s)]_+/L$. As $n/L\to\rho\in(0,\infty]$,
$$
 \frac{Q}{L^4}
 =2\int_{[0,\rho]^3}\max_s[\lambda_s-\phi_{m_{\tau_s}}(x)/\ln2]_+\,dx+o(1)
$$
and the same holds for C. This is an asymptotic formula even if the active branch or normalized margins vary. A limit requires convergence of the right side. An early gate close to its threshold can dominate while a later, less screened kernel would dominate a high-precision B observation. All three conclusions are for fixed horizon and fixed conductance scale.
