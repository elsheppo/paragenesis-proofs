# When the same passages survive but the proof changes

Revision 1. Two rocks start with the same amount of liquid, dissolved mineral and solid. Transfer a vanishing fraction of the dissolved mineral from one reservoir to the other. Give both rocks exactly the same microscopic inputs. **With probability tending to one, the very same passages survive. Yet the chance of lacking a short proof changes from nearly zero to about 37%.** The best reader working live still fails about 61% of the time in both rocks.

This refutes a generalization of the [41.61% result](RISK.md) to growth-selected routes. That result requires a smooth transverse boundary and controlled sensitivities. A single blocked site here can make a whole set of unknowns irrelevant. [Changing the spacing alone](RESONANCE.md) breaks a different hypothesis of the original theorem.

[The heterogeneous extension](POPULATION.md) removes the common entrance size. An exponentially small change in storage suffices even with identical starting concentrations. That result also accounts for the reader’s ability to search visibly larger entrances first.

## What is measured

One question reveals the next binary digit of a chosen private number. Inputs are independent uniform on $[0,1]$. Prefix boxes include both endpoints. Both binary names are allowed. A reader must prove the answer for every completion or refuse. Public calculation is free. Nobody gets a free observation of fluid, topology or the output. Let

* $C_q$ be the probability that even someone who knows the sample cannot find a proof of at most q digits.
* $A_q$ be the least refusal probability among all adaptive trees spending at most q digits.
* $F_q$ be the same minimum with the allocation fixed before any answers. Early acceptance is harmless. Skipping a dead row and redirecting reads counts as adaptation.

These are three probabilities at the **same budget**, with $C_q\le A_q\le F_q$. Each randomized policy is a mixture of trees, each required to be sound. Physical time and machine time are different quantities from q.

### Results at a glance

Let k be the number of sites in each passage and m the number of passages, chosen below so that about one complete passage is expected to remain. All limits in this table use $\lambda=1$. The minus and plus rows use the same m and q, defined in [the matched pair](PAIR.md).

| Experiment | Budget | Hindsight $C_q$ | Live $A_q$ | Fixed $F_q$ |
|---|---|---:|---:|---:|
| Minus, slightly less solute at A | matched | $e^{-1}$ | $e^{-1/2}$ | 1 |
| Plus, slightly more solute at A | matched | 0 | $e^{-1/2}$ | 1 |
| Standard loading, no shared uncertainty | $1.5m$ | 0 | $e^{-3/4}$ | 1 |
| Standard loading with uncertain common supply | $m\log_2 k$, k a power of two | ≈0.05838 | ≈0.27480 | 1 |
| Either supply setting | $2\beta mk\log_2 k$, $0<\beta<1$ | 0 | 0 | $e^{-\beta}$ |

The first two rows also have a **finite** separation at k = 4096. The chance of even one different surviving passage is below 0.0005. The ratios $C_q/A_q$ are respectively above 0.54 and below 0.002. The bound is analytic. The corresponding number of passages is enormous. The largest full random trials here have 17,966 passages. [The sharp live and fixed laws](SEARCH.md) give the policies and lower bounds and explain how a shared supply changes the search.

## 1. Growth and a downstream consequence

Connect two well-mixed terminals A and B by m parallel chains of k fluid sites. All edges have conductance one. Each site has fluid volume one, and each terminal volume $mk$. Write V for the diagonal volume matrix of the current fluid graph and L for its graph Laplacian. In two successive unit ticks solve

$$
 (2V+L)u_t=V u_{t-1}.
$$

This is backward Euler with unit reaction rate. Deposit $V_i u_{t,i}$ at each live vertex. Each site starts with a solid height $X_{ri}$ in unit area. Capture it after a solve when its height including deposits reaches or exceeds $9/8$. Keep the entire deposit, immobilize the residual dissolved mass there, and delete its incident edges before the next solve. Terminals never close. The remaining pieces of every chain continue reacting, including pieces connected to neither end. An initial tip does not displace the unit store in this discrete model. It grows across its outlet. Summing the equations gives exact mass conservation across mobile, deposited and immobilized stores. The starting solid is carried separately.

Each row r has independent site inputs $X_{ri},Y_{ri}$ and there are m independent supply inputs $Z_j$, all with the prior above. At time zero set

$$
 u_0=1+(Y-1/2)/8+\delta(\bar Z-1/2)/8 .
$$

The terminal Y values are public, $y\in[0,1]$ at A and $1-y$ at B. Standard loading is $y=1$. With $\delta=0$ the Z inputs can be omitted. With $\delta=1$ their mean changes the common initial concentration. It has no free readout. The possible initial range is $[7/8,9/8]$. Within any one realization its span is at most $1/8$.

**Decide whether A still communicates with B after tick two.** There is no prescribed chain selection, seal or switch. Fluid in the unblocked pieces changes the concentrations at both shared terminals. An [exact matched example](evidence/branch_witness.tsv) moves one tip from site 3 to 5 in zero-based indexing, the opposite end of the competing row. The other row's last tip stays at $25295/65536$. Its two possible deposits have the common denominator 1920424439808, with numerators 1419553081344 and 1418949916224. Only the former plugs. The first exploratory tip $24680/65536$ left both open. This witness was chosen between the two thresholds. It measures possibility.

For an equivalent macroscopic decision, latch the graph at tick two and inject a separate unit label at A. Mix by one implicit step $(V+\Delta L)c=e_A$ with $\Delta=6(3mk)(3k+1)$, then precipitate all label in place. **Does B receive more than 1/8?** Disconnected means zero. If connected, the component has volume $W\le3mk$ and diameter $D\le3k+1$. By the pairwise variance identity and Cauchy along a path,
$$
 \sum V_i(f_i-\bar f)^2\le(WD/2) f^\top L f.
$$
On mean-zero vectors the resolvent therefore contracts the V norm by at least a factor of 13. The initial concentration has norm $1/\sqrt{V_A}$ and conversion to B mass costs $\sqrt{V_B}$. Thus the B mass is at least $1/3-1/13>1/4$. The clock grows with the system size. This establishes the binary decision with a fixed margin, without claiming the cost of an exact continuous dose. The native chemistry may continue in parallel on the latched graph. [The witness](examples/branch_witness.rs) measures both reactions and gives label masses zero and 0.347725602682.

## 2. Uniform bounds despite unknown captures

Let $B=(4I-\mathrm{adjacency\ of\ a\ chain})^{-1}$, $P=B+B^2$, $A_0=P/8$, and
$$
 d=(3B+2B^2)e_1/32,\qquad d'_i=d_{k+1-i},\quad
 \ell=21/64,\quad H=27/64,\quad s=3/32 .
$$
Here $A_0$ is a matrix, distinct from the terminal and from adaptive risk. Its entries are positive. Let $\gamma=3\delta/32$ and $G=\gamma(\bar Z-1/2)$. Drop r from a single row. Define
$$
 T_i=\ell+(1-y)d_i+y d'_i+\sum_j(A_0)_{ij}(1-Y_j),\qquad
 e=(P+B)(e_1+e_k)/(32k).
$$
In particular $A_0{\bf1}=s{\bf1}-d-d'$, $\ell\le T_i\le H$, $\|d\|_1\le1/16$ and $\|e\|_1\le5/(64k)$. These follow from $B{\bf1}\le{\bf1}/2$, symmetry and the two missing neighbors of the chain. For a one-site chain both endpoints contribute.

For every realization simultaneously,
$$
 \{\forall i:\ X_i<T_i-G-e_i\}
 \ \subseteq\ \{\text{row survives}\}
 \ \subseteq\ \{\forall i:\ X_i<T_i-G+e_i\}. \tag{1}
$$

**Proof.** The maximum principle bounds live concentrations at step t by the two initial extrema divided by $2^t$. At either terminal the row equation bounds departure from half its previous value by $2^{-t}/(16k)$ since at most m live neighbors remain. Thus at both steps the error from the no-exchange value $u_{0,\mathrm{end}}/2^t$ is at most $1/(32k)$. This holds for every pattern of previous captures.

On a hypothetically intact row use those no-exchange end values. Applying B twice gives cumulative uptake with input matrix P and terminal coefficients $(P/2+B/4)e_1$ and its reflection. Subtract from $9/8$ to get $T-G$. The two terminal error contributions are bounded by e. An actually surviving row underwent both intact solves, proving necessity. For sufficiency the first intact solve is always real. If a site would already have plugged, its cumulative uptake on the fictitious continuation with the actual terminal values would be at least as large, by positivity. This contradicts the strict sufficient inequalities. Thus the second solve is intact too. This avoids any assumption that actual captures are monotone in every input. ∎

A first X bit of one rules out a whole passage, since any intact row deposits at least $21/32$ by step two. Setting all X to zero guarantees survival. For a row score write $S=\min_i(T_i-X_i)$, and $S^\pm$ for the same formula with $T_i\pm e_i$. For prefix boxes use the high X,Y endpoints in $S^-$ and the low ones in $S^+$. One lower score above the high supply shift proves open. All upper scores at most the low shift prove closed. Unknown rows can always be killed if each has a completely unread X. The argument for necessity will change several rows simultaneously. The uniformity in (1) is essential there.

## 3. Probability of an intact row

Let $p_k(u)=\Pr(S>u)=\mathbb E\prod_i(T_i-u)$ for $|u|\le1/8$. Choose $m$ nearest to $\lambda/p_k(0)$ for fixed $\lambda>0$ unless a common reference loading is specified. This is a public choice before sampling. The elementary bounds $\ell^k\le p_k(0)\le H^k$ suffice for most results. In particular $m$ grows exponentially but $m=o(4^k)$ by an exponential factor. The row scores are independent. The real survivors need not be.

For bounded real t, uniformly on compact sets,
$$
 m\Pr(kS^\pm>t)\ \longrightarrow\ \lambda e^{-at},
 \qquad a=\lim_k -(\log p_k)'(0)/k. \tag{2}
$$
Indeed widening by e changes the product by a factor $1+O(1/k)$ by its summed bound. The same applies to loading perturbations of order $1/k$. Thus the chance of even one misclassified route at any particular bounded scaled threshold tends to zero. No analogous assertion is made about the full set of partial blockages.

**Proof of the pressure limit.** Join two chains by one edge. The block inverse increases entrywise by its nonnegative walk expansion. Hence the total entrywise change of $A_0$ is at most $1/4$ by the row-sum deficits of the two old chains. The two old and one new bias profiles together contribute at most $3/16$ in summed absolute value. At identical private Y the change in log product is at most $(7/16)/(\ell-1/8)$. Integrating preserves these multiplicative bounds. Adding and subtracting this constant gives subadditivity and superadditivity of the shifted log probabilities. Their normalized limit exists with error at most the same constant divided by k, by repeating blocks.

The product on the convex cube is jointly log concave in $(u,Y)$ on this interval. [Prékopa’s marginal theorem, Theorem 6](https://rutcor.rutgers.edu/Prekopa/pdf/SCIENT2.pdf#page=8) gives concavity of $\log p_k$. Differentiating under the normalized product density gives
$$
 -(\ell-1/8)^{-2}\le
 \frac{(\log p_k)''}{k}=
 \frac{\operatorname{Var}(\sum_i 1/(T_i-u))-\mathbb E\sum_i 1/(T_i-u)^2}{k}\le0 .
$$
Uniform second derivative bounds and convergence give convergence of the first derivatives at interior points by difference quotients. The rate here is $O(k^{-1/2})$ by choosing the same scale for the difference step. Taylor expansion at $t/k$ proves (2). Changing y contributes only bounded log cost, so the limiting slope is independent of the public end split.

## 4. An inexpensive enclosure of a very small probability

The following gives both a numerical bound on a and a way to work far beyond direct expansion. Put $M=A_0$, $s_j=\sum_i M_{ij}$ and $m_i=\mathbb E T_i=3/8+(1/2-y)(d_i-d'_i)$. For a set J of sites let $\mathbb E_J$ use density proportional to $\prod_{n\in J}T_n$. For any J excluding i, with $q_j=Y_j(1-Y_j)$, integration by parts followed by cancellation of one factor gives
$$
 \mathbb E_J T_i
 =m_i+\frac12 \sum_j M_{ij}\sum_{n\in J} M_{nj}
 \frac{\mathbb E_{J\setminus\{n\}}q_j}
      {\mathbb E_{J\setminus\{n\}}T_n}. \tag{3}
$$
Conditionally on all other coordinates a product density w is decreasing and convex in one coordinate x. It satisfies $0\le w''\le(s/\ell)^2w$. Since $(-[x(1-x)]^2/12)''=x(1-x)-1/6$, integrating twice gives
$$
 \frac1{6(1+(s/\ell)^2/48)}\le\mathbb E_J q_j\le1/6.
$$
The lower inequality uses $q_j^2\le q_j/4$. Thus for $v_i=\sum_j M_{ij}(s_j-M_{ij})$ the mean in (3) lies between $m_i$ and $m_i+v_i/(12\ell)$. Substitute these bounds back into (3) for a tighter enclosure. Take J to be the preceding rows of the product to multiply successive conditional means for $p_k(0)$. Take J to be all except i and average the reciprocal means to get the normalized slope. The sums over n can be accumulated by columns. This costs quadratic work and space, with no rare-event sampling. For shifted or widened factors replace $m_i$ and the common lower floor accordingly.

In the bulk $m_i$ tends to $b=3/8$ and $v_i$ to
$$
 v=s^2-\frac{137}{27648\sqrt3}.
$$
For verification put $\rho=2-\sqrt3$ and $r=2\sqrt3$. The full-line inverse has kernel $\rho^{|j|}/r$. Differentiating the inverse in its diagonal gives $M_\infty(j)=\rho^{|j|}(4/3+|j|/r)/(8r)$. Sum the squares by differentiating the geometric series twice. Finite-chain entries are dominated by the full-line entries by the walk expansion. Their total row deficits sum to at most $1/8$, so the summed difference of squared norms is bounded, as is $\sum_i |v_i-v|$. In (3) replacing $m_n$ by b and $v_n$ by v in the denominator bounds costs only $O(1)$ summed over i, by the column sums and positive floors. This yields
$$
 \frac1{b+v/(12b)}
 \le a \le
 \frac1{b+v/[12(1+(s/\ell)^2/48)(b+v/(12\ell))]}.
$$
In particular $2.65733<a<2.65739$. These are analytic bounds. The finite [Rust checks](evidence/branch_scale.tsv) enclose probabilities down to about $1.95\,10^{-218}$ at 512 sites. The reference subset expansion uses positive products and uniform moments through 12 sites. Its cost is $O(k3^k)$.

Read [the discontinuity proof](PAIR.md) and [the search laws](SEARCH.md) for the information results. [The test record](BRANCH_TESTS.md) distinguishes measured values, illustrative diagnostics and theorem bounds.
