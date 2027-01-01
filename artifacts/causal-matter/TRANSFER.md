# What can cross an unseen interface?

**Transfer theorem, version 1.** A known region can have many mouths. Beyond a cut, fluid can connect them, split, react, or disappear. With reciprocal passive transport, the change in the mouth response has a **nonnegative Gram factorization**. For a class of three-dimensional passages we can also go backwards from the factors to physical passage areas. This gives sharp restrictions on which collections of couplings are possible.

The [Rust solver](src/transfer.rs) computes single-mouth bounds, constructs exact simultaneous connections on triangle-free patterns, and encloses a finite sequence of coupled reservoir solves. A local threshold can be forced even when the transport behind a cut remains ambiguous. The [independent tests](tests/transfer.rs) compare the certificate with unreduced systems.

## 1. Access and conclusions

At one frozen tick the observer knows a core, the mouths, and a set of cuts separating the core from everything unresolved. Each mouth is equipotential. Positive flux goes **from** the mouth **into** the connector. The unknown region may join several cuts, block a subset, or absorb solute. The homogeneous Dirichlet-to-Neumann matrix $Y$ maps the mouth concentration vector $u$ to total mouth fluxes. There are no interior sources in this definition. Stored inventory returns as a separate affine load in §6.

We distinguish three questions.

1. Which inequalities hold for every compatible exterior without a single read beyond the cuts?
2. For a declared class of possible geometries, which couplings are actually attainable at one tick?
3. When is a sequence of such bounds sufficient for an irreversible event and output history? When are the bounds necessary?

The observer may additionally know selected off-diagonal responses. Those are **measurements**, not free consequences of knowing the core. The construction below tests compatibility of exact measurements at a fixed tick. It does not assign unit cost to identifying a whole response matrix. The default dynamic bound uses only public collar data and known host coefficients. All statements are worst-case. There is no probability model.

## 2. General theorem for a passive core

Use a real symmetric nonnegative quadratic energy, for example

$$
 E(v)=\int_\Omega \nabla v^\top K\nabla v + \rho v^2
       +\int_{\partial_R\Omega} \kappa v^2
       +\sum_{ab}g_{ab}(v_a-v_b)^2 .
$$

Here $K$ is uniformly positive definite and $\rho,\kappa,g\ge0$. Use the associated bilinear form $E(v,w)$. No factor of $1/2$ enters the flux convention. A sufficient geometric setting is a finite collection of bounded Lipschitz pieces with bounded coefficients, positive-area terminals separated from one another and from the cuts, ordinary Sobolev traces, and passive trace matching or equipotential joins. Floating components with no imposed data or volume, wall or ground loss can have arbitrary additive constants.

For rougher exteriors the precise assumptions are the following.

* The known and added energies are nonnegative and additive under gluing. Restrictions to the core are admissible with free cuts. Every core field with zero cut traces extends by zero to a global field with the same energy. The unit mouth data have finite-energy lifts. Boundary conditions away from the cuts stay fixed.
* Use a scalar Markov energy. Positive-part clipping and truncation to $[0,1]$ preserve admissibility with clipped traces and do not increase energy. These properties hold on each side and across allowed joins. The zero-mouth space $V$ is dense in its real $L^2$ space and closed in the norm $(E+\|\cdot\|_2^2)^{1/2}$. Finite internal nodes can use counting measure. Prescribed boundary values do not carry independent $L^2$ mass.
* Assume energy minimizers exist, up to unconstrained null modes, whenever we use the minimizing fields. In the collar argument require clipping of the hidden field at one to glue to the corresponding clipped collar traces. No smooth normal derivative is needed.

Let $N,D$ denote the core response with the cuts respectively free and fixed at zero. Write $A\preceq B$ for positivity of the quadratic form of $B-A$. A matrix is **completely positive** (CP) if it is a finite sum $\sum_k v_kv_k^\top$ with $v_k\ge0$ componentwise.

**Theorem 1.** Every admissible homogeneous completion satisfies

$$
 N\preceq Y\preceq D,\qquad B=D-Y\ \text{is CP}.
$$

All three response matrices have nonpositive off-diagonals and nonnegative row sums. Thus, writing $g_{ij}=-Y_{ij}$ for $i\ne j$ and $h_i=(Y\mathbf1)_i$ for the net loss coefficient,

$$
 g_{ij}\ge -D_{ij},\qquad 0\le h_i\le(D\mathbf1)_i .
$$

The order on quadratic forms alone would not imply the first inequality. With $H=D-N$, a second bound useful on a general core is

$$
 |v^\top(Y-(D+N)/2)w|
 \le \tfrac12\sqrt{(v^\top H v)(w^\top H w)}.
$$

**Proof.** The minimum energy at fixed mouth values is $u^\top Yu$. Restriction and zero extension give the two form comparisons. The last display follows by diagonalizing the centered form in the $H$ metric on its range. The positive semidefinite forms $D-Y$ and $Y-N$ sum to H and therefore both annihilate $\ker H$. Clipping descends to the minimum energy on the mouths. Comparing $e_i-t e_j$ with its positive part for $t>0$ gives $Y_{ij}\le0$ on taking $t\downarrow0$. Clipping $\mathbf1+t e_i$ at one gives $(Y\mathbf1)_i\ge0$. The argument applies to $D$ and $N$.

For the stronger claim, let $v_i$ minimize core energy at $e_i$ with zero cuts, extended by zero outside. The bounded functional $f_i(w)=-E(v_i,w)$ on $V$ is positive. Indeed for $w\ge0$ the core part of $(v_i-\epsilon w)^+$ is an admissible zero-cut competitor. Hence
$E(v_i)\le E((v_i-\epsilon w)^+)\le E(v_i-\epsilon w)$.
Divide by $\epsilon>0$ and take the limit.

Let $A$ be the nonnegative self-adjoint operator of the closed form on $V$. For $\eta>0$, $T=(A+\eta I)^{-1/2}$ maps $L^2$ isometrically onto $V$ with the shifted form norm. It preserves positivity since

$$
 T=\pi^{-1}\int_0^\infty t^{-1/2}(A+(\eta+t)I)^{-1}\,dt
$$

and every shifted resolvent is positive by minimizing its quadratic functional and clipping negative values. Therefore $f_i\circ T$ has a nonnegative $L^2$ representative. Their Gram matrix $B_\eta$ is CP by nonnegative simple-function approximation. The finite-dimensional CP cone is closed since its trace-one slice is the convex hull of a compact set of unit rank-one generators. Completing the square gives

$$
 u^\top B_\eta u =
 \sup_{w\in V}\{2\sum_i u_i f_i(w)-E(w)-\eta\|w\|^2\}
 \uparrow u^\top(D-Y)u .
$$

For the limit, use each fixed $w$ as a competitor and minimize the original energy of $\sum_i u_i v_i+w$. Polarization and closedness finish the proof, including floating components.

This proof tolerates arbitrary repeated changes outside the common core **at each frozen tick**. It fails if a crystal makes a new connection around a cut, or removes core material outside the assumed uncertainty set. Update the core or enlarge the admissible class before using the result again.

## 3. Product collars and the converse

Take disjoint passages $[0,L_i]\times\Sigma_i$ with cross-sectional area $a_i>0$, insulated sides, constant diffusivity $k_i>0$ and constant volumetric loss $\rho_i\ge0$. The mouth is at zero, the cut at $L_i$. Set

$$
 z_i=L_i\sqrt{\rho_i/k_i},\qquad
 d_i=(k_i a_i/L_i)z_i\coth z_i,\qquad s_i=\operatorname{sech}z_i,\qquad
 D=\operatorname{diag}(d),\quad S=\operatorname{diag}(s).
$$

Use $z\coth z=1$ at zero. A missing collar contributes zero and can be dropped. The numerical enclosure also accepts the limiting coefficient $s_i=0$. Normalizing measured couplings requires $s_i>0$. Cross-sectional averaging of the weak equation against axial test functions gives the exact one-dimensional equation for the **mean**, even for a nonuniform cut trace $q_i$. Thus the mouth flux is $d_i(u_i-s_i\bar q_i)$. In particular $N_{ii}=d_i(1-s_i^2)$ with no off-diagonals. All unknown reactive walls and joins beyond these collars may vary.

**Theorem 2.** For these data there is a matrix $M$ with

$$
 \boxed{Y=D-SMS,\quad M\ \text{CP},\quad M\mathbf1\le d.}
$$

Conversely every such $M$ is realized if each collar may be partitioned longitudinally into parallel insulated shafts of arbitrary area sharing one mouth and the same $k_i,L_i,\rho_i$, and their tips may be identified in ideal lossless mixing nodes or grounded. This is an exact class of hybrid continuum and junction systems. The realizations need not fit a single prespecified unsplit duct or finite-conductivity exterior.

**Proof.** Positive diagonal rescaling of $B$ preserves CP. For the row inequality prescribe $u_i=1/s_i$. The free-tip profile in collar $i$ is $\cosh(z_i(1-x/L_i))$ with terminal value one. Clip the global solution above this profile on each collar and above one outside. The traces still match. In each collar the free solution is orthogonal in energy to every zero-mouth perturbation. Clipping its excess therefore cannot increase energy and strictly reduces it for a positive excess of nonzero energy. The excess vanishes at the mouth, so it must vanish throughout. It follows that $\bar q_i\le1$ and $(M\mathbf1)_i=d_i\bar q_i\le d_i$. This argument also handles exterior grounds.

For the converse factor $M=\sum_\ell v_\ell v_\ell^\top$ with nonnegative, nonzero factors, and let $T_\ell=\sum_i v_{\ell i}$. Give the shaft from $i$ to tip node $\ell$ grounded admittance $r_{i\ell}=T_\ell v_{\ell i}$, hence area fraction $r_{i\ell}/d_i$. The sums fit by the row inequality. Ground the unused area. Conservation at node $\ell$ gives tip concentration
$\sum_i r_{i\ell}s_i u_i/\sum_i r_{i\ell}$.
Eliminating it contributes $r_{\cdot\ell}r_{\cdot\ell}^\top/\sum_i r_{i\ell}=v_\ell v_\ell^\top$ to $M$. A singleton shaft ends in a free tip. Equal row sums exactly describe this model without exterior grounding. **Loss inside a collar still remains.**

For a general core without the product assumption, the looser row budget $B\mathbf1\le D\mathbf1$ follows from Theorem 1. The partial tests below give necessary inequalities using that budget, without a general converse.

## 4. What selected entries can coexist?

Work in normalized coordinates $x_{ij}=M_{ij}=g_{ij}/(s_i s_j)$ for $i\ne j$. Let $E$ be the positive observed pairs. Observed zeros must stay zero. Put $A_x$ equal to the symmetric adjacency matrix of those pairs with zero elsewhere, $b=A_x\mathbf1$, and $Q_x=\operatorname{diag}(b)+A_x$.

**Theorem 3.** With only off-diagonal observations and the public capacities $d$, exact split-collar feasibility is equivalent to

$$
 C_x=\operatorname{diag}(d-b)+A_x\ \text{CP}.
$$

If $E$ is triangle-free, this is equivalent to $Q_x\preceq D$. The matrix here is the **signless** Laplacian. A test with the ordinary Laplacian can pass impossible data.

**Proof.** In any feasible CP factorization consider a layer $vv^\top$ with two positive coordinates $a,b$ forming a nonedge. Move their combined weight entirely to $a$ or entirely to $b$, mixing the two resulting outer products with probabilities $v_a/(v_a+v_b)$ and $v_b/(v_a+v_b)$. This preserves all queried positive cross-products, all zero products and all row sums, since the total layer weight is unchanged. In each child the support shrinks. Repeating leaves only cliques. Top up row deficits by adding nonnegative diagonal entries. The resulting matrix must be $C_x$. Its converse follows from Theorem 2. This argument can change diagonal entries. Do not use it to retain measured diagonals.

On triangle-free support every layer has at most two nonzero coordinates. Flipping the off-diagonal sign in each two-coordinate layer preserves positive semidefiniteness. Their sum becomes $D-Q_x$. Conversely if this latter matrix is positive semidefinite, choose $p>0$ with $(D-Q_x)p\ge0$. Such a vector exists componentwise by applying Perron–Frobenius to $\alpha I-(D-Q_x)$ for large $\alpha$. Allocate from $i$ to $j$ shaft weight $r_{ij}=x_{ij}(1+p_j/p_i)$. The inequality on $p$ makes the total fit, and the harmonic combination $r_{ij}r_{ji}/(r_{ij}+r_{ji})$ gives $x_{ij}$ exactly. Finish unallocated shafts with free tips.

More generally a clique-block test suffices and is necessary. Decompose $C_x$ as a sum of embedded CP blocks on maximal cliques. This follows by grouping the nonnegative rank-one factors. If every clique has size at most four, each block only requires positive semidefiniteness and entrywise nonnegativity, by the classical small-order CP theorem. This can require a joint semidefinite feasibility solve.

**Adversaries.** On a five-cycle take $d_i=100$, $x_{ij}=27$ on every edge. Every individual row fits and the ordinary Laplacian has largest eigenvalue $27(5+\sqrt 5)/2<100$. Yet $Q_x$ has eigenvalue $108$. Conversely on a triangle with $d_i=3$, one common tip produces every $x_{ij}=1$ although $Q_x$ has eigenvalue four. This explains both the rejection and the explicit triangle refusal in `realize`.

**Complexity boundary.** The general feasibility problem with unbounded rational data is at least as hard as strong completely positive membership. Given a symmetric nonnegative rational matrix H, discard zero rows and columns, prescribe $s_i=1$, $d=H\mathbf1$ and observe every off-diagonal $x_{ij}=H_{ij}$. The canonical matrix in Theorem 3 is H itself. Negative entries can be rejected directly. Consequently the unrestricted problem inherits the polynomial-time Turing NP-hardness of [Dickinson and Gijben, Theorem 5.3](https://optimization-online.org/wp-content/uploads/2011/05/3041.pdf#page=10). This is a complexity statement about general rational instances, not the fixed-size integer API.

The ideal junction hypothesis matters. Two unit lossless collars joined through a finite conductance h have mutual conductance $h/(1+2h)<1/2$. Attaining 1/2 requires the ideal common trace or its equivalent. Splitting a mouth can also avoid couplings that a connected unsplit interior would necessarily create. In a finite graph sequential scalar Schur elimination already yields nonnegative rank-one decrements and clique fill, as in [Dörfler and Bullo, Eq. 3.4 and Thm. 3.4](https://arxiv.org/pdf/1102.2950#page=13).

## 5. One row, including its diagonal

For a fixed $i$ put $x_j=M_{ij}$ for $j\ne i$ and $a=M_{ii}$. Among active donor mouths require $0\le x_j<d_j$. A zero capacity forces a zero cross term. The sharp feasible interval is

$$
 \sum_{j\ne i}\frac{x_j^2}{d_j-x_j}\le a\le d_i-\sum_{j\ne i}x_j .
$$

Indeed the trailing block is bounded above in quadratic forms by $\operatorname{diag}(d_j-x_j)$ because its entries are nonnegative and its row sums fit. Increasing the block to that diagonal leaves a positive semidefinite matrix. A positive off-diagonal with zero diagonal is impossible, and the Schur complement gives the left inequality. The right inequality is the row budget. For sufficiency join a shaft of weight $r_j=d_j x_j/(d_j-x_j)$ from $i$ to the whole tip of $j$. This consumes $\sum r_j\le d_i$ and produces the lower endpoint. Split the residual at $i$ between free and grounded tips to reach any intermediate diagonal.

In particular $g_{ij}\le s_i s_j d_i d_j/(d_i+d_j)$. Pairing all of two mouths attains it. Simultaneous maximizers need not exist. Two targets cannot both claim the full capacity of a single donor.

For a given nonnegative vector $u$, write $y=Su$ and $w_j=(y_j-y_i)_+$. Let $G_i(u)$ denote the greatest possible relief $[(D-Y)u]_i$. Then

$$
 G_i(u)=s_i\left(d_i y_i+\phi_i\right),\qquad
 \phi_i=\max_{\substack{r_j\ge0\\\sum r_j\le d_i}}
 \sum_{j\ne i} w_j\frac{d_jr_j}{d_j+r_j}
 =\min_{\theta\ge0}\left(d_i\theta^2+
    \sum_{j\ne i}d_j(\sqrt{w_j}-\theta)_+^2\right).
$$

Use the upper diagonal endpoint, ignore unprofitable donors, and substitute the shaft weights. For the last equality subtract the price $\theta^2 r_j$ in each summand and maximize separately. The optimum has $r_j=d_j(\sqrt{w_j}/\theta-1)_+$. If there is a positive gain and $d_i>0$, the unique price exhausting the budget satisfies
$\theta=\sum_{j\in J} d_j\sqrt{w_j}/(d_i+\sum_{j\in J} d_j)$
on $J=\{j:\sqrt{w_j}>\theta\}$. Otherwise the gain is zero. Any primal split and any nonnegative dual price still give valid lower and upper bounds.

For $d=(1,1,1)$, $s=\mathbf1$, $u=(0,1,0.36)$ the optimal target split is $(7/8,1/8)$ with relief $38/75>1/2$. A single common equipotential tip cannot attain that value. Loss at a mouth ranges from $d_i-G_i(\mathbf1)$ to $d_i$. It can fall **below** the free-tip value even though $Y\succeq N$. At $d=(1,1)$, $s=(1/2,1)$, a short between the tips reduces the first row sum from $3/4$ to $5/8$.

## 6. Geometry error and irreversible chemistry

### Imperfect known collars

Suppose a reference passage is deformed by a bi-Lipschitz map with singular values in $[\ell,h]$, $0<\ell\le1\le h$. Transport scalar coefficients with the map and identify the cut traces consistently. Compare each exterior to **the same exterior** attached to reference collars. The pullback of the gradient energy in three dimensions has pointwise eigenvalues $|\det J|/\sigma_i^2$ between $\ell^2/h$ and $h^2/\ell$. The volume term scales between $\ell^3$ and $h^3$, and surface terms between $\ell^2$ and $h^2$. Hence, with $m=\min(\ell^3,\ell^2/h)$, $M_*=\max(h^3,h^2/\ell)$ and $\delta=\max(1-m,M_*-1)$,

$$
 mY\preceq Y'\preceq M_*Y,\qquad
 |v^\top(Y'-Y)u|\le\delta\sqrt{(v^\top Dv)(u^\top Du)} .
$$

Minimize the compared energies and apply the same centered-form argument as in Theorem 1. The unchanged exterior needs no regularity beyond that theorem. The **known** collars cannot pinch off via a map with $\ell>0$. A closing collar must instead be updated by a separate valid coefficient enclosure, removed after known closure, or absorbed into the uncertain region.

Small symmetric volume and small Hausdorff distance do not suffice. For example, [Khrabustovskyi and Plum](https://arxiv.org/pdf/2106.10216), equations (1.3)–(1.8), Example 1.1 and Theorem 2.1, give an operator error bound for periodic spherical Robin holes. With unit Robin parameter in three dimensions, radius $r$ and period $\varepsilon$, the limiting sink is the limit of $PQ/(P+Q)$ with $P=4\pi r^2/\varepsilon^3$, $Q=4\pi r/\varepsilon^3$. The two sequences $r=\varepsilon^{3/2}$ and $r=\varepsilon^2$ have identical hole centers and vanishing volume difference, but limiting sinks $4\pi$ and zero. A Dirichlet eigenmode in a unit backward Euler step sees different limiting responses.

### A sufficient history certificate

Take unit-volume host sites and unit ticks. Let $r_i\ge0$ be a current uptake coefficient, $g^0_{ij}\ge0$ known reciprocal host conductances, $L^0$ their Laplacian and $f=c_{\rm prev}+{\rm load}\ge0$. The host solves

$$
 [I+\operatorname{diag}(r)+L^0+Y']c=f,\qquad
 P_i^+=P_i+r_ic_i .
$$

$P_i$ is cumulative deposit. Sources, including any bounded affine return from hidden inventory, go in the load. The exact step conserves mass,

$$
 \sum_i f_i=\sum_i(c_i+r_ic_i)+\mathbf1^\top Y'c .
$$

For a stored guest, the homogeneous term includes transfer to storage. Account for its affine return separately. For example, with the hidden block $A_H$ of a passive implicit solve, cross block $-K$, and previous hidden inventory $b_H$, elimination adds $KA_H^{-1} b_H$ to the host right-hand side. For a unit ceiling on guest-only concentrations this return is bounded by $K\mathbf1$. A sharp homogeneous estimate never licenses silently zeroing that source. A precursor can be enclosed first and its nonnegative conversion added to the second solve as in [the fixed-prefix derivation](CUT.md).

Initialize each mouth to $[0,\max f_i^{\rm hi}]$. This follows by the maximum principle using the signs and row sums in Theorem 1. Write $U$ for the vector of current upper bounds and $F_i=f_i+\sum_jg^0_{ij}c_j$. For every compatible completion,

$$
 \begin{aligned}
 e_i &=\delta\sqrt{d_i\sum_jd_j U_j^2},\\
 [F_i-e_i]_+ &\le
 (1+r_i+\textstyle\sum_jg^0_{ij}+d_i)c_i
 \le F_i+G_i(U)+e_i .
 \end{aligned}
$$

Indeed $SMS$ is entrywise nonnegative and §5 bounds its product with $U$. The deformation error applies to the same reference completion. Intersect with these divided intervals after each simultaneous sweep. Every finite sweep is sound. The practical solver uses independent intervals for $r$, $d$, $s$, $f$ and cumulative deposits. It may count the same uncertainty twice. For exact undeformed coefficients the upper Jacobi map has infinity-norm Lipschitz bound
$\max_i(\sum_jg^0_{ij}+d_i)/(1+r_i+\sum_jg^0_{ij}+d_i)<1$
since each possible relief row sums to at most $d_i$. Convergence to that enclosure does not assert that a single exterior maximizes all entries.

For each declared threshold $T_i$, decide true when $(P_i^+)_{\rm lo}\ge T_i$, false when $(P_i^+)_{\rm hi}<T_i$, otherwise refuse. If all prior decisions agree and the caller's next input bounds cover **every** continuation of that prefix, these comparisons preclude a first disagreement. Thus a deterministic discrete host update depending only on those decisions and shared public data is forced. A cumulative output is certified to full width $\epsilon$ only if the caller also checks its projected interval at every requested tick. Separated inventory must continue to evolve. Moving a cut may require remapping inventory and conservative load bounds. Changes decided solely by hidden internal topology require additional observations if that topology is itself an output.

### A sharp, time-consistent example

Start two unit reservoirs at $(1,0)$ with unit time step and rate $1/4$ on both. No load or direct link. Two lossless collars have $d_i=1/16$. A gate removes both after reservoir A has deposited at least $0.33$. The removal represents the gate rule, with deposition accounted at A. It assumes no inventory in the opening. Allow arbitrary passive source-free split connections until the gate closes.

On tick one A deposits at most $1/5$. Grounding all tips minimizes A at each step because the right-hand relief is nonnegative. By tick two A therefore deposits at least
$\tfrac14(16/21+(16/21)^2)>0.33$.
Removal after tick two is forced. This gate time is the last-path loss time when a path survives until gate closure. A guest that never joined the collars has no such path.

For any realized sequence write the response as a two-site link $0\le g_t\le1/32$ and nonnegative shunts. Removing shunts at the **same** $g_t$ gives a componentwise upper solution by positivity. The sum mode of that comparison solve decays by $4/5$ per tick and the difference mode by $1/(5/4+2g_t)$. Hence B's cumulative deposit at time $T$ has exact upper endpoint

$$
 W_T=\frac18\sum_{t=1}^T
 \left[(4/5)^t-(16/21)^{\min(t,2)}(4/5)^{(t-2)_+}\right].
$$

One common tip until removal attains this trajectory. Separated free tips attain zero. Both are irreversible and agree on the gate rule. If an initially open route is required, pairing an arbitrarily small positive fraction of each tip until removal approaches zero. At each horizon this is the exact worst-case diameter. For the whole curve through tick 12, the sup-norm minimax radius without observations is $W_{12}/2$ because the midpoint curve works for all compatible histories.

The first test target, full width $0.03$, failed. Here $W_{12}\approx0.03875567058$. The generic 20-sweep solver gives width $0.04011524235$, within 3.6% of this necessary diameter. Both positive deposit growth after closure and invariance under a post-gate intervention at A are checked.

**Time limitation.** The converse of Theorem 2 is a frozen-time result. For example a sealed pair on tick one and a conducting pair on tick two are individually attainable matrices, but an irreversible flow domain that can only lose paths cannot realize that sequence. Even unchanged topology can carry hidden inventory. A refusal from a sequence of outer boxes is not an indistinguishability lower bound. The example above obtains such a lower bound because it constructs two full histories.

## 7. Implementation and reproducibility

Run from this crate.

```sh
cargo +1.95.0 test --offline --locked --release --test transfer
cargo +1.95.0 test --offline --locked --release --lib
```

* `Collar::prism` encloses $d,s$ without taking library hyperbolic functions as exact. Reduce $q=z^2$ by factors of four until $q\le1$. Sum the positive series of $\cosh\sqrt q$ and $\sinh\sqrt q/\sqrt q$ through power 12. Each remaining tail is smaller than the last retained term by the ratio bound. Recover $s,f=z\coth z$ by $s(2z)=s^2/(2-s^2)$ and $f(2z)=f(2-s^2)$.
* `support` chooses a trial dual price by sorting. It verifies the upper value at that price and a lower value using a budget-clipped primal allocation. `distortion3` covers a public singular-value bracket. `State::advance` is nonmutating and returns a receipt or an explicit refusal. The caller supplies the irreversible law and checks output widths. A zero capacity denotes a missing port.
* The interval path assumes ordinary IEEE binary64 arithmetic with gradual underflow and correctly rounded square roots. Bounds use outward neighbors for all certificate operations, including small positive products rounding to zero. Only witness proposals may be rounded freely. Nonfinite inputs and arithmetic failures are rejected. `Error::Unresolved` means increase information or improve the bound.
* `realize` accepts integer normalized edge weights and capacities in common units. Scale rational data to integers first. It tests $D-Q_x$ by exact symmetric elimination. A negative pivot or a zero pivot with an incident nonzero entry witnesses impossibility. Otherwise each Schur complement has nonpositive off-diagonals. Back-substitute a positive vector giving equality at each pivot with remaining neighbors and setting isolated pivots to one. This gives the $p$ of Theorem 3 including singular cases. `realize_row` includes the prescribed diagonal of one mouth. Both return rational shaft weights with checked 128-bit intermediate arithmetic. `Error::Arithmetic` and `Error::Triangle` are inconclusive. There is no general CP solver here.
* For $n$ mouths and $m$ known links, each dynamic sweep costs $O(m+n^2\log n)$ arithmetic and $O(m+n)$ storage including inputs. The exact partial constructor costs $O(n^3)$ checked arithmetic and $O(n^2)$ storage. Big-integer bit complexity is not included. No step enumerates the hidden geometry.

The deterministic suite uses a separate integer principal-minor oracle on 23,861 small systems, analytic checks of 1,024 collars, 512 independent feasible-allocation grid searches, and 384 eight-tick histories of four mouths and three unreduced hidden nodes. Each full system is solved by dense elimination, with an independent mass residual threshold $10^{-13}$. Every third history retains hidden inventory. Half include geometric stretch, and all eventually remove the contacts. These histories deliberately allow reconfiguration inside the unknown region to stress the inclusion proof. Only the gate example asserts the specified irreversible minimax diameter. The tests also include a deformation that flips a threshold, invalid data, overflow, and incompatible individual maxima.

## 8. Prior art and scope

The mathematical ingredients have direct precedents. The candidate contribution here is the link between passive continuum uncertainty, explicitly realizable normalized couplings and the information needed for irreversible chemical decisions. No priority is claimed for the component results.

* [Colbois, Girouard and Gittins](https://arxiv.org/pdf/1711.06458), §2, (3) and Lemma 2.1, give Steklov bracketing and product-cylinder formulas. [Arendt and ter Elst](https://arxiv.org/pdf/1005.0875), Theorem 3.3 and Proposition 3.7, give a rough-domain Dirichlet-to-Neumann operator and Markov semigroup. These motivate the energy and clipping hypotheses.
* [Dörfler and Bullo](https://arxiv.org/pdf/1102.2950), Theorem 3.7(2–3), establish entrywise properties of network reduction and the effects of internal shunts. A reciprocal network is an important finite case.
* [Doval and Smolin](https://arxiv.org/pdf/2109.03061v4), Theorem 3 and Proposition 3, give the same ungrounded feasible vector set and target-wise threshold pairing in information design. Substitute $p=d/\sum d$, $C=M/\sum d$ and reputation vector $y$. The normalized vector is $\operatorname{diag}(1/d)My$. For nonnegative objectives a row deficit can be filled on the diagonal.
* [Locatelli](https://www.ce.unipr.it/~locatell/ConvEnvSimplex-TechRep.pdf), §2 Observation 2, §3 and §5 Theorem 1, treats clique reduction and the explicit simplex star envelope. With $M\mathbf1=d$, $M/\sum d$ is the second moment of a random simplex vector of mean $p$. The star gain is $-\sum d$ times the convex envelope of $-x_i\sum_{j\ne i}w_j x_j$ at $p$.
* [Drew, Johnson and Loewy](https://doi.org/10.1080/03081089408818334) give the triangle-free comparison-matrix result, stated explicitly in [Laurent and Piovesan](https://ir.cwi.nl/pub/24065/24065A.pdf) Theorem 3.4, p. 2473. The latter also summarize the small-order CP theorem on p. 2463. [Liu and Yuan](https://arxiv.org/pdf/2612.01591), §3.1, study related graph thresholds for $A+\alpha L$.

The result allows unknown causal chemistry and shape outside the cuts to the extent that they respect symmetry, passivity, the load bounds and the known geometry at every tick. Advection, unrestricted cross-cut crystal growth, unbounded returning inventory and a priori identification of hidden topology require further information.
