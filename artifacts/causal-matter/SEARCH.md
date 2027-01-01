# Why the best live search still misses

Revision 1. Use the model, prior, zero-error decisions and costs in [BRANCHING](BRANCHING.md). A row means a whole passage. All controls here use $m p_k(0)\to\lambda\in(0,\infty)$, with $S,S^\pm$ and a defined there. All limits take $k\to\infty$, with public $0\le y\le1$. Reference loading changes of order $1/k$ are allowed. The result concerns the best budgeted success probability over all readers, including interleaving and early abandonment. An exact optimal tree at finite k is not required.

## 1. The laws

**Without shared uncertainty.** If $q/m\to c$ with $0<c<\infty$, then
$$
 \begin{array}{ll}
 C_q\to e^{-\lambda} & c<1,\\
 C_q\to0 & c>1,\\
 A_q\to e^{-\lambda c/2} & c<2,\\
 A_q\to0 & c>2.
 \end{array}
$$
The two transitions have different widths. [PAIR](PAIR.md) gives the hindsight transition for the specified loadings. For live observation at $q=\lfloor2m+z\sqrt{2m}\rfloor$,
$$
 A_q\to e^{-\lambda}\Phi(-z).
$$
For example, between m and $2m$ there is an interval of budgets where the ratio $C_q/A_q$ tends to zero even with no shared supply variable.

**With shared uncertainty.** Take $k=2^D\to\infty$, $q=\lfloor m(D+c)\rfloor$ for any fixed real c. Let h and g be the [one-sided digital prices](RESONANCE.md) in units of $1/k$. Define
$$
 t(s)=\gamma g(c-2s),\quad
 H_c=\lambda\int_0^1\exp[-a t(s)]\,ds,\qquad \gamma=3/32 .
$$
Then
$$
 \boxed{\begin{aligned}
 C_q&\to\exp[-\lambda e^{-a\gamma h(c)}]
          -\exp[-\lambda e^{a\gamma h(c-1)}],\\
 A_q&\to\exp[-H_c]-\exp[-\lambda e^{a t(1)}].
 \end{aligned}}
$$
Both probabilities tend to one if the offset diverges to minus infinity, and zero if it diverges to plus infinity, by monotonicity and the two limits. The finite-shift formulation fixes the binary phase. At integer c put $r=a\gamma 2^{-c}$, giving
$$
 H_c/\lambda=\frac{e^{-r/2}-e^{-r}}{r}+
              \frac{e^{-r}-e^{-2r}}{2r}.
$$
At $\lambda=1,c=0$, $2.65733<a<2.65739$ and $h(0)=0.21262302586768\ldots$ give approximately 0.05838 for hindsight and 0.27480 for live, a ratio near 0.21243. Looking for stronger passages consumes reads needed to pin down the common liquid supply. This is the source of the moving threshold t.

**Fixed allocations, either setting.** If $q/(2mk\log_2 k)\to\beta$ then
$$
 F_q\to
 \begin{cases}
 e^{-\lambda\beta}&0\le\beta<1,\\
 0 &\beta>1.
 \end{cases}
$$
At $\beta=1$ the leading ratio alone is insufficient. For $q/(2mk)-\log_2 k\to-\infty$ the limit there is $e^{-\lambda}$, and for divergence to plus infinity it is zero. We leave the bounded-offset fixed window open. For vanishing refusals the leading scale differs from live observation by a factor growing like $2k$ with shared uncertainty, or $k\log_2 k$ without it.

## 2. Prices and necessary evidence

A typical mean $\bar Z$ differs from $1/2$ by $o_P(1/k)$ since $m/k^2\to\infty$. This does not allow a reader to assume the same of every completion. If $d_j$ supply digits have been read on coordinate j, the two extreme means on the leaf are separated by $m^{-1}\sum_j2^{-d_j}$. Given the reader's **actual** terminal transcript, the residuals are independent uniforms in their intervals. The conditional mean of the true mean is their midpoint. A bounded-sum inequality applied conditionally there, and ordinarily to the true prior mean, shows that this midpoint differs from $1/2$ by $o_P(1/k)$, uniformly over trees. Thus after r local (X or Y) reads the scaled upward shift of the high Z endpoint is at least
$$
 \gamma g(c-r/m)-o_P(1),\qquad
 g(x)=2^{-\lfloor x\rfloor}(1-\{x\}/2)/2.
$$
The magnitude of the downward shift obeys the same lower bound. This follows by equalizing integer depths at cost at most $q-r$. Floors can only reduce the available budget. Equalized depths attain the bound up to $o_P(1)$ for bounded offsets. The hindsight optimum instead uses $h(x)$ [proved separately](RESONANCE.md). Both comparisons hold uniformly on compact offsets. There is no Z term if $\delta=0$.

A positive certificate remains positive at the high Z endpoint. Simultaneously set an unread X to one in each row with fewer than k local reads. Those rows all die. Keep the actual local inputs in every other row. By the necessary side of (1), some row with at least k reads must have $S^+$ larger than the high supply shift. This reasoning does not require all completions to share a winning row.

A negative certificate remains negative at the low Z endpoint with the actual local inputs. All $S^-$ must therefore be at most the low shift. In addition **each row must have at least one queried one among its 2k eligible digits, the first two of every X**. Otherwise set X at their low endpoints in that row. They are all at most $1/4$ and the minimum possible survival threshold exceeds or equals $9/32$ by the maximum principle. Thus a negative proof costs at least m local reads in hindsight. A live negative decision costs at least $2m-o_P(m)$ local reads, since the fresh local bits in temporal order are fair. Pad by virtual fresh bits if the tree stops. The probability of m successes in the first $(2-\epsilon)m$ fair tosses vanishes.

## 3. Hindsight and an attainable live policy

A reader who knows the sample can certify a positive outcome by resolving one winning row to $d=\lceil4\log_2 k\rceil$ digits per X and Y, costing $o(m)$, then allocating the remaining budget to shrink the **upper** supply endpoint. A negative outcome can be certified by paying one first high X bit per row wherever available. The exceptional rows with all X below $1/2$ cost at most $2kd$ each for local fallback, with total expected cost $O(m2^{-k}k\log k)=o(\sqrt m)$. Use remaining reads to shrink the **lower** supply endpoint. Each local score loses at most $(1+s)2^{-d}$ to rounding, where $s=3/32$ here denotes the row-sum bound. The uncertainty from the terminal doses is already included in $S^\pm$.

Equation (2) of BRANCHING gives, by independent row products,
$$
 \Pr(\max_r k S_r^\pm\le b)\to \exp[-\lambda e^{-ab}]
$$
for every bounded b. Thus the two sufficient tests and the two necessary tests just given agree in the limit, by letting a small fixed threshold slack shrink to zero. The two signs of success are disjoint, giving the difference in the formula for $C_q$. With no Z, a positive proof costs $o(m)$ off a vanishing band and a negative proof needs at least m and at most $m+o_P(m)$ there. This proves the off-center hindsight laws.

**Live policy.** Scan rows in a fixed order. On each row query first X digits until the first one kills the row. If none appears, resolve local X,Y to depth d. The truncated geometric screen costs $2(1-2^{-k})$ reads on average, with bounded variance. Uniformly through the fraction s of rows the local work is $2ms+o_P(m)$ by the maximal inequality for centered sums and the fallback bound above.

At each candidate use the lower score calculated from the actual prefixes. With r reads spent locally, try to certify open if the scaled lower score exceeds the current balanced supply price $\gamma g(c-r/m)$ by a small slack. Use the actual remaining integer budget for this calculation. On choosing to try, spend the remaining digits evenly on Z and accept only if the observed upper endpoint permits it. Refuse if this check fails. If no attempt was triggered through all rows, use the balanced Z allocation for the negative test. With no Z, stop on a certified survivor. If out of budget, refuse.

Use the exact balanced price and scaled slack $\gamma/k$. Since $m/k^4\to\infty$, the probability of triggering and failing the final supply comparison tends to zero. The local sufficient tests with $S^-$ and the necessary tests with $S^+$ squeeze trigger probabilities at any deterministic threshold. The random scan clock differs uniformly by $o_P(1)$ in units of m. Compare to deterministic thresholds $t(j/m)\pm\epsilon$ for row j. The probability of no trigger converges by the independent product and (2) to $\exp(-H_c)$. The negative test succeeds with limiting probability $\exp[-\lambda e^{a t(1)}]$, using that a configuration safely below this negative threshold cannot trigger the positive attempt. This proves achievability.

With no Z and $c<2$, the available budget permits scanning a fraction $c/2+o_P(1)$ of the rows on the no-success trajectory. Compare with the first $(c/2\pm\epsilon)m$ rows in the full hypothetical scan. The no-hit probability tends to $\exp(-\lambda c/2)$. For $c>2$ the whole scan fits with high probability.

## 4. Why no live strategy beats the moving threshold

A reader might distribute short probes across many rows, then select a promising few, interleave Z, or exploit partial Y information. A bound on the **expected number** of hits alone would not give the required exponential probability of missing. We control the conditional hit probabilities paid over the course of the search.

**Proof-only revelations.** Introduce an enlarged record for analysis. When a row reaches $L=\lfloor\log_2 k\rfloor$ local probes, first receive that last ordinary digit, then privately reveal the row's precise nominal $kS^+$. The reader never sees this extra information. Call such rows revealed. A row required by the positive certificate necessarily passes this earlier test point. Before revelation the conditional law of its local variables is still the product law restricted to its own prefixes. Other rows and supply variables do not bias this law. Digits on previously revealed rows might now be biased. The earlier midpoint and fair-bit estimates refer exclusively to the ordinary record.

Fix one deterministic band of scores, with row probability $p=O(1/m)$, and ignore empty bands. Keep its conditional probability $\pi_i$ on each unrevealed row. Freeze that number just after the Lth bit and **before** seeing the extra score. At this extra step the conditional probability of a band hit is exactly the frozen number. Set $R_b$ equal to the sum of frozen numbers so far. This is a running sum of conditional probabilities, not a count of hits.

* The sum of frozen and unfrozen numbers is a martingale starting at mp. The only updates are fair remaining bits of unrevealed rows. Each value before freezing is at most $2^L p$ since each chosen conditional bit can at most double it. The maximal deviation over $q=O(m\log k)$ steps is $o_P(mp)$ by the bounded-increment maximal inequality, since $k^2\log k=o(m)$. Private revelations themselves produce no change.
* Over unrevealed rows keep $\sum(1-\pi_i/p)_+$. It starts at zero. On a fresh local query at least one of the two equally likely children has posterior at least its parent, so expected increase is at most $1/2$. Removing a row cannot increase this deficit. Each change is bounded in magnitude by one when deletion is counted with the bit. The same inequality applied after subtracting conditional drift bounds the deficit by $r/2+o_P(m)$ uniformly through r local reads. Z queries and queries of already revealed rows leave it unchanged.
* At most $r/L$ rows have been revealed. Subtracting the resulting lower bound on unfrozen mass from the martingale gives, simultaneously over the search,
$$
 R_b\le mp\min\{1,r/(2m)+r/(mL)\}+o_P(mp).
$$
   For $r>2m$ use just the total mass bound. These estimates are uniform in the choice of ordinary policy. A fixed finite collection of bands can be bounded simultaneously.

**Deadlines.** At a positive ordinary stopping leaf let $s=\min(r/(2m),1)$. Except on an event of probability tending to zero, some revealed score must exceed $t(s)-\epsilon$ by section 2. Partition $[0,1]$ by $0=s_0<\cdots<s_J=1$. For each band
$$
 (t(s_j)-\epsilon,t(s_{j+1})-\epsilon]
$$
count its hit only if revealed by $2ms_{j+1}$ local reads. Count the upper tail above $t(1)-\epsilon$ at any time. This is a relaxation of the positive decision, since the threshold is increasing and a needed row was revealed no later than the decision.

At each private reveal count the union of currently eligible bands. Its conditional probability $\rho_j$ is known before that reveal. They are disjoint at that step. The band bounds with (2) give the following upper bound in probability on the sum of those conditional probabilities, by telescoping.
$$
 \sum_{j=0}^{J-1}(s_{j+1}-s_j)\lambda
       \exp[-a(t(s_j)-\epsilon)]+o_P(1).
$$
Each payment individually is $O(k/m)$ since even the full eligible union is contained in the first rare upper tail.

**No-hit inequality.** Stop counting before a payment would exceed a deterministic cap B on the running total. Choose B just above the deterministic sum. The cap binds with probability $o(1)$. For actual counted-hit indicators $I_j$,
$$
 \prod_j \frac{1-I_j}{1-\rho_j}
$$
has mean one by successive conditioning, with skipped terms set to one. This variable vanishes on a hit, and otherwise is at most $\exp[B/(1-\sup\rho_j)]$ using the deterministic individual bound. Thus the probability of no hit is at least $\exp[-B/(1-\sup\rho_j)]$ in the capped search. Subtract the probability of ever reaching the cap. Let k grow, then shrink cap slack, partition mesh and $\epsilon$. The positive-success probability is at most $1-\exp(-H_c)$ in the limit. Combined with the necessary negative event in section 2 this proves the live lower bound.

With no supply use just the band $kS^+>0$ and deadline q. For $c<2$ the hazard bound is $\lambda c/2+o_P(1)$ and negative success vanishes. No stronger result about arbitrary static path testing is needed.

## 5. The live transition at two reads per row

Take no shared uncertainty and condition on E, all nominal rows failing. Its probability tends to $e^{-\lambda}$. By (1) and (2), off a negligible event, a positive certificate is impossible there. A negative one requires at least one queried one among the 2k eligible X digits in each row.

Under E the fresh eligible bits need not be fair. Given the ordinary prefix history, let $\pi_i$ be the posterior under the original law that row i succeeds. At an eligible query on i, conditioning on E can raise the chance of one by at most $\pi_i/[2(1-\pi_i)]$, capped at one. Histories with $\pi_i=1$ have zero conditional probability. Couple the conditioned replies to fresh iid fair bits by common uniforms, filling noneligible positions with extra fair comparison bits. To bound the expected number of extra ones, weight back by $\Pr(E\mid\text{history})\le1-\pi_i$. Summing the resulting posteriors against the predictable probe indicators gives
$$
 \mathbb E_E[\text{extra ones}]
 \le \frac{\sum_i\mathbb E[{\bf1}_{\{\text{row i succeeds nominally}\}}N_i]}
            {2\Pr(E)}
 \le\frac{2km p_k(0)}{2\Pr(E)}=O(k)
$$
where $N_i\le2k$ counts eligible queries. Thus the excess is $o_P(\sqrt m)$. At $q=\lfloor2m+z\sqrt{2m}\rfloor$ the binomial tail bounds conditional negative success above by $\Phi(z)+o(1)$.

For the scan, replace just nominally successful rows with independent failing rows to obtain the conditional law. Only $O_P(1)$ rows change. Each geometric screen costs at most k. In the unconditioned scan the sum has mean $2m+o(\sqrt m)$ and variance asymptotic to $2m$. The central limit theorem applies since $k=o(\sqrt m)$. Exceptional cost is $o_P(\sqrt m)$ also under E. Thus full scanning on E succeeds with limiting probability $\Phi(z)$. Off E, a positive is found with high probability by scanning to any fraction $1-\epsilon$ and then sending $\epsilon$ to zero. This proves the stated transition.

## 6. Fixed allocations

For the lower bound give the exact supply for free. With high probability $|\bar Z-1/2|\le k^{-2}$. Absorb that uncertainty by using deterministic thresholds $T^\pm=T\pm(e+\gamma/k^2)$, with total product probabilities $p^\pm\sim p_k(0)$ by (1). On row i let $D_i$ be its fixed local cost, and take the larger W of its X and Y sums of prefix widths. By arithmetic and geometric means $W\ge k2^{-D_i/(2k)}$.

Within this row vary only the family giving W, holding the other family at its true values. If the low endpoints satisfy all comparisons with $T^-$, some completion has a live path. If the high endpoints fail to clear $T^+$, that row can be killed. For a positive certificate at least one row must resist this simultaneous adverse choice. The following uniform bounds apply for some constants $b,B>0$:

* The sufficient favorable corner comparison passes with probability at least $p^-\exp(bW)$.
* The necessary adverse corner comparison passes with probability at most $p^+\min\{1,B/(1+W)\}$, using the necessary nominal comparison.

To see this, integrate X first and tilt Y by the normalized product of the corresponding thresholds. If varying Y, the logarithmic derivative in each coordinate has magnitude uniformly bounded below thanks to the diagonal of $A_0$. Moving to the endpoints changes the product by factors bounded by $\exp(\pm b_0\sum w_j R_j)$ in the desired direction, where $R_j$ is the relevant distance divided by width. If varying X instead, the conditional probabilities are thresholds rounded up or down to the X mesh, with normalized rounding distances $R_j$. For almost every Y there are no ties. The same exponential comparison follows by the positive floor and upper bound on the thresholds, including when rounding down to zero.

In both cases $\Pr(R_j<z)\le B_0z$ under the tilt. For Y this follows from a bounded one-coordinate conditional density, since the absolute log derivative is bounded above by the column sum divided by a positive floor. For X, conditional on other Y values, the unrounded threshold varies affinely with $Y_j$ at speed at least $1/32$. Its density is uniformly bounded, and the union of the relevant slivers in the unit interval has length at most z. These bounds imply a uniform positive mean for each residue. Jensen gives the favorable lower bound. For the adverse upper bound use convexity with weights $w_j/W$ to majorize by the average of $\exp(-b_0 W R_j)$, then integrate the small-residue bound. No independence among the residues is assumed.

The two deterministic comparison tests across rows use independent row inputs even conditional on typical Z. This independence is asserted only for these comparisons. The physical outcomes share the terminals. The sum of favorable probabilities is at least $m p^-\exp(b k2^{-q/(2mk)})$ by convexity across rows. When $q/(2mk)-\log_2 k\to-\infty$ it diverges, so a negative certificate becomes improbable. If $\beta<1$, rows with cost below $(1-\epsilon)2k\log_2 k$ each resist with probability $o(1/m)$ uniformly. At most fraction $\beta/(1-\epsilon)+o(1)$ are more expensive, each with probability at most $p^+$. The independent product lower bound on no resistant row, then $\epsilon\downarrow0$, gives $e^{-\lambda\beta}$. For $\beta=1$ with diverging deficit use $p^+$ for all rows.

At $\beta=0$ the trivial upper bound of one suffices. For $\beta>0$ read a fraction approaching $\min(\beta,1)$ from below to depth $\log_2 k+\omega(1)$ per X,Y, with the extra depth growing slowly enough for the budget. Spend the same depth per Z if needed. This finds all robust winners in the chosen fraction, with expected missed boundary cases $o(1)$ by (2). For a diverging surplus per coordinate read every row to this depth, so both signs are certified with high probability. This completes the claimed fixed regimes.
