# Which parts of the ray-count theorem have appeared before?

Literature check on 13 December 2026. The starting point was the [Lean project](../../lean/growth-order/README.md) at `437074d`. The [sharper quartic result](QUARTIC.md) arose during this check.

**The best candidate for an original result is a specific sampling law.** For a pair of adjacent, oppositely labeled bands translated under a power growth law, how many ray positions must be chosen in advance to guarantee a specified contrast, wherever the pair lands? I found the exact response function and its decay in earlier work. I did not locate an earlier result giving the same three regimes for that design problem, or the matching exponential base $1+c^{-2/3}$ at the quartic clock. This is a provisional literature finding. It does not establish priority.

## What is already known

| Part of the argument | Closest source found | Consequence for the claim |
|---|---|---|
| Single spherical shell | [Arbutina and Opsenica, eq. 6 and following text](https://arxiv.org/pdf/1201.0855#page=1) | The same square-root difference and its peak appear in a profile of a supernova remnant. The geometrical response is established. |
| Piecewise constant radial layers | [Deutsch, Notea and Pal, 1989](https://doi.org/10.1364/AO.28.003183) | Reconstruction by peeling radial shells predates this study. |
| Minimum points to hit intervals | [Gyárfás, Theorem 2.1, p. 6](https://citeseerx.ist.psu.edu/document?doi=4f2ed6734dc86f75cd6839187c88e5392128ff6b&repid=rep1&type=pdf#page=6) | The greedy earliest-right-endpoint rule for a finite family is classical. Our continuous version handles closed endpoint limits. |
| A preliminary measurement changes where to look | [Lan, Banerjee and Michailidis, 2009](https://doi.org/10.1214/08-AOS602) and [Barkan et al., 2013](https://openaccess.thecvf.com/content_cvpr_2013/papers/Barkan_Adaptive_Compressed_Tomography_2013_CVPR_paper.pdf#page=4) | Two-stage localization and adaptive selection of line projections both have precedents. The value of knowing the rim is an instance of adaptive design. |
| Geometric spacing for unknown scale | [Morello et al., Appendix A3](https://academic.oup.com/mnras/article/497/4/4654/5881986) and [Masson, Rim and Lee, p. 4](https://www.vldb.org/pvldb/vol12/p2195-masson.pdf#page=4) | Template widths for detecting pulses and logarithmic bins for relative accuracy already use this idea. The objectives differ. |
| Two opposite equal halves | [Ayache and Linde, 2009, eq. 5.10 and Lemma 5.3, pp. 2708–2709](https://doi.org/10.1214/EJP.v14-727) | Direct mathematical match to the response and the two-sided decay estimate, after the substitutions below. |
| Cancellation by multiple switches | [Uhrig, eq. 1](https://arxiv.org/pdf/0803.1427#page=1) | Taking $n=k-1$ gives exactly the sine-squared division points in [Resolution](RESOLUTION.md). These locations have a history in quantum control. |
| Linear combinations chosen to separate signs | [Eftekhari et al.](https://doi.org/10.1016/j.acha.2019.08.004) | Chebyshev systems and certificates are standard in super-resolution. Their source objects are positive point measures. Ours are differences of binary functions. |

### The closest match is in probability

A Haar wavelet has two equally wide pieces of opposite sign. Integrating it against the Abel kernel produces the optical difference between our two bands. In the notation of [Ayache and Linde](https://projecteuclid.org/journals/electronic-journal-of-probability/volume-14/issue-none/Series-Representations-of-Fractional-Gaussian-Processes-by-Trigonometric-and-Haar/10.1214/EJP.v14-727.pdf#page=17), set $\gamma=1/2$, $m=2^{-j}$ and $d=t-k2^{-j}$. After taking the absolute value, their $A_{\gamma,j,k}$ is exactly

$$D_m(d)=\left|\sqrt{d_+}-2\sqrt{(d-m/2)_+}+\sqrt{(d-m)_+}\right|.$$

Their lemma directly gives upper and lower bounds proportional to $m^2d^{-3/2}$ once $d\ge2m$. Homogeneity $D_m(d)=\sqrt m\,D_1(d/m)$ transfers the dyadic calculation to other widths. The deterministic lemma allows $\gamma=1/2$ even though the Gaussian process elsewhere in the paper has an additional restriction. The lower estimate at a distance does not hold through the internal zero at $d=2m/3$.

This match is strong enough to shorten the derivation. At a common scaled threshold the furthest detectable distance has order $m^{4/3}$. In scaled squared depth $x$, one dose unit has width $m=(x^{1/a}+1)^a-x\asymp x^{1-1/a}$ for $x\ge1$. Thus the useful distance has order $x^r$ where $r=4(a-1)/(3a)$. A covering argument has to rule out all better grids and supply one that avoids cancellation. Once done, iterating $x\mapsto x+C x^r$ gives the three familiar growth rates of a scalar recurrence. The location of the crossover at $a=4$ is a short consequence of combining these ingredients. A similar argument elsewhere under different terminology could easily escape a keyword search.

The additional statement in [Quartic.lean](../../lean/growth-order/GrowthOrder/Quartic.lean) fixes the leading constant. Put $T=\delta^{-4}$ and $0<c\le1/64$. The minimum number of rays is

$$N(T,c)=\frac{\log T}{\log(1+c^{-2/3})}+O(1).$$

The additive error is bounded by explicit finite inequalities. The constant in the far-field expansion itself follows by elementary differentiation. The extra work is proving that both the worst possible placement obstruction and a realizable design keep the same constant.

### Why the single-layer algorithm has a weaker priority claim

Let $m\in[a,b]$ denote width in squared radius. Here $a$ is a width bound. Write $Y$ for the outer squared radius, $P$ for the squared offset and $c$ for the fraction of that layer's own peak. The exact visibility condition is $c^2m\le Y-P\le Fm$ with $F=((1+c^2)/(2c))^2$.

With known $Y$ and $d=Y-P$, this ray covers widths in $[d/F,d/c^2]$. Every such interval has the same length $\log(F/c^2)$ on a logarithmic axis. This explains the geometric ratio without introducing a new quantization algorithm. At $c=1$ this interval collapses to a point.

Suppose instead $L\le Y\le L+D$ after the pilot. Write $q=L-P$ and $z=c^2m-(Y-L)$. The allowable $q$ form $[z,z+(F-c^2)m]$. At a fixed $z$ only the shortest interval needs to be hit, and the smallest feasible width is $\max(a,z/c^2)$. Consequently the problem reduces to hitting

$$[z,z+\max((F-c^2)a,(F/c^2-1)z)],\qquad c^2a-D\le z\le c^2b.$$

This is a one-sided tolerance with a constant floor and a relative term. Greedy coverage gives the exact addition-then-multiplication rule in [Optimal.lean](../../lean/growth-order/GrowthOrder/Optimal.lean). I found no earlier formula specifically for this joint shell-width and rim-error budget. The reduction makes the broader algorithmic priority claim weak. The 67-versus-3 result is a worked example under specified bounds.

## Nearby problems that use different information

- [Pohlmann, Werner and Munk, 2023](https://arxiv.org/pdf/2112.05648#page=1) is the closest detection analogue I found. It studies localized alternatives, including wavelets, under a linear inverse map in Gaussian white noise. Its limiting resource is noise level and testing risk. Here the resource is the number of preselected point evaluations of the transformed function, with a deterministic guarantee for every translation.
- [Proksch, Werner and Munk, 2018](https://arxiv.org/abs/1611.04537) scan a multiscale dictionary while controlling family-wise error. [Boysen and Munk, Remark 3](https://doi.org/10.1214/08-EJS204) discuss statistical jump-location rates for Abel-type kernels. A fixed set of samples that must catch every translated doublet is a different question.
- [Zhang and Schaeffer](https://arxiv.org/abs/1806.09451) give stability and error estimates for Abel inversion with bounded variation. [Bayev and Yagola](https://doi.org/10.1515/jiip.2007.031) address optimal recovery of a linear functional on an integral equation's solution. [Optimal quadrature for a fractional integral](https://www.mdpi.com/1999-4893/19/9/745) chooses where to evaluate an integrand. Our sites are evaluations **of the integrated response**.

## What would displace the claim

For the two-band theorem, an earlier paper would qualify even if it mentioned no stones. Look for a result on point sampling of translated, dilated, half-integrated Haar functions. The width is $(u+1)^a-u^a$, translation is $u^a$, the half-chord threshold is fixed in rescaled units, and the design must work simultaneously over all feasible $u$. A general sampling theorem that specializes to these guarantees with its existing hypotheses would also qualify. The sharp base requires more than bounds up to unspecified constants on the number of samples.

The [full binary-history theorem](TRANSITION.md) is a distinct claim. After this search, the Lean proof established the $a=2k$ transition for arbitrary interfering signed layers arising from two binary histories with at most $k$ changes each. The two-band literature check does not establish the full theorem's priority, the novelty of the coupled growth model, or the geological validity of a growth clock. In particular the original threshold shrinks as $c\delta^{a/2}$ in unscaled units. Holding the fraction of each pair's own peak fixed instead [removes the transition](QUARTIC.md#a-control-that-changes-the-answer).

## Search record

I searched by the mathematics as well as by the application. Search terms included Abel inversion with optimal ray or chord placement, radial shell thickness and limb brightening, occultation grids, geometric pulse templates, Riemann–Liouville integrals of Haar functions, minimax detection of localized signals, graded meshes, adaptive change-point design, interval hitting and quantitative Chebyshev certificates. I used public web and preprint search, then compared equations, theorem statements or abstracts in the closest sources. A few publisher pages could only be checked through the abstract or an accessible manuscript.

[The search script](literature.py) reproduces the structured part using OpenAlex. [The ID list](literature-ids.tsv) records the returned works for this run. The queries and citation seeds are each numbered from one in script order. Each ID resolves by appending it to `https://openalex.org/`.

| Search | Returned per query in order | Distinct OpenAlex IDs |
|---|---|---:|
| 13 title/abstract searches, up to 50 each | 50, 0, 37, 3, 13, 50, 12, 14, 1, 50, 1, 5, 1 | 237 |
| Forward citations of six papers, up to 100 each | 10, 13, 39, 31, 36, 12 | 139 |

The union contained 376 distinct index records. This counts title screening and includes irrelevant hits and versions of the same work. Only selected sources received a detailed comparison. The indexed citation lists are incomplete. Counts can change with indexing.

~~~sh
python3 literature.py > /tmp/growth-order-keywords.tsv
python3 literature.py --citing > /tmp/growth-order-citations.tsv
~~~

Coverage depends on terminology, public indexing, the cutoff date and access. Unindexed work and unpublished results could change the assessment. No external review, novelty certification or patent clearance was sought. The most defensible wording is **“We derive matching finite bounds for this sampling problem. We have not found this result in the literature we checked.”**
