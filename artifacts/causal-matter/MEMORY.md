# The information in a single deposit after isolation

Revision 1. In the moving model of [FRONT](FRONT.md), give every observer the entire connectivity history and the final passage geometry for free. Remove the obligation to report any event, any earlier concentration or any earlier dose. How many initial shape bits are necessary to predict a single subsequent increment?

## Result

Both n by n by n corner banks have all passages present. Let $z_i\in[0,1]$ have independent admissible binary names and set $x_i=(1+z_i)/8$. Each query reveals the next bit of one z. All the initial apertures therefore lie in $[9/16,5/8]$. The gate capacities are $13/16$ and $9/8$. The target is the wall deposit **during tick T only** at B, full interval width $\epsilon$, for any integer $T\ge4$. The retained liquid is not free information. Neither is the initial value of a now-closed aperture. No gate label is being inferred from a continuous measurement here.

Every side passage closes on the second update. Gate one closes then and gate two closes on the third. At this point the current open heights, gate masks and conductances agree across the entire product of inputs. Swept volumes, the deposits stored on the banks and the starting heights remain private. In particular the last gate closes at a known time with known loss surfaces. Both original and contact walls continue to deposit.

Define
$$
 L=\log_2(3/\epsilon)-2(T-3),\quad m=\min(n,L),\quad
 f(y)=\phi_{13/8}(y)/\ln 2,
$$
where the norm is defined in [SHAPE](SHAPE.md). For $L\to\infty$, let C be the shortest sound transcript at any input and Q the reads of one universal constructive algorithm. Uniformly over all actual heights, with no digit-balance restriction,
$$
 \boxed{ C,\ Q
 =2\sum_{y\in\{0,\ldots,n-1\}^3}[L+2\log_2 m-f(y)]_+
       +O(m^3).}
$$

For $n/L\to\infty$ this gives a **second term** with its coefficient
$$
 C,\ Q=A L^4+8A L^3\log_2 L+O(L^3),\qquad A=A(13/8)\simeq 0.00331135.
$$
For fixed n it becomes $2n^3 L+O_n(1)$. At the other extreme $2^{-L}\ge5/4$ permits zero reads. Two extra bits of required accuracy exactly offset one extra isolated tick in the normalized problem. The result controls information. It permits exact public arithmetic, including forming the known precursor contribution. There is no dependence on a large T in the spatial proof.

## Why the history is common

Run the following five-row comparisons. In order, use one repeated lattice row F, its two stores u and v, one repeated gate G, and B. Use the same unit starting concentrations, precursor release and wall update as in FRONT. For the upper solution U start the height at $9/16$ and use
$$
 2F-u,\quad3u-F-v,\quad(3+h)v-u,\quad4G-F-B,\quad4B-2G
$$
as the five left sides. For the lower solution D start at $5/8$ and replace the first row by $3F-u-G$ through tick two. At each row the right side is its previous concentration plus release. At the third solve of D use $3F-u$ at every site, one remaining gate row and $4B-G$. The upper solution through tick two has $F>G$, so dropping the feeder outflow gives a supersolution even at the feeders. In D, $F>G$ too, and imposing that extra outflow at non-feeders gives a subsolution. At tick three, grounding every feeder contact in the repeated lattice row of D is conservative. Lattice differences and the cross-link on the comparison fields vanish. The smaller concentration bound leaves larger possible openings and the larger concentrations leave smaller ones. Thus the comparisons propagate, up to each next certified decision. The table rounds lower bounds down and upper bounds up.

| Quantity | Lower | Upper |
|---|---:|---:|
| Tick one v | 0.4972 | 0.5200 |
| Through tick two v wall dose | 0.8508 | 0.9267 |
| First gate dose through tick one | 0.5954 | 0.6317 |
| Each gate dose through tick two | 0.9852 | 1.0967 |
| Surviving gate dose through tick three | 1.2101 | — |

So $h_2>0.04$ everywhere and $h_3=0$. The gate schedules follow. The [interval controls](src/network/memory.rs) verify these margins without rounding the forward comparisons inward.

## A single scalar on a fixed schedule

After tick three, $c_{B,t}=(c_{B,t-1}+p_t/8)/4$. Hence
$$
 Y_T=3c_{B,T}
 =3\cdot4^{-(T-3)}c_{B,3}
   +\frac{3}{32}\sum_{s=4}^T4^{-(T-s)}p_s.
$$
The second term is known. An interval of width $\epsilon$ is exactly equivalent to an interval for $c_{B,3}$ of width $2^{-L}$. The zero-query statement follows from $0\le c_{B,3}\le5/4$. This affine relation gives exact equality of the **optimal transcript problems** whenever the normalized tolerances agree, even before taking asymptotic limits.

### The key operator comparison

Let K be the inverse with both gates open, all heights zero and unit wall loss intact, and let $k_i=K_{B,v_i}$. For ordered input vectors $z\le z'$ there are constants $0<c<C'<\infty$, independent of n, T and the inputs, such that
$$
 c\sum_i k_i(z_i'-z_i)\le c_{B,3}(z)-c_{B,3}(z')
 \le C'\sum_i k_i(z_i'-z_i).
 \tag{1}
$$

For necessity, the first solve injects at least $(37/108)(z_i'-z_i)/16$ per v. All later feedback reinforces the sign. Propagate this amount through the first two inverses by diagonal stays of at least $1/4$ each. In the third solve all heights are zero. Gate one is absent, but the cross-link gives B a path to both feeders of uniformly positive weight. The ratio of the third B column to k at v is bounded below by a positive constant. To see this, eliminate u and v in each bank, as in SHAPE. Away from the origin the column solves the same homogeneous screened lattice equation in either gate configuration. The ratio on that entire bank is the ratio of its feeder values. These are bounded above by one and below by a fixed three-link walk.

The upper bound requires more care. A generic product of three K factors can carry extra powers of distance. Here the first two solves are strictly more screened on the v sites, with inverse J at either of those ticks satisfying
$$
 K-J=K D J,\qquad D_{v_i,v_i}\ge0.04 ,
$$
where D is the diagonal of excess height and vanishes elsewhere. Assign each row p to a v within four unit links. Each v receives at most six rows (its column of three rows and at most three core rows). For either inverse, prepend or append that fixed walk using the positive series of NETWORK. Thus $K_{ap}J_{pb}\le4^8 K_{a,v(p)}J_{v(p),b}$. Consequently
$$
 KJ\le (6\cdot4^8/0.04)(K-J)\le C_1 K
$$
entrywise. The third inverse with one gate removed is bounded above by K. The width recurrence (1) of FRONT, with no missing exterior, bounds the result by a constant times the third inverse followed by the second and the first, applied to the input differences. Apply the comparison twice. This proves (1). Estimates of a log prefactor based solely on the first kernel or on three identical kernels would generally give different answers.

## An exact finite result before taking limits

Call a certificate a choice of prefix depths and their observed bits, such that all compatible inputs admit the same interval answer. Let $D_*$ be the least worst-case number of reads of any adaptive deterministic algorithm. Then for every n, T and positive width,
$$
 \boxed{D_*=\text{shortest certificate at }z=0
       =\text{optimal fixed depth budget}.}
$$
The last strategy can choose its per-tip depths before any observation. Its reported **value interval** still depends on the answers. A finite optimum exists by (1). Searching all depth vectors until one works at zero is a construction with potentially prohibitive arithmetic cost.

To prove the assertion, translate a box of length differences w along a nonnegative base vector a, staying in the unit cube. Let $d_j=c_j(a)-c_j(a+w)$, put $e=w/16$ on v rows with zeros elsewhere, and let P project onto those rows. Write $\odot$ for componentwise multiplication. The common clock and absence of clipping at the first update give the exact relations
$$
 d_1=J_1(a)(e\odot c_1(a+w)),\qquad
 d_2=J_2(a)\left[d_1+(e+P d_1)\odot c_2(a+w)\right],\qquad
 d_3=K_3d_2.
$$
Here $K_3$ is the same inverse for all inputs. Each factor and term is nonnegative and weakly decreases with a, by comparison first at tick one and then at tick two. Hence the output spread at fixed depths is largest in the box starting at zero, smallest at the opposite corner. Take the transcript at the all-zero input of any adaptive strategy. Its depth vector therefore certifies **every** other translated box of the same size. This proves the equality. A common schedule by itself would not imply this property. The extra step is the diminishing response to a fixed change of initial height on this branch.

Individual paths can still save bits. At $n=1$, $T=4$ and $\epsilon=207/1048576$ the normalized threshold for $c_{B,3}$ is $69/262144$. An independent rational calculation and the Rust interval tests give the following spreads, rounded here.

| Depths | Near zero | Near one |
|---|---:|---:|
| 0,0 | 0.000429910 | 0.000429910 |
| 1,0 | 0.000381009 | 0.000379651 |
| 0,1 | 0.000266971 | 0.000262097 |
| 0,2 | 0.000183692 | 0.000180028 |

Read the first digit on bank two and stop when it is one. Otherwise read the next digit there. This takes one or two bits. Every one-bit certificate at zero fails. [The test](src/network/memory.rs) also checks all 49 cells formed by taking depths zero through two on both banks. See [the prior-art reduction](PRIOR_ART.md) for the distinction from a generic diminishing-returns result and from covering an entire vector.

## A uniform Green prefactor

For the corner banks, uniformly also near reflecting faces,
$$
 k_i\asymp\frac{2^{-f(y_i)}}{1+|y_i|}.
 \tag{2}
$$
The known infinite-lattice asymptotics are stronger in directional form, see [Michta and Slade, Theorem 1.3(i)](https://arxiv.org/pdf/2101.04717#page=5). Here is an elementary two-sided verification covering arbitrary varying directions. Use the tilted walk of SHAPE for target y, with drift v parallel to y. Let $h=|y|/|v|$. The six step probabilities have a uniform positive lower bound, and $h\asymp |y|$. The origin case is immediate.

At every integer length s within $\sqrt h$ of h having the right parity, there are at least $c h$ distinct admissible vectors of six step counts within $C\sqrt h$ of their expected values, for large h. By reflection take $y_j\ge0$. Choose the first two minus counts independently within $\sqrt h$ of their means. The third minus count follows from the required sum $(s-\sum_j y_j)/2$ and the three plus counts follow by adding the corresponding displacements. All deviations are $O(\sqrt h)$ and nonnegativity holds for large h. Stirling gives probability at least $c h^{-5/2}$ per count vector by the bounded quadratic entropy penalty. There are order $\sqrt h$ admissible lengths. The expected number of visits is therefore at least $c/h$.

For an upper bound, at any length s the maximum point probability is $O((1+s)^{-3/2})$. Condition on the three axis counts. With exponentially small exception all three are at least a fixed fraction of s by binomial concentration. Conditional signs along each axis are independent binomials with success parameters bounded away from zero and one, each with maximum point mass $O(s^{-1/2})$. Split a walk into independent halves. At least one half must deviate along the drift direction by at least $|v||s-h|/2$ to hit y in s steps. Bound this half by a bounded-step exponential tail and use the other half's maximum point probability. The resulting bound $C(1+s)^{-3/2}\exp(-c(s-h)^2/s)$ sums to $O(1/h)$ by splitting at $h/2,2h$. This proves the infinite version. In the image argument of SHAPE there are only a bounded number of images within a large constant times $1+|y|$, since $|y|<\sqrt3 n$. Each has coordinate magnitudes at least those of y. The remaining exponentially small tail is negligible even relative to the stated prefactor. This proves (2).

## Paying for the digits

Fix any transcript, with $d_i$ digits at each tip. Simultaneous endpoints are feasible and differ by $2^{-d_i}$. By (1), soundness implies $\sum_i k_i2^{-d_i}\le c^{-1}2^{-L}$. Conversely the stronger inequality with $(C')^{-1}$ suffices. AM–GM on indices with $m^3 2^L k_i>1$ gives the lower bound
$$
 \sum_i[\log_2(m^3 2^L k_i)]_+-O(m^3).
$$
There are $O(m^3)$ such indices by (2). Replace $\log_2(1+|y|)$ in that sum by $\log_2 m$. The cost changes by at most $O(m^3)$, since both supports are within $O(m)$, the positive part is 1-Lipschitz, and $\sum_{|y|\le C m}|\log_2((1+|y|)/m)|=O(m^3)$ by dyadic annuli. This is the lower half of the boxed result.

For an upper construction take
$$
 d_i=\left\lceil[X-f(y_i)]_+\right\rceil,\qquad X=L+2\log_2 m+b.
$$
Within the selected set, (2) bounds the error sum by $C 2^{-X}\sum_{|y|\le C m}(1+|y|)^{-1}\le C 2^{-X} m^2$. Outside, each unit-width f shell at radius j has $O((1+j)^2)$ lattice points by enclosing unit cubes in a norm annulus widened by a fixed amount. The tail costs $O((1+X)2^{-X})$. If nonempty, $n\gtrsim X$, so this too is $O(m^2 2^{-X})$. A sufficiently large fixed b works. One can instead begin at zero b, test the endpoint width, then raise b by one retaining every digit. With full public arithmetic no unknown constant is needed. To keep the arithmetic local, enclose the missing boundary by zero and the concentration ceiling at a radius large enough that the time-three walk tail bound in FRONT is less than a fixed fraction of $2^{-L}$. Equivalently expand until the two extreme local solves certify the requested width or make the exterior error smaller than that fraction, then raise b. The radius is $O(L)$, all potential charged sites are covered using a norm lower bound, and only $O(m^3)$ rows are required. For a fixed number of ticks dense exact elimination costs at most $O(m^9)$ arithmetic per pass. Unit precision changes in computing f can be absorbed into b. Exact arithmetic at comparisons is assumed.

When $n/L\to\infty$ the sum of ramps differs from its integral by $O(L^3)$, since the summand is uniformly Lipschitz and has support in a radius $O(L)$ ball. Scaling and SHAPE give $A(L+2\log_2 L)^4+O(L^3)$, which proves the second term. These are asymptotic information estimates. Large comparison constants need not predict the first few measured digits accurately.
