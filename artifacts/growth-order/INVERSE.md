# How a change of law can reveal a hidden population

Suppose we know how many spheres there are, but can measure them only in aggregate. Could a whole family of measurements be blind to how big the individual spheres are?

## A collision of summaries

Use reduced surface area $S=\sum r_i^2$ and reduced mass $M=\sum r_i^3$, omitting $4\pi$ and $4\pi\rho/3$ respectively. Write $p_j=\sum_i r_i^j$.

| Starting radii | Count | $p_1$ | $S$ | $M$ |
| --- | ---: | ---: | ---: | ---: |
| 1, 4, 5, 8 | 4 | 18 | 106 | 702 |
| 2, 2, 7, 7 | 4 | 18 | 106 | 702 |

Uniform coating of thickness $a$ produces the exact same **entire mass curve** for both,

$$M_A(a)=p_3+3p_2a+3p_1a^2+na^3=702+318a+54a^2+4a^3.$$

Even the first response to diffusion is identical. Start each experiment from the original seeds and let $b$ be the common increment in squared radius. Then

$$M_B(b)=\sum_i(r_i^2+b)^{3/2},\qquad M_B'(0)=\tfrac32p_1=27,\qquad M_B''(0)=\tfrac34p_{-1}.$$

The smaller radii now matter disproportionately. The two inverse sums are $63/40$ and $9/7$. Their ratio is $49/40$. **The initial curvature of the mass curve is 22.5% greater in the first population.** This is curvature with respect to $b$, not a 22.5% gap in area, total mass or growth rate.

For a fixed deposited dose $q$, measure the new reduced surface area $S_q$. Every squared radius has shifted equally, so $b=(S_q-S)/n$ and $M_B(b)=M+q$. This converts a known dose and one area reading to a point on the diffusion curve. For $q=702$ the two final areas are 188.01221629 and 188.26741313. The difference is only about 0.136% of the first.

## Recovering four radii from one extra reading

Knowing $p_1,p_2,p_3$ determines the first three coefficients of the monic polynomial of the four radii. Newton's identities give

$$e_1=p_1,\qquad e_2=(p_1^2-p_2)/2,\qquad e_3=(p_3-e_1p_2+e_2p_1)/3.$$

Every possible set of radii in the example is the multiset of roots of

$$x^4-18x^3+109x^2-252x+e_4=0.$$

Only the constant, the product of radii, is missing. The two examples give 160 and 196. This becomes a one-dimensional search. The derivative gives three turning points shared by every candidate. Evaluate the quartic there to bracket the feasible constant, find the four roots between successive turning points and outer endpoints, then match their predicted $M_B(b)$ to the observation. [recover.mjs](recover.mjs) implements this procedure. It receives no individual radii.

The next argument proves that a single positive diffusion probe separates *every* such pair. Since the prediction varies continuously and injectively on the feasible interval, bisection is justified.

## A finite identification result

**Statement.** For known $n\ge 3$ equal-density spheres of positive radii in this ideal independent-growth model, $p_1,p_2,p_3$ and $n-3$ exact values of $M_B(b)$ at distinct positive $b$ determine all initial radii up to permutation. Equivalently, use $n-3$ distinct positive cumulative doses and their resulting surface areas. They may be readings on the same diffusion trajectory. No generic-position assumption is required. This is a sufficiency claim.

**Proof.** Suppose two different populations of size $n$ give identical data. Define $H(t)$ to be the difference between their counts of radii greater than $t$. It starts and ends at zero. Ignoring intervals of zero, it has at most $n-1$ sign changes. It takes at least two unit jumps to reach the opposite sign and one each to leave and return to zero, with $2n$ jumps available counting multiplicity.

For each measured function $f$ we have

$$0=\sum_i f(r_i)-\sum_i f(s_i)=\int_0^\infty H(t)f'(t)\,dt.$$

Up to positive factors the derivatives are

$$1,\quad t,\quad t^2,\quad t\sqrt{t^2+b_1},\quad\ldots,\quad t\sqrt{t^2+b_{n-3}}.$$

We need one fact about these functions. A nonzero linear combination of the first $m$ has at most $m-1$ zeros on $t>0$ counting multiplicity. The first three are immediate. For the rest differentiate three times. Each extra function becomes

$$\frac{3b_j^2}{(t^2+b_j)^{5/2}}.$$

Writing $z=t^2$, any nontrivial sum of $k$ distinct shifted powers $(z+b_j)^\lambda$ with $\lambda<0$ has at most $k-1$ positive zeros. To see this, divide by the first power and differentiate. After factoring out the nonzero common factor $\lambda(z+b_1)^{-\lambda-1}$, the new sum has $k-1$ terms with exponent $\lambda-1$ and coefficients multiplied by $b_1-b_j$. Induction and Rolle's theorem give the bound, starting with a single term. Applying Rolle's theorem three more times in reverse establishes the stated fact. A combination with only polynomial terms is handled directly.

If $H$ changes sign $s$ times, take the first $s+1$ functions. Choose a nonzero coefficient vector making their combination vanish at one point of each sign transition, choosing a point inside a zero interval if necessary. There are only $s$ homogeneous conditions. The zero bound makes all those roots simple and leaves no other positive roots. Choose the overall sign to match $H$. The integral of their product is strictly positive, contradicting the zero integral for every combination. Thus $H=0$ almost everywhere and the multisets coincide. □

## Why exact recovery can still fail in practice

On the second population, rounding just the final area to 188.267 splits the true pair at radius 2 into approximately 1.9522 and 2.0487. Rounding to 188.27 puts the reading outside the feasible interval when the other measurements are held exact. At whole units the two area readings coincide. A practical inverse would need uncertainty intervals and redundant observations. The implementation tests exact synthetic recovery for four grains only. It does not reconstruct a formation sequence or a spatial arrangement.

The argument concerns the information required for a particular future measurement. A simulator storing only count, total radius, area and mass can predict every aggregate coating step exactly. Those same four numbers cannot predict even the next diffusion step exactly.

Related work includes [recovery from power sums](https://www.tandfonline.com/doi/full/10.1080/10586458.2022.2061650) and [particle sizing from dissolution measurements](https://www.jstage.jst.go.jp/article/cpb1958/26/5/26_5_1598/_article/-char/ja). No claim of priority or of laboratory validity is made.
