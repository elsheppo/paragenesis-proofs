# How few stages suffice?

Start from one ordinary update F and put h=F−I. The [third test](STRIDE.md) already bounds the error through every omitted level of the original discrete map. It can check any proposed endpoint. Its cost is a reason to take as few proposal stages as possible without triggering repeated failures. This section gives a bound and a converse for **one polynomial family**, then separates this fixed-operator calculation from the nonlinear decision.

## Which interval matters?

Hold the mineral fixed for this calculation only. On the augmented graph of cells and finite baths, transport is self-adjoint in the volume inner product. Each equal-and-opposite exchange contributes a nonpositive multiple of a squared difference. Each of the six cell faces has rate at most n², including the external film since \(8n^2/(n+4)\le n^2\) for n≥4. Each bath has rate at most 40. Thus all eigenvalues of the one-step transport increment are in \([-12n^2\delta,0]\subset[-1.2,0]\) by the row circles, using the original step δ. This is an enclosing interval. A particular rock need not attain its ends.

With k≥2 ordinary steps and s≥2 stages, let T be the Chebyshev polynomial of the first kind of degree s. Choose w≥1 and evaluate all unmarked derivatives at w. The stability polynomial, matching the first two nonconstant coefficients of \((1+z)^k\), is

\[
 P(z)=1+b[T(w+dz)-T(w)],\qquad
 d=(k-1)T'/T'',\quad b=\frac{k}{k-1}\frac{T''}{T'^2}.
\]

These coefficients are for the original discrete steps. The [recurrence](examples/active/economy.rs) has P₀=1, P₁=1+z. For j≥2 the same formula at degree j uses the final d and \(b_j=(1+dT_j''/T_j')/(dT_j')\). Substitution in the three-term identity for T proves the formula, including the first two coefficients k and k(k−1)/2 at j=s. For k=1 take exactly F. The stage construction and stability design have extensive [precedent](PRIOR_ART.md).

## Sufficient degree at every finite k

Set \(w=1+0.06/s^2\) and

\[
 \boxed{s=\left\lceil\sqrt{1+1.8144(k-1)}\right\rceil.}
\]

**Claim.** On the fixed transport operator every stage is nonexpansive as a function of its common initial data in the volume norm.

Write \(a_i=1/(1-\cos(i\pi/s))\) for i=1,…,s−1, the reciprocals of the distances to the roots of T′. From its log derivative at 1,

\[
 A=\sum a_i=(s^2-1)/3,\qquad
 \sum a_i^2=A^2-T'''(1)/T'(1)=A(2s^2+7)/15 .
\]

The Chebyshev differential equation at 1 and its derivatives give \(T'(1)=s^2,\ T''(1)=s^2 A,\ T'''(1)=s^2 A(s^2-4)/5\). Jensen's inequality for \(x\mapsto1/(1+(w-1)x)\) with weights \(a_i/A\) gives

\[
 F_*=\frac{wT''}{T'}=w\sum_i\frac{a_i}{1+(w-1)a_i}
 \ge \frac{w A}{1+0.06(2+7/s^2)/15}\ge A/1.008 .
\]

In particular \(2w/d=2F_* /(k-1)\ge1.2\). Hence \(|w+dz|\le w\) and \(|T_j(w+dz)|\le T_j(w)\) on the whole required interval.

To bound the coefficients, let r be the reciprocal distances from w to the j roots of \(T_j\). Then

\[
 R_j=\frac{T_j T_j''}{(T_j')^2}=1-\frac{\sum r_i^2}{(\sum r_i)^2}<0.403 .
\]

Indeed \(\sum r_i\le j^2\) and the nearest root gives \(\max r_i\ge j^2/(0.06+\pi^2/8)\), since j≤s. Also \(T_j(w)\le\cosh\sqrt{0.12}<1.061,\ T_j'(w)\ge j^2\). We have \(1/d\le(s^2-1)/(3(k-1))\le2\) by the root sum for T′, using \(s<1+\sqrt{2k}\) for k≥3 and checking k=2 directly. Thus for j≥2,

\[
 0<b_jT_j(w)=R_j+T_j(w)/(dT_j'(w))<0.403+2(1.061)/4<1.
\]

This puts each Pⱼ in [−1,1]. The initial Euler stage has the same property. Apply the spectral theorem. No bound on perturbations injected at intermediate stages follows.

## How far can that idea go?

**Converse in this family.** For any w≥1, covering all of [−1.2,0] requires \(s^2\ge1.8(k-1)-1/2\). For even s it requires \(s^2\ge1+1.8(k-1)\). These are restrictions on the polynomial with the two discrete moment conditions above.

Pair the opposite roots of T′. The sum of the two terms \(w/(w-x)+w/(w+x)\) is nonincreasing in w, so \(F_*\le A\). If \(1.2d\le2w\) the even bound follows immediately. If \(q=1.2d-2w>0\), even degree gives P(−1.2)>1. For odd degree stability requires \(T(w+q)+T(w)\le 2/b\). Here \(R_s\ge R_s(1)=(s^2-1)/(3s^2)\ge1/4\). Differentiating the preceding expression in reciprocal distances proves monotonicity by \((\sum r_i^2)^2\le\sum r_i\sum r_i^3\). Retain the first three Taylor terms at w, since all derivatives there are positive through s. Multiplication by \(T''/T'^2\) gives \(2R_s+x+x^2/2\le2(k-1)/k\) for \(x=qT''/T'\). Thus x≤1 and \(1.2(k-1)=2F_*+x\le2A+1\), proving the claim. Choosing w=1 and the first even degree meeting the even bound attains the leading constant.

For the fixed damping above the exact leading coefficient of k−1 is
\(0.6a^2/(a\coth a-1)=1.81435089\ldots\), \(a=\sqrt{0.12}\). Indeed with \(t=\operatorname{acosh} w\), \(st\to a\). Differentiating \(T_s(w)=\cosh(st)\) gives \(F_*= \coth(t)(s\coth(st)-\coth t)\), so \(F_*/s^2\to(a\coth a-1)/a^2\). The interval condition is sufficient asymptotically for any strictly larger coefficient, as shown by the amplitude bound for the final polynomial. The odd extension adds at most one to \(2F_*\). Thus a large additional speedup must come from elsewhere if we require this interval and keep this family. Other stability polynomials and a tighter spectral estimate for a particular field remain possible.

## During actual growth

Every proposal recomputes diffusion and reaction at the intermediate stages. Its endpoint is projected conservatively onto the mineral capacity. The fixed-spectrum calculation **does not** prove stability of this evolution. The [nonlinear test](STRIDE.md), including restoration after rejection, is unchanged. This separation is what allows the [scheduler](examples/active/budget.rs) to extrapolate uncertain growth rates. No predicted rate enters the proof. Only a block that passes the full monitor can contribute to the result. Accuracy is a real-arithmetic guarantee against the discrete law. Binary64 execution is tested separately.

The [interval audit](scripts/interval-audit.py) uses integer square roots and charges each attempted span of k with s stages and r monitors

\[
 C=(n^3+24)(2s+2+7r)+256(s+r).
\]

Total work adds all exact cell steps, setup and pulse charges, and every C including discarded attempts. The strict activity audit counts only retained blocks with \(kn^3>C\). A two-step proposal here can be exactly the two old updates and never qualifies. Even a long proposal with extra checks may be excluded. Subtract from each pulse's dense witness the maximum possible contribution of **every excluded step**, using the [per-step limits](STRIDE.md). This is deliberately pessimistic. It can certify activity on a subset of saved intervals while giving zero lower bound elsewhere. The audit sees dense fields only after the candidate has finished.
