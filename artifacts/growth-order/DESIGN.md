# When to put the next ray near the rim

[The Lean proof](TRANSITION.md) now covers the full theorem on the minimum number of rays for every positive $k$. It constructs groups of rays and proves separation by repeated differentiation. The claims below about specific power meshes use a separate paper argument.

There are two competing effects. Late layers get thinner as the grain loses access to the bath. Earlier layers can hide by canceling each other when rays pass too far inside them. Balancing the two gives a change in the optimal spacing law.

**Example.** A grain records two possible labels with at most two switches. The final fraction $t$ of the dose fills the fraction $t^2$ of the squared-radius range. To detect histories disagreeing on at least $\delta$ of the dose, aim for the worst-case contrast of a continuous scan, up to a fixed factor. The required number of rays scales as follows.

| Placement in normalized squared-radius depth $z$ | Number to reach that contrast, up to constants |
|---|---|
| Uniform, $z_j=j/N$ | $\delta^{-2}$ |
| Equal dose, $z_j=(j/N)^2$ | $\delta^{-1}$ |
| Cubic, $z_j=(j/N)^3$ | $\delta^{-2/3}$ |

No fixed-in-advance design can beat the **exponent** in the last row. These are asymptotic orders. The theorem does not promise that a specific finite budget meets a given noise floor. [Numerical checks](CHECKS.md) give concrete magnitudes.

## The optimal design theorem

Use the [model and notation](RESOLUTION.md) of a binary passive tracer, $x=t^a$, $a\ge1$, with at most $k\ge1$ switches. Designs may depend on $k,a,\rho,\delta$ but must be selected **before** observing any readings. Let $n_*(\delta;c)$ be the smallest number of sites with $E(Z,\delta)\ge c\delta^{a/2}$. For every sufficiently small fixed $c>0$, as $\delta\downarrow0$,

$$
\boxed{n_*(\delta;c)\asymp
\begin{cases}
\delta^{-(2k-a)/(2k-1)} & 1\le a<2k,\\
\log(1/\delta)& a=2k,\\
\log\log(1/\delta)& a>2k .
\end{cases}}
$$

The constants may depend on $c,k,a,\rho$. The target itself falls as $\delta^{a/2}$. The smaller ray counts at large $a$ reflect a much dimmer benchmark. **At a fixed noise floor, closing the supply faster makes the end of the story harder to read.** Even continuous data cannot uniformly resolve dose differences much below $\eta^{2/a}$ for measurement error $\eta$.

For comparison, any fixed set of $k+1$ distinct rays strictly inside the seed has $E\asymp\delta^{ak}$. For the lower bound apply the [local lemma](RESOLUTION.md) with $h=1$, allowing constants to depend on the fixed sites. If total nonzero width is above $1/2$, some interval has width bounded below and the weaker version gives a constant. For the upper bound hide the alternating packet at the rim. Thus uniqueness can coexist with a large loss of resolution. In the example above, the worst contrast of three such rays scales as $\delta^4$, compared with $\delta$ for a continuous scan.

## Proof below the threshold

Let $q=k-1/2$. The interior packet bound from [§2](RESOLUTION.md) gives $E\lesssim n^q\delta^k$ for every design of $n$ sites. Therefore $n\gtrsim\delta^{-(k-a/2)/q}$. Use the power mesh with

$$b_*=\frac{a(2k-1)}{2k-a}.$$

With $N$ of the indicated order both $N^{b_*q}\delta^{ak}$ and $N^q\delta^k$ are of order $\delta^{a/2}$. The [power mesh theorem](RESOLUTION.md) gives sufficiency. Larger fixed exponents work too, with potentially different constants. This proves the first row.

## Why the threshold is exactly twice the switch count

Write

$$r=\frac{k(a-1)}{a(k-1/2)}.$$

Consider a gap between successive sites in remaining dose, $s<v$ in $[\delta,1]$. Add both endpoints of this range as artificial sites for the gap count. If $v\ge4s$, hide the packet in $[s,s+\delta]$. Its width in $x$ is at most $C\delta s^{a-1}$ and any deeper ray is separated by at least a constant times $v^a$. Hence

$$c\delta^{a/2}\le E\lesssim \delta^k s^{k(a-1)}v^{-aq},\qquad
\frac v\delta\lesssim\left(\frac s\delta\right)^r.$$

For $a\ge2k$ we have $r\ge1$, so the spacing constraint also holds trivially for $v<4s$. Take logs in units of $\delta$. Starting at zero, each gap can take the log coordinate $y$ only as far as $ry+C$. To reach $\log(1/\delta)$ takes at least order $\log(1/\delta)$ gaps when $r=1$ and at least order $\log\log(1/\delta)$ gaps when $r>1$. This is a lower bound on every preselected design.

## A design attaining both logarithmic bounds

Start at $S_0=2\delta$ and take successive anchors

$$S_{j+1}=\min(1,2\delta(S_j/\delta)^r)$$

until reaching one. The log recurrence now gives the claimed counts from above. Around each anchor $S$ we install a fixed number of rays. The following generous constants make the proof simple.

1. Include $k+1$ fixed, equally spaced sites strictly inside the seed, for example $1+\rho i/(k+2)$ for $i=1,\ldots,k+1$.
2. Put $B=10(k+2)^2$. Whenever $(B+2)S\le1$, use sites $z=((2+j)S)^a$ for $j=0,\ldots,B$.

Take any pair with $D\ge\delta$. Choose $[s-L,s]$ and $I$ as in [§1](RESOLUTION.md). If the total occupied width in $x$ exceeds $1/2$, some signed interval has width bounded below. The fixed seed sites and the weaker form of the lemma give constant contrast. Otherwise select the first anchor $S\ge s$.

In a group of rule 2 the dose cells have length $S$. Each occupied interval has length at most $L\le s\le S$ and can block at most three cells even counting boundary contacts. Deleting at most $3(2k+1)$ cells from $B$ leaves a run of at least $k+1$ consecutive clean cells. Use their right endpoints. Their spacing and distances from $I$ in $x$ are comparable to $S^a$. If rule 2 was skipped, $S>1/(B+2)$ and the seed sites have these same properties up to fixed factors. In either case the local lemma yields

$$\sup_Z|TH|\gtrsim\frac{\ell^k}{S^{aq}}\gtrsim
\frac{L^k s^{k(a-1)}}{S^{aq}}.$$

If $S=S_0$, then $s\ge L\ge\delta/(2k+1)$ already gives a lower bound of order $\delta^{a/2}$. Otherwise $S\le2\delta(s/\delta)^r$ since the previous anchor is below $s$. Substitution cancels every power of $s$ and leaves the same lower bound. This proves sufficiency. □

## What could break the result in the studio?

A finite beam averages over offsets. An uncertain outer radius shifts the entire depth coordinate. A tracer that grows differently in A and B changes clocks between candidate histories. A fully blocked grain can miss an interval outright. The proof requires ideal rays and one common known clock. It supplies neither a theorem about visible cabochon brightness nor evidence that every pore obeys a power law. Its physical use is to separate what was recorded, what is detectable and what a given measurement design throws away.
