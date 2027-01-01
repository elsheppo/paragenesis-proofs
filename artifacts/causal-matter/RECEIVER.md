# When the returning liquid seals its own passage

Revision 1. **92 fixed bits are necessary and sufficient** to tell a second observer every future deposit increment and remaining aperture to absolute error $2^{-44}$, **and which tick the passage seals on, exactly**, in the experiment below. The old open-end message can miss the seal. A different message of the same length succeeds. [OLDEST](OLDEST.md) proves that the cost of determining the clock in the first place can grow without bound, even at this fixed tolerance.

## What both people know

The initially empty passage and past inputs are exactly those in [NINETY_TWO](NINETY_TWO.md). Its axial profile solves $-u_t''+u_t=u_{t-1}$ on the unit interval each tick. Both ends had the same concentration on each past tick, freely chosen in $[0,1]$. The cut follows any finite such past. Keep the profile, attach two identical fresh unit reservoirs with zero solute, and let the aperture move. Uniform transverse data and planar sweeps preserve the profile per unit surviving area. All parameters, future forcing and conventions are public.

Number future ticks from one and past controls from zero, newest first. Write $\lambda=\tanh(1/2)$, let $m_j$ be the positive lag weights of NINETY_TWO and put
$$
 y_t=\sum_{j\ge0}m_{j+t-1}x_j,\qquad
 R_t=128y_t+\sum_{l<t}m_{t-l-1}q_l .
$$
Here $y_t$ is the release per end and unit area if both future concentrations were clamped to zero. On the actual branch, reaction consumes $q_t=128c_t$ at **each** end, with $c_t$ the new reservoir concentration. External inputs per end are $p_4=64.375$, $p_5=1$, zero otherwise. With $q_0=0$, $h_1=1$, the [continuum flux relation](TRANSIENT.md) and reservoir balance give
$$
 q_t=\frac{128p_t+q_{t-1}+h_t R_t}{129+\lambda h_t},
 \qquad h_{t+1}=[h_t-q_t/64]_+ .
$$
The seal tick is the first t with $h_{t+1}=0$, including equality. The total solid mass required for one unit of advance is 128 across both ends. Excess stays deposited. These parameters deliberately place the fourth pulse close to a switch.

**Accounting.** Track one reservoir and half the symmetric tube. Per unit surviving area the initial half inventory is $I_0=\sum_{t\ge1} y_t$, by draining to zero. On tick t set $I_t=I_{t-1}+(\lambda q_t-R_t)/128$. Keep $h_{t+1}I_t$ live and move $(h_t-h_{t+1})I_t$ to a trapped account. Reservoir content $q_t/128$, accumulated deposits, trapped and live contents sum to $I_0+\sum_{l\le t}p_l$. An extension of the per-area computation at zero area has zero weight. The sweep traps dissolved mass separately from the mass of the wall. The message targets the increments, heights and clock. It does not promise an entire profile, cumulative-error tolerance or a separate quantized trapped-mass output.

**Clocks.** Since $\sum m_j=\lambda<.463$ and $m_{j+1}<m_j/10$, $0\le y_t\le.5\cdot10^{1-t}$. Consequently $0\le q_{1,2,3}\le.5$, $h_4\ge125/128$, $62<q_4<66$ and $q_5<2$. The last inequality uses $R_5\le.0064+.463\cdot66$. The sum $q_4+q_5\ge128(65.375)/129.5>64$. Hence only ticks four and five are possible. Without a passage or external supply, $q_t=q_{t-1}/129$ from tick six on.

## Why 91 bits still fail

The sender knows the entire past and can compare exact real quantities. The decoder has only one message plus public data. Both are deterministic. The real input cube is essential to this lower bound. No restriction is imposed on decoding effort.

The first three y values on four controls $(x_0,x_1,x_2,x_2)$ have volume at least
$$
 V=(37840458013133058389248988+3936297924292053199001523)2^{-123}
$$
by the two certified determinants in NINETY_TWO. The map to the first three q values is triangular, injective by forward inversion and smooth with diagonal $128h_t/(129+\lambda h_t)$. Its image volume divided by $2^{91}(2\epsilon)^3$ is at least
$$
 2^{38} V (128/129.5)^3(127/128)(126/128)>1.01849,
 \qquad \epsilon=2^{-44}.
$$
No 91-bit code covers even these three measurements. This argument permits a discontinuous encoder and ignores the extra clock requirement.

## Packing two clocks into the same budget

Use the centered three-integer construction and verified predictors of NINETY_TWO with $Q=2^{62}$, $P=2^{55}$. Change the grid step to $s=(240\cdot2^{11})/Q=(15/16)2\epsilon$ and use radices
$$
 (M_0,M_1,M_2)=(4400000000001,5700000001,170001).
$$
The [integer check](src/network/exchange/residence/codec/receiver.rs) reruns the residual, norm and unique unwrapping checks with these parameters. Call the first **signed** integer $n_0$, the residues $r_i$, the ordinary mixed code $z=r_0+M_0(r_1+M_1r_2)$ and its range size $D=M_0 M_1 M_2$. Let $A=600000000000$ and $B=1250000000000$.

* $n_0<A$ implies $y_1<.30$ by the checked center and error. Then $q_1<.30$, $q_2<.034$, $q_3<.005$, $h_4>.99$. Cumulative deposition $S=\sum_{t=1}^4 q_t$ is at most $.339+(8240+.005+.0384+.15)/(129+.99\cdot.46)<63.992$. The clock is five.
* $n_0\ge B$ implies $y_1>.36$. Already $q_1+q_4\ge128(64.375+.36)/129.463>64.003$. The clock is four.
* Inside $[A,B)$ use z for five. For four send $D+(n_0-A)+(B-A)(r_1+M_1r_2)$. Outside the strip use z.

The ordinary range decodes to four exactly when the unwrapped first integer is at least B. The extra range is always four. Its first integer is positive and smaller than $M_0$, so the ordinary residues can be restored. The number of labels is
$$
 D+(B-A)M_1M_2=4893478785859474055700170001<2^{92}.
$$
These are two alternative formats for two different experiments. Format selection is public. The high four bits of the twelfth byte are zero.

### Error through nonlinear feedback

The decoder's answers are integers in units $U=2^{-56}$, with $\epsilon=4096U$. Present the integers with this scale to preserve the bound. No further rounding to a display format is needed. The integer certificate gives errors below $3851U$ in each reconstructed y after rounding to U. Current and lag coefficients each have error at most $197/Q+U/2<4U$.

At fixed approximate arguments the local error of one implemented update is below $9U$. Indeed, the denominator error is below $5U$. The first four exact q values sum to at most 67.5 and the approximations through the preceding tick sum to less than 68 by induction. The weighted sum and height multiplication in the numerator therefore cost at most $(4\cdot68+3)U$. The output before rounding is bounded by 67. Divide the numerator error plus 67 times the denominator error by 129 and add $U/2$. Integer intermediates fit signed 128 bits, including the rescaled numerator below $2^{14}2^{112}$.

Subtract the two exact updates using the approximate denominator. With e the largest earlier q error, this gives
$$
 |\Delta q_t|\le |\Delta y_t|+1.5e/129+
 \frac{128y_t+.5\max_{l<t}q_l+.5 q_t}{129}|\Delta h_t|+9U .
$$
The height multiplier is below .06 on ticks two and three and below .27 on four and five. Height starts exact. Rounding the advance and clipping give $|\Delta h_t|\le(t-1)(\epsilon/64+U)$ through five. The known clock sets the fifth starting height to zero for the early seal and to at least U for the late seal, adding at most U in the latter projection including rounding. More precisely the ordinary clipped update costs at most $U/2$ beyond the propagated error, and replacing it by U when it is zero costs at most the larger of the old bound and U. The resulting q bound is below $.98\epsilon$. The sixth height is exactly zero. Rounded division by 129 then preserves the bound forever.

The fast encoder compares S before grid quantization. Direct convolution of the last 18 controls has error below $4U$ in y by $201/Q+U/2<4U$. Substituting $32U$ for the induction target on q gives error below $32U$ per output through four. Only a strict clearance exceeding $128U$ decides this way. A near tie goes to the full comparison below. A trusted recorded clock can also be supplied retrospectively.

## Exact comparison on finite algebraic pasts

For general real inputs the comparison model matters. S crosses 64 by continuity as a single newest control ranges from zero to one. An oracle revealing only successive digits need not decide a tie. **No finite history of algebraic controls ties**, including all binary64 inputs in the experimental domain. Here is the argument.

With a formal variable z the response
$$
 F(z)=\sqrt{1-z}\tanh(\sqrt{1-z}/2)
 =\lambda-\sum_{i\ge0}m_i z^{i+1}
$$
satisfies $4(1-z)F'=F^2-2F-(1-z)$. Thus each needed coefficient is a polynomial over the rationals in $\lambda$. Through four use the unclipped height $1-\sum_{l<t}q_l/64$. For fixed finite algebraic controls, S is a rational function of $\lambda$ over the algebraic numbers. Since $e$ is transcendental, so is $\lambda=(e-1)/(e+1)$. Equality forces the identity $S\equiv64$.

To exclude that identity, substitute formal starting values $+1,-1$ in the recursion. The unique series then give $F_\pm=\pm\sqrt{1-z}$, lag weights $\pm\mu_i$, past returns $\pm Y_t$. The positive $\mu_i$ sum to one and start with $1/2,1/8,1/16$. Consecutive ratios are in $[1/4,1)$. Thus $Y_1\le1$, $Y_4\le.3125$, and $Y_t\ge Y_1/16$ through three. Both substitutions are regular through four. To see this, induct for the first three ticks with $|q_t|\le1.1 Y_1$ and $.948<h_t<1.052$. The next factor is at most
$$
 (1.1+1.052(128+1.1))/(129-1.052)<1.1 .
$$
On the plus branch those q are nonnegative. On the minus branch they are nonpositive, since $128Y_t\ge8Y_1$ dominates the reversed lag sum. On both branches $62<q_4<66$ by the same denominators, $Y_4$ bound and pulse.

Sum the balances in the form $128q_t=128p_t+q_{t-1}-q_t+h_t(R_t-\lambda q_t)$ over both substitutions and all four ticks. The past contributions sum to a nonpositive quantity since $h_+\le h_-$. The current terms through three are nonpositive. Bound the lag contributions by interchanging the sums and using $\sum\mu_i=1$. The result is
$$
 S_++S_- \le128.75+
 \frac{-124+6(1.052)(1.1)+1.052\cdot66-.948\cdot62}{128}
 <127.92.
$$
This contradicts the identity. It also avoids assuming that two peaks in a random closure distribution exclude a tie.

[Exact comparison in Rust](src/network/exchange/residence/codec/receiver/exact.rs) encloses e by the backward factorial recursion with a final tail factor in $[1,2]$, applies the polynomial recursion with outward dyadic arithmetic and encloses the forcing. The missing tail from index k is at most $\lambda(1+\pi^2)^{-k}<.5\cdot10^{-k}$. Doubling precision eventually includes every term of a fixed finite history and contracts each interval to its value. Strict separation proves eventual termination with unbounded resources. The implementation has ordinary address-space and precision-index limits. There is no uniform bound on refinement work.

## Reproduction and falsification

~~~sh
cargo +1.95.0 run --release --offline --locked --example receiver
cargo +1.95.0 run --release --offline --locked --example receiver_mesh
cargo +1.95.0 test --release --offline --locked --lib codec
~~~

[Compensated balances](evidence/receiver.tsv) cover all 262,144 binary histories of length 18, 16,384 fractional histories of length 43, and 514 inputs around a switch. All clocks matched, with 69 requiring the full comparison. Maximum increment error was $5.326\cdot10^{-14}$ rounded up, height error below $3.125\cdot10^{-15}$, post-seal error below $3.45\cdot10^{-16}$ and numerical balance residual below $8\cdot10^{-30}$. The compensated reference uses the same Riccati identity as the fallback and separate reservoir balances. Two adjacent binary64 controls 0.75945170263187700 and 0.75945170263187711 have signed gaps about $-2.8222\cdot10^{-17}$ and $+2.3221\cdot10^{-17}$. They give the same original open-end code and opposite exact clocks.

A [separate finite-volume solve](examples/receiver_mesh.rs) keeps the spatial cells and both end reservoirs in a single tridiagonal system without any return kernel. Its [52 cases per resolution](evidence/receiver_mesh.tsv) include 20 inputs deliberately close to the switch. From 8 to 4,096 cells the maximum discrepancy in q fell from .00180 to $6.91\cdot10^{-9}$. Wrong clocks fell from nine to **four**. Approximation of the continuous measurements by itself does not certify the event.

The proof fixes the chemistry, forcing, exact comparison convention and absolute tolerance. The old 18-control truncation still suffices for the numerical part. Determining the event can require the entire past. The [next experiment](OLDEST.md) measures exactly how much of it.
