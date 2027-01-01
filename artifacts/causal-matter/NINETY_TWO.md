# A passage that needs exactly 92 bits

Revision 1. Two people know the same diffusion equation. One has seen the entire history of a liquid passage. The other wants to know how much solute will come back out **on every future step** once the supply switches off. They can send one message. How small can it be?

**The answer for the experiment below is exactly 92 fixed bits.** Even an unlimited decoder cannot make 91 work. There is a short [Rust encoder and decoder](src/network/exchange/residence/codec.rs). Only the most recent 18 boundary values are needed for the encoder, however long the past was. If instead the message can consist of exact real numbers and must depend continuously on the history, exactly three suffice.

## What the number means

* The passage has unit length, area, transport coefficient and storage. It starts empty. On each unit tick solve $-u_t''+u_t=u_{t-1}$ on the interval. This is a spatial continuum with backward Euler time.
* Before cutoff, the two ends receive the same freely chosen concentration in $[0,1]$ on each tick. After cutoff the end concentrations are zero. The target is the outward return at one end on **each** future tick, with absolute error at most $\epsilon=2^{-44}$ in these units. The other end has identical return by symmetry.
* The protocol is deterministic. The number counts bits sent at the cut. Both parties know the equations, coefficients and format. They receive no other history-dependent data. A B-bit message has at most $2^B$ possibilities. Program size, encoder workspace and public constants are outside that count. Four upper padding bits in the 12-byte example are always zero.
* This is the sharp point on the common-channel curve of [HISTORY](HISTORY.md) at one chosen tolerance. Its lower bound allows arbitrary real past controls. With a more constrained supply, a different step size, two independent ends or continuously updated storage the answer can change.

## Three measurements rule out 91 bits

Index future returns and past inputs starting at zero, with the past reversed and padded by earlier zeros. In [HISTORY](HISTORY.md) the response is
$$
 y_i=\sum_{j\ge0}m_{i+j}x_j,\qquad
 m_i=\sum_{k\ge0}4r_k(1-r_k)r_k^i,\qquad
 r_k=\frac1{1+\pi^2(2k+1)^2}.
$$
Each $r_k<1/10$, and $\sum m_i=\tanh(1/2)<1/2$. The same facts follow by solving the interval equation with equal end data and expanding in the odd Dirichlet sine modes. Define $H_j=(m_j,m_{j+1},m_{j+2})^\top$.

Consider only four past steps, with concentrations $(x_0,x_1,x_2,x_2)$ in reverse order. Three independent controls sweep out a parallelotope of first three returns, with columns $H_0,H_1,H_2+H_3$. Its volume is the sum of the determinants with last column $H_2$ and $H_3$. The integer calculation below gives the following **lower** numerators with denominator $2^{123}$.

| Columns | Lower numerator |
|---|---:|
| 0, 1, 2 | 37840458013133058389248988 |
| 0, 1, 3 | 3936297924292053199001523 |

Their sum is greater than $2^{85}$. The volume exceeds $2^{-38}=2^{91}(2\epsilon)^3$ by more than 7.9%. One decoded message can cover at most a cube of side $2\epsilon$ in these three outputs. Even if every message encoded a disconnected collection of histories and the decoder had unlimited computation, $2^{91}$ such cubes cannot cover the parallelotope.

The same example rules out two continuous real coordinates. Borsuk–Ulam on the boundary of this three-control cube gives antipodal controls with the same continuous summary. They differ by one in the maximum norm. Each matrix entry is less than $1/2$ so its adjugate has maximum row sum at most $3/2$. The determinant bound forces error above $2^{-38}/3$ for one of the two inputs. No continuity is required of the decoder.

## One code that fits

Here is the useful trick. Knowing the first return already predicts much of the second. Knowing the first two predicts most of the third. The sender can discard all but the **remainder after integer division** of each rounded reading by an agreed modulus. The receiver has enough information to work out which multiple to put back.

Use $Q=2^{62}$ and $P=2^{55}$. The coefficient and predictor arrays M and G are integers in [codec.rs](src/network/exchange/residence/codec.rs). Write $\hat m_j=M_j/Q$ for the 18 retained lag coefficients, then zero. Round each of the last 18 inputs down to a multiple of $1/Q$, denoting the result by $\hat x_j$. Compute the centered approximations
$$
 z_i=\sum_{j=0}^{17}\hat m_{i+j}(\hat x_j-1/2),\qquad
 b_i=\tfrac12\sum_{j=0}^{17}\hat m_{i+j}.
$$
The zero padding is applied **before** centering. For each of $i=0,1,2$, round $z_i/s$ to the nearest integer $n_i$, where $s=522240/Q$. Send the three residues using mixed radices

| Return | Modulus | Sufficient minimum from the certificate |
|---|---:|---:|
| First | 4,100,000,000,001 | 4,080,765,994,585 |
| Second | 5,400,000,001 | 5,275,323,255 |
| Third | 160,001 | 151,907 |

The number of tuples is 3,542,422,140,656,868,105,400,160,001, less than $2^{92}$. The first residue is the least significant mixed digit. Decode each integer in turn by selecting the congruent integer nearest to $\sum_{k<i}(G_{ik}/P)n_k$. The remaining weights in these rows are zero. No codebook is required.

For the first three returns output $b_i+s n_i$. On returns with $3\le i<18$ use $b_i+s\sum_{k<3}(G_{ik}/P)n_k$. Clamp to $[0,1]$, which can only decrease error. For $i\ge18$ output zero. The exact decoded numbers have denominator $QP$. For a continuous three-real summary one can simply transmit the first three centered z computed on real inputs without either rounding operation. The same later predictors work with the rounding term deleted.

## A short certificate valid on the whole input cube

All quantities used in the finite checks below are integers. The [verification function](src/network/exchange/residence/codec.rs) and [recorded output](evidence/ninety_two.tsv) give the exact inputs to the inequalities. The calculations are also short enough to repeat with rational arithmetic.

### 1. Verify the impulse response independently of its generation

Set $C(z)=\cosh(\sqrt{1-z}/2)$ and $S(z)=\sinh(\sqrt{1-z}/2)/(\sqrt{1-z}/2)$. The current-minus-return transfer function f satisfies $C f=(1-z)S/2$ by the equal-end interval solution. Work in the first 19 coefficients, with higher powers discarded. Use the sum of absolute coefficients as a submultiplicative norm. Approximate C and S by summing powers $(1-z)^j$ through $j=12$ with respective divisors $4^j(2j)!$ and $4^j(2j+1)!$, truncating each signed term in each coefficient toward zero at scale Q. The 91 operations per polynomial lose less than $91/Q$. The omitted tail is bounded by $2\cdot2^{-13}/26!<1/Q$. Thus the total error of each polynomial is below $92/Q$.

The constant coefficient of C minus the sum of absolute nonconstant coefficients exceeds .99 after allowing that error. The inverse norm is at most $100/99$ by the geometric series. Take $\hat f$ to have constant CURRENT divided by Q and later coefficients $-\hat m_i$. Its norm is below one. The integer convolution residual with the two computed polynomials has norm at most $11/Q$. Therefore
$$
 \|f-\hat f\|_{\text{first 19}}\le (11+184)(100/99)/Q\le197/Q .
$$
For the lower-bound determinants, enclose each moment in units of $2^{-41}$ by rounding $(M_j\pm197)/2^{21}$ outward. All needed moments are positive. Use lower endpoints for positive products and upper endpoints for negative products in the six-term determinant formula. This gives the two integers above.

The omitted mass of all moments from 18 onward is less than $(1/2)10^{-18}<3/Q$. Input conversion costs at most $1/Q$. Hence the approximation $b_i+z_i$ is within $201/Q$ of the exact return on **every** history. This includes very old inputs. Returning zero from index 18 also respects the error target.

### 2. Verify the modular decoder and later returns

Write $g_i=G_{i,:}/P$ and $H_i^*=(\hat m_{i+j})_{0\le j<18}$. The fixed predictors were chosen by fitting each new moment row to the preceding rows on the first $\min(i,3)$ columns. Their derivation has no role in certification. Compute the exact finite residual
$$
 R_i=\left\|H_i^*-\sum_{k<3}g_{ik}H_k^*\right\|_1 .
$$
For $i<3$ the difference between $n_i$ and the decoder prediction is at most $R_i/(2s)+(1+\|g_i\|_1)/2$ since the centered inputs have absolute value at most half. Each modulus strictly exceeds twice this bound, as checked in the table. Reconstruction is unambiguous even for ties in the sender's rounding.

The error in a returned value is at most
$$
 \frac{201}{Q}+
 \begin{cases}
 s/2 & i<3,\\
 (R_i+s\|g_i\|_1)/2 &3\le i<18 .
 \end{cases}
$$
The largest outward bound is $261321/Q$. Converting the clamped output to binary64 adds at most $512/Q=2^{-53}$. Even then the maximum is $261833/Q<262144/Q=2^{-44}$. All operations through reconstruction use signed 128-bit integers, with a positive mixed label also representable unsigned. The largest factorial denominator fits in 115 bits. Convolution products and intermediate sums are bounded by $5Q^2<2^{127}$ by the coefficient norms. The rounded input products sum in magnitude to less than $Q^2$, the mixed-radix product fits in 92 bits, and reconstructed counts have magnitude below $2^{42}$ by the radices and predictor norms. Debug and release runs give identical tables.

## Reproduce the result

~~~sh
cargo +1.95.0 run --release --locked --offline --example ninety_two
cargo +1.95.0 test --release --locked --offline --example ninety_two
~~~

The [test program](examples/ninety_two.rs) enumerates all 262,144 binary input strings of length 18, then 16,384 longer fractional histories. Its comparison uses a hyperbolic first moment and an independent sine sum for subsequent ones. The largest measured discrepancy is about $5.668\cdot10^{-14}$. This finite test catches implementation mistakes. The determinant bound and the uniform integer inequalities supply the theorem.

The number 92 is tied to the stated tolerance and model. The mathematical point is that the same spatial diffusion problem permits both a communication lower bound and a matching constructive representation. No conclusion about the best continuously updated state follows from this single-message result.
