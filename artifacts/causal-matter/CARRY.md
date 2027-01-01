# An early shortcut whose effects survive growth

A deposit can depend strongly on where the first reagent went, even if no crystals were visible during that first exposure. Here the solver skips much of that early transport, carries the resulting dissolved field into the reacting simulation, and charges for monitoring the subsequent error. The monitor uses only the approximate trajectory it is already computing. It does not read a full solution.

**Blind result.** The [frozen Rust predictor](examples/skip/feedback.rs) used 944,229,888 cell updates instead of 1,428,983,296. Adding 106,476,032 for monitoring, 75,754,394 other checks and 373,760 geometry samples yields **1,126,834,074 charged units, a 21.14% reduction** against the unburdened reference. The 30 runs were ten independent challenge schedules evaluated at three mesh sizes, with 117 exposures and 76 readings per exposure. Every prediction passed the absolute 0.01 gate. Thirteen runs saved work. The other 17 used ordinary simulation. None of the final challenge runs needed a restart. A [deliberate earlier stress test](evidence/skip_carry_first.tsv) paid for 23 restarts in 36 runs and lost 39.35%.

| Mesh | Shortcuts | Reduction in cell updates | Reduction after all charges | Largest bound on an accepted result |
|---|---:|---:|---:|---:|
| 8³ | 1/10 | 6.20% | −4.29% | 0.00000234 |
| 16³ | 6/10 | 29.69% | 11.34% | 0.000162 |
| 32³ | 6/10 | 34.10% | 21.51% | 0.003441 |

The [challenge](examples/skip/counterfeed.rs) deliberately tests a restricted family. Supply only A or only B, optionally with tracer. Then introduce the other reagent. Six schedules have at most 0.08 units of subsequent reacting time and four have longer tails. All durations, geometry seeds, patch sizes and drives are the same on the three grids. The solver knows the planned sequence. At 32³ all six short programs passed the shortcut and all four longer ones went straight to full simulation. At that resolution the six together saved 46.19% after charges. Across four [paired timing rounds](evidence/skip_clock.tsv) the reference took 52.59 s and the predictor took 36.66 s, **30.30% less elapsed time**. Reductions ranged from 30.02% to 30.52%. Each schedule ran with each solver first twice. The [driver](examples/skip_clock.rs) reversed the order of schedules for the second pair of rounds. Timings use one thread on the same Apple ARM host, include setup and exclude the independent scoring controls. Aggregate time for the long programs was 27.81 s versus 27.82 s, effectively unchanged. These timings depend on hardware, compiler and load. The counters have a fixed definition in [SKIP.md](SKIP.md).

### How much did the early supply matter?

The scorer runs a second reference with only the first reagent removed, preserving the initial tracer and every subsequent input. The table shows the greatest resulting change on **later** readings at 32³. The solid is mean solid divided by its maximum 0.25. Tracer is a signed bath exchange divided by 0.05. Each row is from [the complete scores](evidence/skip_counterfeed.tsv).

| Program | Replaced steps | Polynomial degree, summed | Later solid change | Later tracer change | Work saved after charges |
|---:|---:|---:|---:|---:|---:|
| 0 | 2,341 | 307 | 0.07296 | 0.00825 | 59.52% |
| 1 | 4,010 | 401 | 0.10399 | 0.02969 | 63.45% |
| 2 | 2,121 | 292 | 0.01259 | 0.04663 | 39.78% |
| 3 | 3,317 | 365 | 0.02440 | 0.01030 | 49.21% |
| 4 | 2,488 | 316 | 0.18828 | 0.05068 | 35.03% |
| 5 | 2,068 | 288 | 0.09289 | 0.10077 | 22.32% |
| 6–9 | 0 | 0 | 0.02452–0.34082 | 0.01362–0.18632 | −0.58% to −0.28% |

The largest difference from the dense Rust output was below $9.89\times10^{-15}$ and the worst absolute imbalance below $5.89\times10^{-15}$. The reference and candidate are floating implementations. These observations are a cross-check of code, separate from the bounds below. The counterfactual tests the whole first reagent history, which can include short, unaccelerated pulses. The savings apply to numerical work, not to the amount of matter or the count of microscopic events proven unnecessary.

## Claim and implementation

Work on [the fixed discrete law](MINERAL.md). Each cell has volume $h^3=n^{-3}$ and each attached exterior bath volume 0.05. Weighted norms are Euclidean over vertices and species, with those volumes. Call the actual solution $x$, and the computed trajectory $y$. The target uses a fixed set of sampled substrate values, step counts and exposure durations. The numerical discussion below takes the stored binary64 inputs as given. It excludes errors in sampling an analytic substrate, continuum discretization, laboratory calibration and the effect of unobserved local crystal shape.

The [early polynomial](PREPARATION.md) is used before both reactants have been admitted. Set $q=5/8$, $d=\lfloor\sqrt{40k}\rfloor+1$ for a pulse of $k$ steps. Use the same lazy-walk argument, with $q$ above every self-adjoint transport's outgoing weight. Here the retained probabilities are **renormalized**. Their distance in absolute sum to the full sequence is at most twice the omitted tail. Thus the error in either the combined reagent norm or the tracer norm is bounded by $6\exp(-32)$ per pulse, by applying the contraction proof to the exact input of norm at most $\sqrt{2.2}$. Only one reactant can be present. There are at most eight prefix pulses. Total truncation error stays below $10^{-11}$.

The exact formulas conserve the weighted sum. Test all polynomial endpoint values for admissibility. Ordinary short prefix pulses also require admissible terminal cells. No later trajectory with a nonphysical endpoint is accepted. The monitor allows an additional $10^{-7}$ incoming liquid error at the switch, zero mineral error there, and a residual of $10^{-12}$ in each of the three norms on every subsequent complete Euler step. This also gives a deterministic sensitivity bound under admissible disturbances of those sizes. Prefix readings themselves use the cumulative prefix error through that reading.

### Transport under different mineral fields

Let $X,T,M$ bound the errors in the two reactants together, tracer, and mineral respectively. The key is to measure how hard each face is **actually carrying** the solute. For an edge joining cells, or joining a cell to a finite bath, write $K_x,K_y$ for its two conductances including face area. Resistance is a sum of $1/(2hD_i)$ over incident cells plus any fixed film resistance. Denote the old nominal liquid by $v$ and an endpoint jump by $\nabla v$. By subtracting the two sums of resistances and applying Jensen with the true shares $K_x/(2hD_{x,i})$,

$$
 \frac{(K_x-K_y)^2}{K_x}
 \le\sum_{i\text{ incident cell}}
 \frac{K_y^2}{2hD_{x,i}}
       \left(\frac{D_{x,i}-D_{y,i}}{D_{y,i}}\right)^2 .
$$

The unchanging share of the film contributes zero. This is a finite difference identity followed by an inequality, so no small-perturbation linearization is needed.

At cell $i$ put $u=1-4m_y$, $s=n^{3/2}M$, and bound the true free fraction by $u_-=\max(0,u-4s)$ and $u_+=\min(1,u+4s)$. For the reagent pair define

$$
 Q=\max_i\left[
 \frac{(11.88 g_i u_+^2/D_{y,i})^2}{2g_i(0.01+0.99u_-^3)}
 \sum_{e\sim i}\|(K_y/h)\nabla v_e\|^2\right].
$$

Use $Q_t$ with the tracer in place of the reagent vector. The sums reuse the nominal transfers, before multiplying by the step factor. The diffusivity derivative over the interval is at most $11.88g_i u_+^2$. The denominator bounds $2D_{x,i}$ from below. After summing the resistance inequality against squared liquid jumps and dividing by cell volumes, the result is at most $n^2 Q M^2$.

Subtract the two transport steps as $P_x(x-y)+(P_x-P_y)y$. In the [energy proof](PREPARATION.md), substitute $\sqrt{\delta}(K_x-K_y)\nabla v/\sqrt{K_x}$ for the derivative forcing. The same row contraction gives the following bounds for the post-transport errors, with $l=\delta n^2$.

$$
 Y^2=X^2+\frac{lQ M^2}{2-12l},
 \qquad Y_t^2=T^2+\frac{lQ_t M^2}{2-12l}.
$$

Large uncertainty about a face cannot change a flow that is identically zero on the comparison trajectory. A highly conducting detour remains in these sums. They impose no tree structure or independent-subregion assumption.

### Reaction and accumulated error

Use the actual post-transport nominal liquid values $(a,b)$ before reaction. Let $P=\max_i(a^2+b^2)$ and $E=\max_i|ab-0.0225|$. With $s'=n^{3/2}Y$ set

$$
 b_*=\min(46.3,32(\sqrt P+s'/2)),\qquad
 c_*=\min(132,128(E+1.45s')) .
$$

To compare the two rates first vary the liquids at fixed nominal mineral, then vary mineral at the true liquid. The first difference is $r^\top\Delta v$, since the positive and negative excess branches meet and their scalar secant slope lies in $[0,32]$. Multiply that slope by the pair of **midpoint** reactant concentrations in reverse order. This gives the exact product difference. Its vector norm is bounded by $b_*$. The second difference is $-C\Delta m$ with $C=128|a_x b_x-0.0225|\le c_*$ because the product is 1.45-Lipschitz on the invariant square $[0,1.023]^2$. The bounds use this square for both paths. The mineral range is $[0,0.25]$.

As in [the preparation proof](PREPARATION.md), the reaction operator on mobile error has squared norm at most $1+14\delta+2\delta^2 b_*^2$. The mineral coefficient $1-\delta C$ lies in $[0,1]$. With $\eta=10^{-12}$ a complete-step defect allowance, simultaneously update

$$
 X'=\sqrt{1+14\delta+2\delta^2 b_*^2}\,Y+\sqrt2\delta c_* M+\eta,
 \qquad M'=M+\delta b_*Y+\eta,\qquad T'=Y_t+\eta .
$$

Bath replacement deletes error. At every required observation the absolute error is at most $\max(\sqrt{20}\max(X,T),4M)$ plus the final readout allowance. The coefficients are computed during the already paid continuation. The [code](examples/skip/feedback.rs) pads the estimates as described in [the arithmetic audit](CARRY_PRECISION.md). It restarts from clean if the enclosure exceeds 0.00999, any state test fails or a polynomial is inadmissible. Every abandoned step, material sample, scratch scan and monitor appears in the meter. A zero bound on a dense result denotes direct use of the reference algorithm. No finite precision exactness is asserted for the fallback.

### When the rule is used

Only sides 8, 16 and 32 are enabled, with at most 5,200 total prefix steps, at most eight initial pulses and minimum duration $10^{-7}$. The solver requires a positive estimate of savings after reserving $2d+16$ steps per accelerated prefix pulse. The normal policy also requires enough savings to cover the later step count plus eight, and no more than 0.08 units of reactive time, with a small decimal margin. These are scheduling heuristics selected on earlier development data. They can refuse easy runs. The proof of accuracy never relies on them beyond the explicit size and arithmetic bounds. The stress flag disables the profitability and time tests. The blind score uses the normal policy on every input.

The earlier hard preload data remained much harder. On [those 36 development trials](evidence/skip_carry.tsv) the final policy accepted four shortcuts and saved 4.24% after all charges. The stronger gains on the new set depend on how many of the programs end soon after the first stage. There is no universal speedup factor. In both studies the entire spatial grid is allocated. This answers part of the first-formation question for predetermined observables. It leaves open random access to the fine history and the cost of long, strongly reacting tails.
