# Stress tests for the ray bounds

From this directory run `python3 resolution.py` with Python 3.10 or newer and `node pilot.mjs` with a recent Node. Both use local code and standard libraries. The derivations are in [Resolution](RESOLUTION.md), [Design](DESIGN.md) and [Pilot](PILOT.md). Numerical observations below concern ideal contrast lengths. The inequalities in the proofs concern the full indicated classes.

## What one extra reading can do

The [coupled experiment](pilot.mjs) uses 65 early switches, each followed by two alternative endings. In all runs the initial radii are 1, 1.5 and 1.9 at axial locations −6.6, 0 and 7.5. Grain three is the tracer. The common coating prefix takes fraction $i/128$ of the 45-unit dose, $i=0,\ldots,64$. Diffusion takes the rest with the access correction in [Pilot §5](PILOT.md) after halfway. The last $\delta$ of the dose is labeled either A or B. Both labels have the same late allocation. The two resulting stacks share their geometry exactly, so a radius by itself cannot separate a pair.

| Fraction changed | Minimum spacing of squared rims | Squared band widths | Any 64 fixed rays, worst pair at most | One rim-relative ray, all pairs at least |
|---|---:|---:|---:|---:|
| 1/1,024 | 0.001873 | 6.752–6.892 × 10⁻⁶ | 3.037% | 98.976% |
| 1/2,048 | 0.001873 | 1.688–1.724 × 10⁻⁶ | 1.518% | 98.976% |

Percentages compare the largest available change to that pair's own maximum $2\sqrt{m_i}$, where $m_i$ is its squared band width. For squared rims $Y_i$ and minimum spacing $g$, the open intervals $(Y_i-g,Y_i)$ are disjoint. Any 64 fixed rays miss at least one interval. On that pair, the best possible relative signal is at most $\sqrt{m_{\max}}/(\sqrt g+\sqrt{g-m_{\max}})$ by the shell formula. This bound covers **all** fixed placements on the computed family. The adaptive ray uses squared offset $Y_i-m_{\min}$, where the minimum width over the family is a single calibration constant. Its worst relative signal is $\sqrt{m_{\min}/m_{\max}}$. This test distinguishes a late switch on that family. The full pilot theorem uses multiple rays for arbitrary schedules.

The exterior solver used degree 14 and 64 time steps in each long diffusion stage, with two RK4 steps in the tiny last interval. Refining from degree 8 and 24 steps changed squared rims by less than $3.6\times10^{-8}$ and squared widths by less than $2.1\times10^{-14}$ at $\delta=1/1024$. Total reduced mass error stayed below $6\times10^{-14}$ in the fine runs. Halving $\delta$ divided width by a factor within 0.0011 of four. The resulting radial widths for the first row are only about $1.2\times10^{-6}$ in model length units. Rounding a ray's location or averaging over a pixel can matter enormously.

## When two layers cancel

[resolution.py](resolution.py) uses 105 decimal digits for cancellation probes with $k=1,2,3,4,6$. It verifies the switch counts and annihilated moments, then halves $\delta$ from $2^{-22}$ to $2^{-23}$. On a quadratic clock the fitted exponents for terminal packets on a fixed grid were 2, 4, 6, 8 and 12. At an interior location the exponents agreed with $k$ within 0.000017. A ray aligned with the first terminal boundary gave exponent 1 throughout.

For $a=k=2$ let the two programs disagree on the last $1/1024$ of dose, with opposite labels on equal halves of the **squared** radial band. At the same budget of 64 positive sites plus four seed sites the peaks were

| Power $b$ | Maximum sampled A-length difference |
|---:|---:|
| 1 | 5.82103 × 10⁻¹¹ |
| 2 | 2.98899 × 10⁻⁸ |
| 3 | 1.87629 × 10⁻⁵ |

The cubic-to-uniform ratio of 322,329 is specific to this constructed pair. In a separate exhaustive comparison over all histories with at most two switches on 24 equal dose cells, $N=8$ plus four seed rays, the minimum differences were 0.002913, 0.014298 and 0.018829 respectively. Thus the latter gain on that finite set was about 6.46. The seven enumeration cases together covered 601,759 pair-design comparisons with up to three switches. The smallest ratio of measured separation to the predicted scale across these cases and all cell thresholds exceeded 0.15. Finite enumerations can miss continuous adversaries.

Finally the script builds the conservative logarithmic designs with $k=2$ for $\delta=2^{-16},2^{-32},2^{-64}$. The anchor counts were 16, 32, 64 at $a=4$ and 9, 12, 16 at $a=8$. Each anchor can cost many rays. Tagged packets were placed at dyadic depths between anchor groups. The code checks contrast using up to the first five deeper sites for each. The mathematical bounds allow arbitrary packet locations.
