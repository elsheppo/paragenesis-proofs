# Growth while both reagents are present

The first test of the [block certificate](ACTIVE_BOUND.md) answered a smaller question than the one we set. We can skip intermediate updates **while mineral accumulates unevenly in 3D**, even when both reactants have been present since the first step. The position of the first shortcut limited its savings to a few percent. [A second test](ENDURING_PROTOCOL.md) separates sustained supply and frequent bath replacement.

## First prospective comparison

The ten [programs](examples/skip/active_blind.rs) were committed at 675df17. The [method lock](evidence/active_lock.sha256) at d4debea preceded disclosure at f0e3b76. The [score](evidence/active_blind.tsv) covers 30 case/mesh pairs, 108 exposures and 8,208 readings per method. We checked raw per-pulse results against a [separate dense calculation](scripts/skip_active.cu) in the [L4 record](evidence/active_blind.dat). Selecting the largest absolute discrepancy puts all signed exchanges, shut ports, inventory means and scaled solid change under the same tolerance 0.01. The independent Rust comparison covers sides 16 and 32 in [a separate table](evidence/active_cpu.tsv).

| Side | Direct steps replaced | Net work saved | Elapsed speed ratio | Largest error | Full retries |
|---|---:|---:|---:|---:|---:|
| 16 | 0% | −1.79% | 1.000× | 2.3 × 10⁻¹⁶ | 0 |
| 32 | 10.43% | −1.44% | 1.000× | 6.73 × 10⁻⁶ | 1 |
| 64 | 10.44% | 2.51% | 1.033× | 1.60 × 10⁻⁶ | 1 |
| All | 10.43% | **2.38%** | **1.031×** | 6.73 × 10⁻⁶ | 2 |

The largest reported analytical allowance was below 0.00256. Peak measured balance residual was below 2.7 × 10⁻¹⁵. Numerical observations use binary64. The proof concerns exact arithmetic. A rejection charges the attempted shortcut and the direct recovery. A schedule executed directly incurs setup even when no attempt is made.

With guardrails disabled, the same family of proposals throughout the whole experiment saved **61.17%** and ran **4.407×** faster. Its largest error was 0.000383. These are observations on these inputs only. A variant taking longer steps can cross 0.01. We cannot give the unguarded method credit for a proof it never performed.

## How the shortcut works

Write f=F−I for the **discrete** split increment. For a block of k≥2 steps, let s=⌈√(3.2k)⌉ and w=1+2/s². For scalar f(x)=λx the [stage recurrence](examples/active/stage.rs) gives
\[
 1+b_s[T_s(w+d\lambda)-T_s(w)],\quad
 d=(k-1)T_s'(w)/T_s''(w),\quad
 b_j=(1+dT_j''(w)/T_j'(w))/(dT_j'(w)).
\]
Evaluate T and its first two derivatives by differentiating the three-term Chebyshev recurrence. The first two nonconstant coefficients match those of (1+λ)ᵏ. For a differentiable nonlinear increment scaled by a parameter, the terms of degrees one and two are kf and k(k−1)f′f/2. Internal clipping or switching branches can break that expansion. The proposal needs no promise of stability, accuracy, or differentiability for the subsequent check.

Each step of the [monitor](examples/active/tube.rs) covers a whole block. Compute the two endpoint increments and draw a quadratic virtual path through them. A bound on the error in face transport includes the effect of changing permeability. A small matrix inequality at every cell then accounts for precipitation or dissolution changing both liquids and the solid. If the worst resulting discrepancy would invalidate the assumed envelope, try a larger envelope or fall back. The [first unclosed trial](evidence/active_test1.txt) is preserved as a failure, including errors that exceeded their assumed radius.

The [public development score](evidence/active_development.tsv) used a T4 and included eight 64³ runs. We saved 4.57% on those runs. The L4 blind result is smaller. Its cutoff allowed at most 16,783 out of 144,767 steps at side 64 even with free, flawless prediction. The next question is how far forward chemistry can be checked before the gradients and bath replacements make the bound too expensive.
