import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-!
The observation is half the extra A chord of a terminal spherical shell.
Y is the squared rim radius, P the squared impact parameter, and m the
difference of squared radii. Real.sqrt is zero on nonpositive arguments.
-/
noncomputable section
namespace GrowthOrder

def signal (m Y P : ℝ) : ℝ :=
  Real.sqrt (Y - P) - Real.sqrt (Y - P - m)

def farDepth (m t : ℝ) : ℝ := ((m + t ^ 2) / (2 * t)) ^ 2
def span (m t : ℝ) : ℝ := farDepth m t - t ^ 2

variable {m Y P t : ℝ}

theorem signal_nonneg (hm : 0 ≤ m) : 0 ≤ signal m Y P :=
  sub_nonneg.mpr (Real.sqrt_le_sqrt (by linarith))

theorem signal_at_tangent (m Y : ℝ) : signal m Y (Y - m) = Real.sqrt m := by
  simp [signal]

theorem signal_le_peak (hm : 0 ≤ m) : signal m Y P ≤ Real.sqrt m := by
  unfold signal
  rw [sub_le_iff_le_add, Real.sqrt_le_iff]
  refine ⟨by positivity, ?_⟩
  have h : Y - P - m ≤ Real.sqrt (Y - P - m) ^ 2 :=
    (Real.sqrt_le_iff.mp (le_refl (Real.sqrt (Y - P - m)))).2
  nlinarith [Real.sq_sqrt hm, mul_nonneg (Real.sqrt_nonneg m) (Real.sqrt_nonneg (Y-P-m))]

/-- Exact threshold set, including the portions inside the hole, in the shell
and outside the stone. No rational approximation to a ray is assumed. -/
theorem visible_iff (hm : 0 ≤ m) (ht : 0 < t) :
    t ≤ signal m Y P ↔ P + t ^ 2 ≤ Y ∧ Y ≤ P + farDepth m t := by
  have hpos : 0 < 2*t := by positivity
  have hratio : 0 ≤ (m + t^2) / (2*t) := by positivity
  have hfar : Y - P ≤ farDepth m t ↔ Real.sqrt (Y-P) * (2*t) ≤ m + t^2 := by
    rw [← le_div_iff₀ hpos, Real.sqrt_le_iff, and_iff_right hratio]
    rfl
  have hswap : t ≤ signal m Y P ↔ Real.sqrt (Y-P-m) ≤ Real.sqrt (Y-P) - t := by
    unfold signal
    constructor <;> intro h <;> linarith
  rw [hswap, Real.sqrt_le_iff, sub_nonneg, Real.le_sqrt' ht]
  constructor
  · rintro ⟨hlo, hhi⟩
    have hs := Real.sq_sqrt (show 0 ≤ Y-P by nlinarith)
    have hu := hfar.mpr (by nlinarith)
    exact ⟨by linarith, by linarith⟩
  · rintro ⟨hlo, hhi⟩
    have hs := Real.sq_sqrt (show 0 ≤ Y-P by nlinarith)
    have hu := hfar.mp (by linarith)
    exact ⟨by linarith, by nlinarith⟩

theorem span_nonneg (ht : 0 < t) (h : t ^ 2 ≤ m) : 0 ≤ span m t := by
  have hm : 0 ≤ m := by nlinarith
  have hpeak : t ≤ signal m m (m-m) := by
    rw [signal_at_tangent, Real.le_sqrt' ht]
    exact h
  have hv := (visible_iff hm ht).mp hpeak
  unfold span
  linarith [hv.2]

end GrowthOrder
