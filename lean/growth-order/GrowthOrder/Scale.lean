import GrowthOrder.Layout

noncomputable section
namespace GrowthOrder.Layers
open Gaps

variable {k : ℕ} {a x y z θ h ε m : ℝ}

theorem near_scale (ha : 1 ≤ a) (hk : 0 < k) (hy : 1 ≤ y)
    (hl : y ≤ z) (hh : z ≤ y+y^exponent a k) :
    z-y ≤ span a k z ∧ span a k z ≤ 2*y^exponent a k := by
  let r := exponent a k
  have hy0 := zero_le_one.trans hy
  have hr : 0 ≤ r := (exps ha hk).1.trans (exps ha hk).2.2
  constructor
  · exact le_min (sub_le_self z hy0)
      ((by linarith only [hh] : z-y ≤ y^exponent a k).trans
        (Real.rpow_le_rpow hy0 hl hr))
  by_cases h1 : 1 ≤ r
  · have hb := Real.rpow_le_rpow_of_exponent_le hy h1
    rw [Real.rpow_one] at hb
    exact (min_le_left _ _).trans (by unfold r at hb; linarith only [hb,hh])
  have h1' := le_of_not_ge h1
  have hb := Real.rpow_le_rpow_of_exponent_le hy h1'
  rw [Real.rpow_one] at hb
  have hu : z ≤ 2*y := by unfold r at hb; linarith only [hb,hh]
  have hm := Real.rpow_le_rpow (hy0.trans hl) hu hr
  rw [Real.mul_rpow (by norm_num : (0:ℝ) ≤ 2) hy0] at hm
  have hc := Real.rpow_le_rpow_of_exponent_le (by norm_num : (1:ℝ) ≤ 2) h1'
  rw [Real.rpow_one] at hc
  exact (min_le_right _ _).trans (hm.trans
    (mul_le_mul_of_nonneg_right hc (Real.rpow_nonneg hy0 _)))

/-- The two powers meet here. The normalized interval may be small, but
the square-root gain from returning to physical units compensates exactly. -/
theorem compensate (ha : 1 ≤ a) (hk : 0 < k) (hy : 1 ≤ y)
    (he : 0 < ε) (hh : 0 < h) (hh' : h ≤ 2*y^exponent a k)
    (hm : ε*y^loss a ≤ m) :
    (ε/8)^k ≤ Real.sqrt h * (m/(4*h))^k := by
  have hy0 := zero_le_one.trans hy
  have hm0 := (mul_nonneg he.le (Real.rpow_nonneg hy0 (loss a))).trans hm
  have h1 := pow_le_pow_left₀ hh.le hh' (2*k-1)
  rw [mul_pow,balance ha hk hy0] at h1
  have h2 : ε^(2*k) * h^(2*k-1) ≤ (2*m)^(2*k) := by
    have htwo := pow_le_pow_right₀ (by norm_num : (1:ℝ) ≤ 2)
      (by omega : 2*k-1 ≤ 2*k)
    have hv := h1.trans (mul_le_mul_of_nonneg_right htwo
      (pow_nonneg (Real.rpow_nonneg hy0 _) _))
    refine (mul_le_mul_of_nonneg_left hv (pow_nonneg he.le _)).trans ?_
    rw [mul_left_comm,← mul_pow,← mul_pow]
    exact pow_le_pow_left₀ (by positivity) (mul_le_mul_of_nonneg_left hm (by norm_num)) _
  have h3 : (ε*h)^k ≤ Real.sqrt h * (2*m)^k := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [mul_pow (Real.sqrt h), Real.sq_sqrt hh.le,← pow_mul,← pow_mul,
        Nat.mul_comm k 2, mul_pow]
    have ht := mul_le_mul_of_nonneg_left h2 hh.le
    rwa [mul_left_comm h,← pow_succ', Nat.sub_add_cancel (by omega : 1 ≤ 2*k)] at ht
  rw [div_pow,div_pow,← mul_div_assoc,div_le_div_iff₀ (by positivity) (by positivity),
    ← mul_pow,mul_assoc,← mul_pow,show m*8 = 2*m*4 by ring,
    show ε*(4*h) = (ε*h)*4 by ring,mul_pow (ε*h),mul_pow (2*m), ← mul_assoc]
  exact mul_le_mul_of_nonneg_right h3 (by positivity)

def unitSignal (k : ℕ) (θ ε : ℝ) :=
  min (Real.sqrt θ * (1/32)^k) ((ε/8)^k)

theorem scaled (ha : 1 ≤ a) (hk : 0 < k) (hy : 1 ≤ y)
    (he : 0 < ε) (hθ : 0 < θ) (hh : θ ≤ h) (hh' : h ≤ 2*y^exponent a k)
    (hm : ε*y^loss a ≤ m) :
    unitSignal k θ ε ≤ Real.sqrt h * (min (1/32) (m/(4*h)))^k := by
  rcases le_total (1/32) (m/(4*h)) with hl|hl
  · rw [min_eq_left hl]
    exact (min_le_left _ _).trans
      (mul_le_mul_of_nonneg_right (Real.sqrt_le_sqrt hh) (by positivity))
  rw [min_eq_right hl]
  exact (min_le_right _ _).trans (compensate ha hk hy he (hθ.trans_le hh) hh' hm)

end GrowthOrder.Layers
