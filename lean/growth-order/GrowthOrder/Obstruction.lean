import GrowthOrder.Doublet

/-! Necessary spacing for any grid detecting every equal-half doublet.
No assumed constants from a numerical fit. -/
noncomputable section
namespace GrowthOrder.Gaps

variable {a c C x z : ℝ}

def Acceptable (a c C : ℝ) : Prop :=
  1 ≤ C ∧ 2 * widthFactor a ≤ C ∧ 8*(widthFactor a)^4 ≤ c^2*C^3

theorem constants_exist (a : ℝ) (hc : 0 < c) : ∃ C, Acceptable a c C := by
  let C := max (max 1 (2*widthFactor a)) (8*(widthFactor a)^4/c^2)
  have hl : max 1 (2*widthFactor a) ≤ C := le_max_left _ _
  have ho : 1 ≤ C := (le_max_left _ _).trans hl
  have ht : 2*widthFactor a ≤ C := (le_max_right _ _).trans hl
  have hu : 8*(widthFactor a)^4/c^2 ≤ C := le_max_right _ _
  have hpow : C ≤ C^3 := by
    have h := pow_le_pow_right₀ ho (show (1:ℕ) ≤ 3 by decide)
    simpa using h
  have hbound := (div_le_iff₀ (by positivity : 0 < c^2)).mp (hu.trans hpow)
  exact ⟨C,ho,ht, by linarith only [hbound]⟩

theorem packet_gap (ha : 1 ≤ a) (hc : 0 < c) (hC : Acceptable a c C) (hx : 1 ≤ x)
    (hit : c ≤ doublet (widthAt a x) (z-x)) :
    x < z ∧ z ≤ x + C * x^(exponent a 2) := by
  obtain ⟨hm,hm'⟩ := width_bounds ha hx
  obtain ⟨hC1,hC2,hC3⟩ := hC
  have hx0 : 0 < x := by linarith
  have hC0 : 0 < C := by linarith
  have ha0 : 0 < a := by linarith
  have hr : (a-1)/a ≤ exponent a 2 := by
    unfold exponent
    rw [div_le_div_iff₀ ha0 (by positivity)]
    nlinarith
  have hz : x < z := by
    by_contra! h
    unfold doublet at hit
    rw [Real.sqrt_eq_zero_of_nonpos (by linarith : z-x ≤ 0),
        Real.sqrt_eq_zero_of_nonpos (by linarith : z-x-widthAt a x/2 ≤ 0),
        Real.sqrt_eq_zero_of_nonpos (by linarith : z-x-widthAt a x ≤ 0)] at hit
    simp at hit
    exact (not_le_of_gt hc) hit
  refine ⟨hz, ?_⟩
  by_cases hd : z-x ≤ 2*widthAt a x
  · have h := mul_le_mul hC2 (Real.rpow_le_rpow_of_exponent_le hx hr)
      (Real.rpow_nonneg hx0.le _) hC0.le
    linarith only [h,hd,hm']
  have hfar := far_doublet hm (le_of_not_ge hd) hc hit
  have he : (x^((a-1)/a))^4 = (x^(exponent a 2))^3 := by
    rw [← Real.rpow_mul_natCast hx0.le, ← Real.rpow_mul_natCast hx0.le]
    congr 1
    unfold exponent
    norm_num
    field_simp
    ring
  have hu := pow_le_pow_left₀ hm hm' 4
  rw [mul_pow, he] at hu
  have hgoal : c^2*(z-x)^3 ≤ c^2*(C*x^(exponent a 2))^3 := by
    rw [mul_pow]
    linarith only [hfar,hu,mul_le_mul_of_nonneg_right hC3
      (pow_nonneg (Real.rpow_nonneg hx0.le (exponent a 2)) 3)]
  by_contra! h
  have hlt : C*x^(exponent a 2) < z-x := by linarith
  have hs := pow_lt_pow_left₀ hlt (by positivity) (show (3:ℕ) ≠ 0 by decide)
  exact (not_le_of_gt (mul_lt_mul_of_pos_left hs (by positivity : 0 < c^2))) hgoal

/-- A sorted sequence g lists the samples, with a starting boundary at 1.
It can include artificial endpoints and repeat its final element indefinitely.
Only packets starting at these sites are needed for this lower bound. -/
theorem required_reach (ha : 1 ≤ a) (hc : 0 < c) (hC : Acceptable a c C)
    (g : ℕ → ℝ) (h0 : g 0 = 1) (hs : Monotone g)
    (detect : ∀ i, ∃ z : ℝ, (z ≤ g i ∨ g (i+1) ≤ z) ∧
        c ≤ doublet (widthAt a (g i)) (z-g i))
    (n : ℕ) : g n ≤ frontier C (exponent a 2) n := by
  apply (optimal_reach (zero_le_one.trans hC.1)
    (threshold ha (show (1:ℝ) ≤ 2 by norm_num)).1 n _).mp
  refine ⟨g, ⟨h0, ?_⟩, le_rfl⟩
  intro i
  obtain ⟨z,hz,h⟩ := detect i
  have hx : 1 ≤ g i := h0 ▸ hs (Nat.zero_le i)
  obtain ⟨hlo,hhi⟩ := packet_gap ha hc hC hx h
  exact ⟨hs (Nat.le_succ _), (hz.resolve_left (not_le_of_gt hlo)).trans hhi⟩

end GrowthOrder.Gaps
