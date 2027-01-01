import GrowthOrder.Scan

/-! End-to-end finite inequalities for the two-band scan. -/
noncomputable section
namespace GrowthOrder.Gaps

/-- The same detection threshold in both directions. C is independent of
the location, available depth and ray count. -/
theorem doublet_budget {a : ℝ} (ha : 1 ≤ a) :
    ∃ C : ℝ, 1 ≤ C ∧ ∀ (T : ℝ) (n : ℕ), 1 ≤ T → 0 < n →
      (T ≤ frontier 1 (exponent a 2) n → Scans n a T (1/64)) ∧
      (Scans n a T (1/64) → T ≤ (1+widthFactor a)*frontier C (exponent a 2) n) := by
  obtain ⟨C,hC⟩ := constants_exist a (show (0:ℝ) < 1/64 by norm_num)
  exact ⟨C,hC.1, fun _ _ ht hn => ⟨fun h => scan_sufficient ha hn h ht,
    scan_necessary ha (by norm_num) hC⟩⟩

private theorem cube_root_cube {x : ℝ} (hx : 0 ≤ x) :
    (x^(1/3:ℝ))^3 = x := by
  rw [← Real.rpow_mul_natCast hx]
  norm_num

/-- T is the total squared recording span in units of one terminal packet.
A quadratic clock gives T = δ⁻². The matching powers of n are explicit. -/
theorem quadratic_budget {T : ℝ} {n : ℕ} (ht : 1 ≤ T) (hn : 0 < n) :
    (T ≤ (1+(n:ℝ)/6)^3 → Scans n 2 T (1/64)) ∧
    (Scans n 2 T (1/64) → T ≤ 5*(1+(n:ℝ)*(256/3))^3) := by
  have hr : exponent 2 2 = 2/3 := by norm_num [exponent]
  have hpow : widthFactor 2 = 4 := by norm_num [widthFactor]
  have hC : Acceptable 2 (1/64) 256 := by norm_num [Acceptable,hpow]
  constructor
  · intro h
    apply scan_sufficient (by norm_num) hn _ ht
    rw [hr]
    have hl := (subcritical (C:=1) (r:=2/3) (by norm_num) (by norm_num) (by norm_num) n).1
    rw [show (1:ℝ)-2/3 = 1/3 by norm_num] at hl
    have hle : 1+(n:ℝ)/6 ≤ (frontier 1 (2/3) n)^(1/3:ℝ) := by linarith only [hl]
    have h3 := pow_le_pow_left₀ (by positivity) hle 3
    rw [cube_root_cube (zero_le_one.trans (frontier_ge zero_le_one _ _))] at h3
    exact h.trans h3
  · intro h
    have hnec := scan_necessary (by norm_num) (by norm_num) hC h
    rw [hr,hpow] at hnec
    have hu := (subcritical (C:=256) (r:=2/3) (by norm_num) (by norm_num) (by norm_num) n).2
    rw [show (1:ℝ)-2/3 = 1/3 by norm_num] at hu
    have hle : (frontier 256 (2/3) n)^(1/3:ℝ) ≤ 1+(n:ℝ)*(256/3) := by linarith only [hu]
    have hf : 0 ≤ frontier 256 (2/3) n := zero_le_one.trans (frontier_ge (by norm_num) _ _)
    have h3 := pow_le_pow_left₀ (Real.rpow_nonneg hf _) hle 3
    rw [cube_root_cube hf] at h3
    linarith only [h3,hnec]

/-- At the transition the reachable depth is exponential in the ray budget. -/
theorem quartic_budget {T : ℝ} {n : ℕ} (ht : 1 ≤ T) (hn : 0 < n) :
    (T ≤ 2^n → Scans n 4 T (1/64)) ∧
    (Scans n 4 T (1/64) → T ≤ 33*4097^n) := by
  have hr : exponent 4 2 = 1 := by norm_num [exponent]
  have hw : widthFactor 4 = 32 := by
    unfold widthFactor
    rw [show (4:ℝ)-1 = ((3:ℕ):ℝ) by norm_num, Real.rpow_natCast]
    norm_num
  have hC : Acceptable 4 (1/64) 4096 := by norm_num [Acceptable,hw]
  constructor
  · intro h
    apply scan_sufficient (by norm_num) hn _ ht
    rw [hr, critical]
    norm_num
    exact h
  · intro h
    have hnec := scan_necessary (by norm_num) (by norm_num) hC h
    rw [hw,hr,critical] at hnec
    norm_num at hnec
    exact hnec

end GrowthOrder.Gaps
