import GrowthOrder.Optimal

/-! Closed form of the optimal reach and an exact finite separation. -/
noncomputable section
namespace GrowthOrder

def stride (a c : ℝ) := (factor c - c^2)*a
def ratio (c : ℝ) := factor c / c^2

variable {a b c L H e d x : ℝ} {r s n : ℕ}

private theorem linear_reach (ha : 0 < a) (hc : 0 < c) (hc' : c ≤ 1)
    (h : (r:ℝ)*stride a c ≤ d + stride a c) :
    (step a c)^[r] (c^2*a-d) = c^2*a-d + (r:ℝ)*stride a c := by
  have hw : 0 ≤ stride a c := mul_nonneg (sub_nonneg.mpr (factor_ge hc hc')) ha.le
  induction r with
  | zero => simp
  | succ r ih =>
    rw [Nat.cast_succ, add_mul, one_mul] at h
    have hdiv : (c^2*a-d+(r:ℝ)*stride a c)/c^2 ≤ a := by
      apply (div_le_iff₀ (by positivity : 0 < c^2)).mpr
      linarith only [h]
    rw [Function.iterate_succ_apply', ih (by linarith only [h,hw]), step,
      max_eq_left hdiv, Nat.cast_succ]
    unfold stride
    ring

private theorem geometric_reach (hc : 0 < c) (h : c^2*a ≤ x) :
    step a c x = ratio c*x := by
  have hdiv : a ≤ x/c^2 := by
    apply (le_div_iff₀ (by positivity : 0 < c^2)).mpr
    linarith only [h]
  rw [step, max_eq_right hdiv, ratio]
  field_simp
  ring

/-- Choose r at the first crossing of d by integer multiples of the stride.
The first r increments are additive. Each subsequent increment is multiplicative. -/
theorem reach_formula (ha : 0 < a) (hc : 0 < c) (hc' : c ≤ 1)
    (hlo : d ≤ (r:ℝ)*stride a c) (hhi : (r:ℝ)*stride a c ≤ d + stride a c) (s : ℕ) :
    (step a c)^[r+s] (c^2*a-d) =
      ratio c ^ s * (c^2*a-d + (r:ℝ)*stride a c) := by
  rw [Nat.add_comm, Function.iterate_add_apply, linear_reach ha hc hc' hhi]
  let y := c^2*a-d + (r:ℝ)*stride a c
  have hy : c^2*a ≤ y := by unfold y; linarith only [hlo]
  have hmono (t : ℕ) : c^2*a ≤ (step a c)^[t] y := by
    induction t with
    | zero => exact hy
    | succ t ih =>
      rw [Function.iterate_succ_apply']
      exact ih.trans (le_add_of_nonneg_right (mul_nonneg
        (sub_nonneg.mpr (factor_ge hc hc')) (ha.le.trans (le_max_left _ _))))
  change (step a c)^[s] y = ratio c ^ s * y
  induction s with
  | zero => simp
  | succ s ih =>
    rw [Function.iterate_succ_apply', geometric_reach hc (hmono s), ih, pow_succ]
    ring

/-- Perfect calibration leaves only multiplicative uncertainty in the band width. -/
theorem known_rim_iff (hn : 0 < n) (ha : 0 < a) (hab : a ≤ b)
    (hc : 0 < c) (hc' : c ≤ 1) (hL : b ≤ L) (hH : L ≤ H) :
    Robust n a b c L H 0 ↔ b ≤ ratio c ^ n * a := by
  rw [robust_iff hn ha hab hc hc' hL hH le_rfl]
  have hw : 0 ≤ stride a c := mul_nonneg (sub_nonneg.mpr (factor_ge hc hc')) ha.le
  have hd : min (H-L) (2*(0:ℝ)) = 0 := by
    rw [mul_zero, min_eq_right (sub_nonneg.mpr hH)]
  have hf := reach_formula (d := 0) (r := 0) ha hc hc' (by simp) (by simpa using hw) n
  simp only [Nat.zero_add, Nat.cast_zero, zero_mul, add_zero] at hf
  rw [hd, hf, sub_zero, show ratio c ^ n * (c^2*a) = c^2*(ratio c ^ n*a) by ring]
  exact ⟨fun h => le_of_mul_le_mul_left h (by positivity),
    fun h => mul_le_mul_of_nonneg_left h (sq_nonneg _)⟩

def Blind (n : ℕ) (a b c L H : ℝ) : Prop :=
  ∃ P : Fin n → ℝ, (∀ i, 0 ≤ P i) ∧
    ∀ Y m : ℝ, L ≤ Y → Y ≤ H → a ≤ m → m ≤ b →
      ∃ i, c * Real.sqrt m ≤ signal m Y (P i)

theorem blind_iff (h : H-L ≤ 2*e) : Blind n a b c L H ↔ Robust n a b c L H e := by
  constructor
  · rintro ⟨p,hp,hits⟩
    exact ⟨fun _ => p, fun _ => hp, fun _ Y m l u _ => hits Y m l u⟩
  · rintro ⟨p,hp,hits⟩
    exact ⟨p (L+e), hp _, fun Y m l u => hits _ _ _ l u
      (abs_le.mpr ⟨by linarith, by linarith⟩)⟩

/-- A concrete 100-fold thickness range. The same guarantee takes exactly
three guided rays or 67 fixed rays. The report contains no width information. -/
theorem three_vs_sixty_seven :
    (Robust 3 1 100 (1/2) 100 184 0 ∧ ¬ Robust 2 1 100 (1/2) 100 184 0) ∧
    (Blind 67 1 100 (1/2) 100 184 ∧ ¬ Blind 66 1 100 (1/2) 100 184) := by
  have hcal (n : ℕ) (hn : 0 < n) :=
    known_rim_iff (a:=1) (b:=100) (c:=1/2) (L:=100) (H:=184)
      hn (by norm_num) (by norm_num) (by norm_num) (by norm_num) le_rfl (by norm_num)
  have hblind (s : ℕ) : Blind (64+s) 1 100 (1/2) 100 184 ↔
      (1/2:ℝ)^2 * 100 ≤ ratio (1/2)^s * ((1/2)^2 * 1 - 84 + (64:ℝ)*stride 1 (1/2)) := by
    rw [blind_iff (e:=42) (by norm_num), robust_iff (by omega) (by norm_num)
        (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)]
    rw [show min ((184:ℝ)-100) (2*42) = 84 by norm_num]
    rw [reach_formula (r:=64) (by norm_num) (by norm_num) (by norm_num)
      (by norm_num [stride,factor]) (by norm_num [stride,factor]) s]
    norm_num
  rw [hcal 3 (by decide), hcal 2 (by decide)]
  change _ ∧ (Blind (64+3) _ _ _ _ _ ∧ ¬ Blind (64+2) _ _ _ _ _)
  rw [hblind 3, hblind 2]
  norm_num [stride,ratio,factor]

end GrowthOrder
