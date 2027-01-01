import GrowthOrder.Cover
import Mathlib.Tactic.FieldSimp

/-! Relative contrast when neither the rim nor the thickness is known exactly. -/
noncomputable section
namespace GrowthOrder

def factor (c : ℝ) := ((1 + c^2) / (2*c))^2

variable {c m Y P a b L H e : ℝ}

/-- At relative contrast c the detection interval scales linearly in squared width. -/
theorem relative_iff (hc : 0 < c) (hm : 0 < m) :
    c * Real.sqrt m ≤ signal m Y P ↔
      P + c^2*m ≤ Y ∧ Y ≤ P + factor c*m := by
  have hr : 0 < Real.sqrt m := Real.sqrt_pos.mpr hm
  have h : farDepth m (c * Real.sqrt m) = factor c*m := by
    unfold farDepth factor
    simp only [div_pow, mul_pow, Real.sq_sqrt hm.le]
    field_simp
    ring
  rw [visible_iff hm.le (mul_pos hc hr), h, mul_pow, Real.sq_sqrt hm.le]

/-- No width is reported. The same ray must work for every compatible width,
including one chosen adversely after the radius measurement. -/
def OneRay (a b c L H e : ℝ) : Prop :=
  ∃ p : ℝ → ℝ, (∀ z, 0 ≤ p z) ∧ ∀ z Y m : ℝ,
    L ≤ Y → Y ≤ H → |z-Y| ≤ e → a ≤ m → m ≤ b →
    c * Real.sqrt m ≤ signal m Y (p z)

/-- Exact robustness frontier. Narrow and wide shells control opposite edges
of the admissible depth interval. The subtraction can be negative. -/
theorem oneRay_iff (ha : 0 < a) (hab : a ≤ b) (hc : 0 < c) (hc' : c ≤ 1)
    (hL : b ≤ L) (hH : L ≤ H) (he : 0 ≤ e) :
    OneRay a b c L H e ↔ min (H-L) (2*e) ≤ factor c*a - c^2*b := by
  have hb := ha.trans_le hab
  have hf : 0 ≤ factor c := sq_nonneg _
  constructor
  · rintro ⟨p, -, hp⟩
    let w := min (H-L) (2*e)
    have hw : 0 ≤ w := le_min (sub_nonneg.mpr hH) (by positivity)
    have hw' : w ≤ 2*e := min_le_right _ _
    have hw'' : w ≤ H-L := min_le_left _ _
    have thick := ((relative_iff hc hb).mp
      (hp (L+e) L b le_rfl hH (by rw [abs_le]; constructor <;> linarith) hab le_rfl)).1
    have thin := ((relative_iff hc ha).mp
      (hp (L+e) (L+w) a (by linarith) (by linarith)
        (by rw [abs_le]; constructor <;> linarith) le_rfl hab)).2
    change w ≤ _
    linarith
  · intro bound
    refine ⟨fun z => max L (z-e) - c^2*b, ?_, ?_⟩
    · intro z
      apply sub_nonneg.mpr
      have hc2 : c^2 ≤ 1 := by nlinarith
      have hcb := mul_le_mul_of_nonneg_right hc2 hb.le
      linarith [le_max_left L (z-e)]
    · intro z Y m hl hu hz hma hmb
      obtain ⟨hlo,hhi⟩ := abs_le.mp hz
      have hmin : max L (z-e) ≤ Y := max_le hl (by linarith)
      have hw : Y - max L (z-e) ≤ min (H-L) (2*e) := by
        apply le_min
        · exact sub_le_sub hu (le_max_left _ _)
        · linarith [le_max_right L (z-e)]
      dsimp only
      apply (relative_iff hc (ha.trans_le hma)).mpr
      constructor
      · linarith only [hmin, mul_le_mul_of_nonneg_left hmb (sq_nonneg c)]
      · linarith only [bound, hw, mul_le_mul_of_nonneg_left hma hf]

/-- Separation certificate for distinct squared radii and possibly unequal widths.
A fixed ray can serve only one if their detection intervals are disjoint. -/
theorem fixed_misses {n : ℕ} {g : ℝ} (r w : Fin (n+1) → ℝ)
    (hc : 0 < c) (hsmall : factor c * b < g)
    (hw : ∀ i, 0 < w i ∧ w i ≤ b)
    (hg : ∀ i j, i < j → g ≤ r j - r i)
    (P : Fin n → ℝ) :
    ∃ i, ∀ j, signal (w i) (r i) (P j) < c * Real.sqrt (w i) := by
  apply missed r w (fun i => c * Real.sqrt (w i)) _ P
  intro i j hij p hi hj
  have hleft := ((relative_iff hc (hw i).1).mp hi).1
  have hright := ((relative_iff hc (hw j).1).mp hj).2
  have hf : 0 ≤ factor c := sq_nonneg _
  linarith [hg i j hij, mul_nonneg (sq_nonneg c) (hw i).1.le,
    mul_le_mul_of_nonneg_left (hw j).2 hf]

end GrowthOrder
