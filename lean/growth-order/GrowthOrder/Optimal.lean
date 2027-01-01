import GrowthOrder.Intervals

/-!
Rays for a terminal shell whose squared thickness may be anywhere in [a,b].
The detector gets only the noisy squared-radius report z. In particular,
it may not choose a different design after learning the actual width.
-/
noncomputable section
namespace GrowthOrder

def Robust (n : ℕ) (a b c L H e : ℝ) : Prop :=
  ∃ P : ℝ → Fin n → ℝ, (∀ z i, 0 ≤ P z i) ∧
    ∀ z Y m : ℝ, L ≤ Y → Y ≤ H → |z-Y| ≤ e → a ≤ m → m ≤ b →
      ∃ i, c * Real.sqrt m ≤ signal m Y (P z i)

/-- The increase in reach is constant until x passes c²a, then proportional to x. -/
def step (a c x : ℝ) := x + (factor c - c^2) * max a (x/c^2)

variable {n : ℕ} {a b c L H e : ℝ}

theorem factor_ge (hc : 0 < c) (hc' : c ≤ 1) : c^2 ≤ factor c := by
  have h : c ≤ (1+c^2)/(2*c) := by
    apply (le_div_iff₀ (by positivity : 0 < 2*c)).mpr
    nlinarith
  exact pow_le_pow_left₀ hc.le h 2

theorem step_mono (a : ℝ) (hc : 0 < c) (hc' : c ≤ 1) : Monotone (step a c) := by
  intro x y h
  exact add_le_add h (mul_le_mul_of_nonneg_left
    (max_le_max le_rfl (div_le_div_of_nonneg_right h (sq_nonneg c)))
    (sub_nonneg.mpr (factor_ge hc hc')))

theorem step_continuous (a c : ℝ) : Continuous (step a c) :=
  continuous_id.add (continuous_const.mul (continuous_const.max (continuous_id.div_const _)))

/-- Explicit design. The index starts at zero, so the first point takes one step. -/
def offset (a b c L H e z : ℝ) (i : ℕ) :=
  max L (z-e) - min (c^2*b) ((step a c)^[i+1] (c^2*a - min (H-L) (2*e)))

/-- Sharp for one switched terminal shell, including unknown thickness and
bounded report error. Every ray is chosen in advance given the report.
The result includes all choices of adversarial real widths and rim locations. -/
theorem robust_iff (hn : 0 < n) (ha : 0 < a) (hab : a ≤ b)
    (hc : 0 < c) (hc' : c ≤ 1) (hL : b ≤ L) (hH : L ≤ H) (he : 0 ≤ e) :
    Robust n a b c L H e ↔
      c^2*b ≤ (step a c)^[n] (c^2*a - min (H-L) (2*e)) := by
  let d := min (H-L) (2*e)
  have hd : 0 ≤ d := le_min (sub_nonneg.mpr hH) (by positivity)
  have hd1 : d ≤ H-L := min_le_left _ _
  have hd2 : d ≤ 2*e := min_le_right _ _
  have hq : 0 < c^2 := by positivity
  have hcoef : 0 ≤ factor c - c^2 := sub_nonneg.mpr (factor_ge hc hc')
  constructor
  · rintro ⟨P, -, hit⟩
    have hadv (x : ℝ) : x ≤ step a c x :=
      le_add_of_nonneg_right (mul_nonneg hcoef (ha.le.trans (le_max_left _ _)))
    have hl : c^2*a - d ≤ c^2*b :=
      (sub_le_self _ hd).trans (mul_le_mul_of_nonneg_left hab hq.le)
    -- A single report leaves the entire worst-case interval possible.
    apply reach_bound (step_continuous a c) hadv hl (fun i => L - P (L+e) i)
    intro x hx hx'
    let m := max a (x/c^2)
    have hma : a ≤ m := le_max_left _ _
    have hmb : m ≤ b := max_le hab ((div_le_iff₀ hq).mpr (by linarith only [hx']))
    have hmx : x ≤ c^2*m := by
      have h := (div_le_iff₀ hq).mp (show x/c^2 ≤ m from le_max_right _ _)
      linarith only [h]
    have hmd : c^2*m ≤ x+d := by
      have h : m ≤ (x+d)/c^2 := by
        apply max_le
        · apply (le_div_iff₀ hq).mpr
          linarith only [hx]
        · exact div_le_div_of_nonneg_right (by linarith only [hd]) hq.le
      linarith only [(le_div_iff₀ hq).mp h]
    let Y := L + c^2*m - x
    have hyl : L ≤ Y := by unfold Y; linarith only [hmx]
    have hyu : Y ≤ L+d := by unfold Y; linarith only [hmd]
    obtain ⟨i,hi⟩ := hit (L+e) Y m hyl (by linarith only [hyu, hd1])
      (abs_le.mpr ⟨by linarith only [hyu,hd2], by linarith only [hyl]⟩) hma hmb
    obtain ⟨h1,h2⟩ := (relative_iff hc (ha.trans_le hma)).mp hi
    refine ⟨i, ?_, ?_⟩
    · change x ≤ L - P (L+e) i
      unfold Y at h1
      linarith only [h1]
    · change L - P (L+e) i ≤ x + (factor c - c^2)*m
      unfold Y at h2
      linarith only [h2]
  · intro hreach
    refine ⟨fun z i => offset a b c L H e z i.val, ?_, ?_⟩
    · intro z i
      apply sub_nonneg.mpr
      have hcb : c^2*b ≤ b := by
        have hq' : c^2 ≤ 1 := by nlinarith
        simpa using mul_le_mul_of_nonneg_right hq' (ha.le.trans hab)
      exact (min_le_left _ _).trans (hcb.trans (hL.trans (le_max_left _ _)))
    · intro z Y m hyl hyu hz hma hmb
      let u := max L (z-e)
      obtain ⟨hlo,hhi⟩ := abs_le.mp hz
      have hu : u ≤ Y := max_le hyl (by linarith only [hhi])
      have hu' : Y-u ≤ d := by
        apply le_min
        · exact sub_le_sub hyu (le_max_left _ _)
        · unfold u
          linarith only [le_max_right L (z-e), hlo]
      let x := c^2*m - (Y-u)
      have hx : c^2*a-d ≤ x := sub_le_sub (mul_le_mul_of_nonneg_left hma hq.le) hu'
      have hx' : x ≤ c^2*b := (sub_le_self _ (sub_nonneg.mpr hu)).trans
        (mul_le_mul_of_nonneg_left hmb hq.le)
      obtain ⟨i,hi,hj⟩ := greedy_hit (step_mono a hc hc') hn hreach x hx hx'
      let q := min (c^2*b) ((step a c)^[i.val+1] (c^2*a - d))
      have hqm : max a (x/c^2) ≤ m := by
        apply max_le hma
        apply (div_le_iff₀ hq).mpr
        unfold x
        linarith only [hu]
      have hbnd : q ≤ x + (factor c - c^2)*m :=
        hj.trans (add_le_add (le_refl x) (mul_le_mul_of_nonneg_left hqm hcoef))
      refine ⟨i, (relative_iff hc (ha.trans_le hma)).mpr ?_⟩
      change u - q + c^2*m ≤ Y ∧ Y ≤ u - q + factor c*m
      change x ≤ q at hi
      unfold x at hi hbnd
      constructor <;> linarith only [hi, hbnd]

end GrowthOrder
