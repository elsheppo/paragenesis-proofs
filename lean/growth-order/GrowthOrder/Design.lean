import GrowthOrder.Reveal

/-! Finite, two-sided design bounds from the actual signed chord model.
The design depends on the known clock, resolution and seed, never on the
locations, widths, signs or readings of the hidden layers. -/
noncomputable section
namespace GrowthOrder.Layers
open Gaps

def budget (n k : ℕ) := (n*(k+2)+1)*(3^k+1)

abbrev Site (n k : ℕ) := Option (Fin n × Fin (k+2)) × Fin (3^k+1)

def anchor (a T : ℝ) (k j : ℕ) :=
  min T (frontier 1 (exponent a k) (j+1))

def position (a T ρ : ℝ) {n k : ℕ} (s : Site n k) : ℝ :=
  match s.1 with
  | none => T + stride k ρ*T*grid k s.2.val
  | some (q,j) =>
    let z := anchor a T k q.val
    let h := stride k ρ * span a k z
    left z h j.val + h*grid k s.2.val

variable {a T ρ c : ℝ} {n k : ℕ}

theorem legal (ha : 1 ≤ a) (hk : 0 < k) (hr : 0 < ρ) (ht : 1 ≤ T) (s : Site n k) :
    0 ≤ position a T ρ s ∧ position a T ρ s ≤ (1+ρ)*T := by
  obtain ⟨o,i⟩ := s
  have hi : i.val ≤ 3^k := Nat.le_of_lt_succ i.isLt
  obtain ⟨hl,hu⟩ := grid_in _ hi
  have hT := zero_lt_one.trans_le ht
  obtain ⟨hp,_,hm⟩ := stride_bounds k hr
  have hg : 0 ≤ grid k i.val := by linarith
  cases o with
  | none =>
    change 0 ≤ T + stride k ρ*T*grid k i.val ∧ T + stride k ρ*T*grid k i.val ≤ _
    have h2 : 2*stride k ρ ≤ ρ := by
      refine le_trans ?_ (hm.trans (min_le_right _ _))
      exact mul_le_mul_of_nonneg_right (by linarith [Nat.cast_nonneg (α:=ℝ) k]) hp.le
    exact ⟨by positivity,by linarith only [mul_le_mul_of_nonneg_right h2 hT.le,
      mul_le_mul_of_nonneg_left hu (mul_nonneg hp.le hT.le)]⟩
  | some q =>
    obtain ⟨v,j⟩ := q
    let z := anchor a T k v.val
    let h := stride k ρ * span a k z
    have hz : 1 ≤ z := le_min ht (frontier_ge zero_le_one _ _)
    have hh : 0 < h := mul_pos hp (zero_lt_one.trans_le (span_bounds ha hk hz).1)
    obtain ⟨hlo,_,hup⟩ := layout hz hr (min_le_left _ _) rfl (rfl : h = _) ha hk j.isLt
    change 0 ≤ left z h j.val + h*grid k i.val ∧ left z h j.val + h*grid k i.val ≤ _
    exact ⟨add_nonneg ((zero_le_one.trans hz).trans hlo) (mul_nonneg hh.le hg),
      by linarith only [hup,mul_le_mul_of_nonneg_left hu hh.le]⟩

theorem works (ha : 1 ≤ a) (hk : 0 < k) (hr : 0 < ρ) (ht : 1 ≤ T)
    (hn : 0 < n) (reach : T ≤ frontier 1 (exponent a k) n)
    {bs : List Band} (prof : Profile k a T bs) :
    ∃ s : Site n k, thresholdC a (stride k ρ) k ≤ |read bs (position a T ρ s)| := by
  obtain ⟨hp,hu,_⟩ := stride_bounds k hr
  by_cases thin : Thin bs T
  · obtain ⟨b,choice⟩ := target ha hk prof (stride k ρ)
    let y := max 1 b.hi
    have hy : 1 ≤ y := le_max_left _ _
    have hy' : y ≤ T := max_le ht (prof.good _ choice.mem).2.2.1
    have hr0 := (exps ha hk).1.trans (exps ha hk).2.2
    rw [← next_iter zero_le_one] at reach
    obtain ⟨q,hq,hq'⟩ := greedy_hit (next_mono zero_le_one hr0) hn reach y hy hy'
    rw [next_iter zero_le_one] at hq
    rw [next_iter zero_le_one,stepAt,max_eq_right hy,one_mul] at hq'
    obtain ⟨j,hj,i,hi,hit⟩ := reveal ha hk prof rfl hr (min_le_left _ _)
      choice thin hq hq'
    exact ⟨(some (q,⟨j,hj⟩),⟨i,Nat.lt_succ_of_le hi⟩),hit⟩
  obtain ⟨i,hi,hit⟩ := seed hk prof ht hp hu thin
  exact ⟨(none,⟨i,Nat.lt_succ_of_le hi⟩),hit⟩

theorem sufficient (ha : 1 ≤ a) (hk : 0 < k) (hr : 0 < ρ) (ht : 1 ≤ T)
    (hn : 0 < n) (reach : T ≤ frontier 1 (exponent a k) n)
    (hc : c ≤ thresholdC a (stride k ρ) k) (family : Class k a T) :
    Scans family (budget n k) ρ c := by
  let e : Site n k ≃ Fin (budget n k) := Fintype.equivFinOfCardEq
    (by simp [Site,budget,Fintype.card_prod,Fintype.card_option])
  refine ⟨fun i => position a T ρ (e.symm i),fun i => legal ha hk hr ht _,?_⟩
  intro bs h
  obtain ⟨s,hit⟩ := works ha hk hr ht hn reach (family.sound bs h)
  refine ⟨e s,?_⟩
  simp only [e.symm_apply_apply]
  exact hc.trans hit

/-- The constants are chosen before T, the history family and the ray count. -/
theorem design (ha : 1 ≤ a) (hk : 0 < k) (hr : 0 < ρ) :
    ∃ c₀ : ℝ, 0 < c₀ ∧ ∀ c : ℝ, 0 < c → c ≤ c₀ →
      ∃ C : ℝ, 1 ≤ C ∧ ∀ (T : ℝ) (family : Class k a T) (n : ℕ), 1 ≤ T → 0 < n →
        (T ≤ frontier 1 (exponent a k) n → Scans family (budget n k) ρ c) ∧
        (Scans family n ρ c → T ≤ (1+widthFactor a)*frontier C (exponent a k) n) := by
  obtain ⟨hp,hu,_⟩ := stride_bounds k hr
  refine ⟨_,threshold_pos a k hp hu,?_⟩
  intro c hc h'
  obtain ⟨C,hC,nec⟩ := necessary ha hk hc
  exact ⟨C,hC,fun T family n ht hn =>
    ⟨fun h => sufficient ha hk hr ht hn h h' family,nec T ρ family n⟩⟩

end GrowthOrder.Layers
