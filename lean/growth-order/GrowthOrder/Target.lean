import GrowthOrder.Lower
import GrowthOrder.Window
import Mathlib.Data.Fintype.Pigeonhole

/-! The last sufficiently thick interval is followed only by intervals
too thin to obstruct two separate test windows at its chosen scale. -/
noncomputable section
namespace GrowthOrder.Layers
open Gaps

variable {k : ℕ} {bs : List Band} {b : Band} {T a x θ ε : ℝ}

def Marked (a ε : ℝ) (b : Band) :=
  ε * (max 1 b.hi)^loss a ≤ b.hi-b.lo

def cutoff (a θ : ℝ) (k : ℕ) := min ((1/((k:ℝ)+2))^a) (θ/4)

theorem large_dose (prof : Profile k a T bs) :
    ∃ b ∈ bs, 1/((k:ℝ)+2) ≤ b.dose a := by
  by_contra! h
  let d := 1/((k:ℝ)+2)
  have aux (l : List Band) (hl : l ⊆ bs) :
      (l.map (Band.dose a)).sum ≤ l.length * d := by
    induction l with
    | nil => simp
    | cons b l ih =>
      rw [List.map_cons,List.sum_cons,List.length_cons,Nat.cast_succ,add_mul,one_mul,add_comm]
      exact add_le_add (ih (fun _ hm => hl (List.mem_cons_of_mem _ hm))) (h b (hl (by simp))).le
  have hlen : (bs.length:ℝ) ≤ k+1 := by exact_mod_cast prof.count
  have hlow := prof.different.trans (aux bs (List.Subset.refl _))
  unfold d at hlow
  rw [← mul_div_assoc,mul_one,le_div_iff₀ (by positivity : (0:ℝ) < k+2)] at hlow
  linarith

theorem significant (ha : 1 ≤ a) (hk : 0 < k) (hb : b.good T)
    (hd : 1/((k:ℝ)+2) ≤ b.dose a) (θ : ℝ) : Marked a (cutoff a θ k) b := by
  have ha0 : 0 < a := by linarith
  have hp := (exps ha hk).1
  have h0 := hb.1
  have h1 := hb.2.1.le
  have h2 := h0.trans h1
  have h3 : 0 ≤ 1/a := by positivity
  have he (y : ℝ) (hy : 0 ≤ y) : y^(1/a)*y^loss a = y := by
    rw [← Real.rpow_add_of_nonneg hy h3 hp,show 1/a+loss a = 1 by
      unfold loss; field_simp,Real.rpow_one]
  have hml := mul_le_mul_of_nonneg_left (Real.rpow_le_rpow h0 h1 hp)
    (Real.rpow_nonneg h0 (1/a))
  rw [he _ h0] at hml
  have hmass : b.dose a * b.hi^loss a ≤ b.hi-b.lo := by
    rw [Band.dose,sub_mul,he _ h2]
    linarith only [hml]
  let d : ℝ := 1/((k:ℝ)+2)
  have hd0 : 0 < d := by unfold d; positivity
  have hd1 : d ≤ 1 := (div_le_one (by positivity : (0:ℝ) < k+2)).mpr
    (by linarith [Nat.cast_nonneg (α:=ℝ) k])
  have hmin : cutoff a θ k ≤ d^a := min_le_left _ _
  unfold Marked
  refine le_trans ?_ hmass
  rcases le_total 1 b.hi with hi|hi
  · rw [max_eq_right hi]
    have hl := Real.rpow_le_rpow_of_exponent_ge hd0 hd1 ha
    rw [Real.rpow_one] at hl
    exact mul_le_mul_of_nonneg_right ((hmin.trans hl).trans hd) (Real.rpow_nonneg h2 _)
  rw [max_eq_left hi,Real.one_rpow,mul_one]
  have hdu : d ≤ b.hi^(1/a) := hd.trans (sub_le_self _ (Real.rpow_nonneg h0 _))
  have hr := Real.rpow_le_rpow hd0.le hdu (show 0 ≤ a-1 by linarith)
  rw [← Real.rpow_mul h2,show 1/a*(a-1) = loss a by unfold loss; ring] at hr
  refine hmin.trans ?_
  have heq : d^a = d*d^(a-1) := by
    calc
      _ = d^(1+(a-1)) := by ring_nf
      _ = _ := by rw [Real.rpow_add hd0,Real.rpow_one]
  rw [heq]
  exact mul_le_mul hd hr (Real.rpow_nonneg hd0.le _) (hd0.le.trans hd)

structure Target (a ε : ℝ) (bs : List Band) (b : Band) : Prop where
  mem : b ∈ bs
  big : Marked a ε b
  last : ∀ d ∈ bs, b.hi < d.hi → d.hi-d.lo < ε * (max 1 d.hi)^loss a

theorem target (ha : 1 ≤ a) (hk : 0 < k) (prof : Profile k a T bs) (θ : ℝ) :
    ∃ b, Target a (cutoff a θ k) bs b := by
  classical
  let S := bs.toFinset.filter (Marked a (cutoff a θ k))
  obtain ⟨b,hb,hd⟩ := large_dose prof
  have hb' : b ∈ S := Finset.mem_filter.mpr
    ⟨List.mem_toFinset.mpr hb,significant ha hk (prof.good b hb) hd θ⟩
  obtain ⟨f,hf,hmax⟩ := S.exists_max_image Band.hi ⟨b,hb'⟩
  obtain ⟨hfm,hfb⟩ := Finset.mem_filter.mp hf
  refine ⟨f,List.mem_toFinset.mp hfm,hfb,?_⟩
  intro d hdm hgt
  by_contra! hd'
  exact (not_le_of_gt hgt) (hmax d (Finset.mem_filter.mpr
    ⟨List.mem_toFinset.mpr hdm,hd'⟩))

end GrowthOrder.Layers
