import GrowthOrder.Target

noncomputable section
namespace GrowthOrder.Layers
open Gaps

def stride (k : ℕ) (ρ : ℝ) := min 1 ρ / (4*(k+2:ℝ))
def span (a : ℝ) (k : ℕ) (z : ℝ) := min z (z^exponent a k)
def left (z h : ℝ) (j : ℕ) := z + 4*j*h

variable {k : ℕ} {bs : List Band} {b : Band} {a T z h θ ρ r : ℝ}

theorem stride_bounds (k : ℕ) (hr : 0 < ρ) :
    0 < stride k ρ ∧ stride k ρ ≤ 1 ∧ 4*(k+2:ℝ)*stride k ρ ≤ min 1 ρ := by
  have he : 4*(k+2:ℝ)*stride k ρ = min 1 ρ :=
    mul_div_cancel₀ _ (by positivity)
  have hm : 1 ≤ 4*(k+2:ℝ) := by linarith [Nat.cast_nonneg (α:=ℝ) k]
  have hp : 0 < stride k ρ := by unfold stride; positivity
  exact ⟨hp,(le_mul_of_one_le_left hp.le hm).trans (he.le.trans (min_le_left _ _)),he.le⟩

theorem span_bounds (ha : 1 ≤ a) (hk : 0 < k) (hz : 1 ≤ z) :
    1 ≤ span a k z ∧ span a k z ≤ z ∧ z^loss a ≤ span a k z := by
  obtain ⟨h0,h1,h2⟩ := exps ha hk
  have hle := Real.rpow_le_rpow_of_exponent_le hz h1
  rw [Real.rpow_one] at hle
  exact ⟨le_min hz (Real.one_le_rpow hz (h0.trans h2)),min_le_left _ _,
    le_min hle (Real.rpow_le_rpow_of_exponent_le hz h2)⟩

theorem layout (hz : 1 ≤ z) (hr : 0 < ρ) (ht : z ≤ T)
    (hθ : θ = stride k ρ) (hh : h = θ*span a k z) (ha : 1 ≤ a) (hk : 0 < k)
    {j : ℕ} (hj : j < k+2) :
    z ≤ left z h j ∧ left z h j + 2*h ≤ z+span a k z ∧
    left z h j + 2*h ≤ (1+ρ)*T := by
  obtain ⟨h0,h1,_⟩ := span_bounds ha hk hz
  obtain ⟨hp,_,hm⟩ := stride_bounds k hr
  rw [← hθ] at hp hm
  have hj' : (j:ℝ)+1 ≤ k+2 := by exact_mod_cast hj
  have hh0 : 0 < h := by rw [hh]; positivity
  have h1' : 4*(k+2:ℝ)*h ≤ min 1 ρ * span a k z := by
    rw [hh,← mul_assoc]
    exact mul_le_mul_of_nonneg_right hm (by linarith)
  have h2 := mul_le_mul_of_nonneg_right hj' hh0.le
  have h3 := mul_le_mul_of_nonneg_right (min_le_left 1 ρ)
    (show 0 ≤ span a k z by linarith)
  have h4 := mul_le_mul (min_le_right 1 ρ) (h1.trans ht)
    (by linarith : 0 ≤ span a k z) hr.le
  unfold left
  refine ⟨le_add_of_nonneg_right (by positivity),?_,?_⟩ <;>
    linarith only [h1',h2,h3,h4,hh0,ht]

theorem unobstructed (ha : 1 ≤ a) (hk : 0 < k) (prof : Profile k a T bs)
    (hθ : 0 < θ) (hθ' : θ ≤ 1) (hh : h = θ*span a k z)
    (oz : ∀ j < k+2, z ≤ left z h j ∧ left z h j + 2*h ≤ z+span a k z)
    (hz : 1 ≤ z) (hle : b.hi ≤ z) (choice : Target a (cutoff a θ k) bs b) :
    ∃ j < k+2, Clear bs (left z h j) h := by
  classical
  have hp := exps ha hk
  obtain ⟨h0,h1,h2⟩ := span_bounds ha hk hz
  have hh0 : 0 < h := by rw [hh]; positivity
  have thin (d : Band) (hd : d ∈ bs) (hd1 : z < d.hi) (hd2 : d.lo < 2*z) :
      d.hi-d.lo < h := by
    have hw := choice.last _ hd (hle.trans_lt hd1)
    rw [max_eq_right (hz.trans hd1.le)] at hw
    have hy := hz.trans hd1.le
    have hv : cutoff a θ k ≤ θ/4 := min_le_right _ _
    have hd0 := zero_le_one.trans hy
    have hu := Real.rpow_le_rpow_of_exponent_le hy hp.2.1
    rw [Real.rpow_one] at hu
    have hm := mul_le_mul (hv.trans (show θ/4 ≤ 1/2 by linarith)) hu
      (Real.rpow_nonneg hd0 _) (by norm_num)
    have hy' : d.hi ≤ 4*z := by linarith only [hw,hm,hd2]
    have he := Real.rpow_le_rpow hd0 hy' hp.1
    rw [Real.mul_rpow (by norm_num : (0:ℝ) ≤ 4) (zero_le_one.trans hz)] at he
    have hf := Real.rpow_le_rpow_of_exponent_le (by norm_num : (1:ℝ) ≤ 4) hp.2.1
    rw [Real.rpow_one] at hf
    have hg := he.trans (mul_le_mul hf h2 (Real.rpow_nonneg (zero_le_one.trans hz) _)
      (by norm_num))
    have hi := mul_le_mul hv hg (Real.rpow_nonneg hd0 _) (by positivity)
    linarith only [hw,hi,hh]
  by_contra! hbad
  have block (j : Fin (k+2)) :
      ∃ d ∈ bs, left z h j.val < d.hi ∧ d.lo < left z h j.val+2*h := by
    have hno := hbad j.val j.isLt
    unfold Clear at hno
    push_neg at hno
    exact hno
  have H (j : Fin (k+2)) := Classical.choose_spec (block j)
  let f (j : Fin (k+2)) := Classical.choose (block j)
  have hf (j : Fin (k+2)) : f j ∈ bs := (H j).1
  have hfl (j : Fin (k+2)) : left z h j.val < (f j).hi := (H j).2.1
  have hfr (j : Fin (k+2)) : (f j).lo < left z h j.val+2*h := (H j).2.2
  let g (j : Fin (k+2)) : ↥bs.toFinset := ⟨f j,List.mem_toFinset.mpr (hf j)⟩
  have hcard : Fintype.card ↥bs.toFinset < Fintype.card (Fin (k+2)) := by
    rw [Fintype.card_coe,Fintype.card_fin]
    exact ((List.toFinset_card_le bs).trans prof.count).trans_lt (by omega)
  obtain ⟨i,j,hne,hij⟩ := Fintype.exists_ne_map_eq_of_card_lt g hcard
  have fail (u v : Fin (k+2)) (huv : u < v) (he : g u = g v) : False := by
    have heq : f u = f v := congrArg Subtype.val he
    obtain ⟨hlo,hup⟩ := oz u.val u.isLt
    have ht := thin (f u) (hf u) (hlo.trans_lt (hfl u)) (by linarith only [hfr u,hup,h1])
    have hdist : (u.val:ℝ)+1 ≤ v.val := by exact_mod_cast (show u.val+1 ≤ v.val from huv)
    have hmul := mul_le_mul_of_nonneg_right hdist hh0.le
    have ha' := hfl v
    rw [← heq] at ha'
    have hb' := hfr u
    unfold left at ha' hb'
    linarith only [ha',hb',hmul,ht,hh0]
  rcases lt_or_gt_of_ne hne with hlt|hlt
  · exact fail i j hlt hij
  exact fail j i hlt hij.symm

end GrowthOrder.Layers
