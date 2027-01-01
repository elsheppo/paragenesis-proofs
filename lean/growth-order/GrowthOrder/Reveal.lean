import GrowthOrder.Scale

noncomputable section
namespace GrowthOrder.Layers
open Gaps

variable {k : ℕ} {bs : List Band} {b : Band} {a T θ ρ z : ℝ}

def thresholdC (a θ : ℝ) (k : ℕ) :=
  localC k (3/θ) * unitSignal k θ (cutoff a θ k)

theorem threshold_pos (a : ℝ) (k : ℕ) (hp : 0 < θ) (hu : θ ≤ 1) :
    0 < thresholdC a θ k := by
  have hm : 1 ≤ 3/θ := (le_div_iff₀ hp).mpr (by linarith)
  refine mul_pos (local_pos _ hm) ?_
  unfold unitSignal cutoff
  positivity

theorem reveal (ha : 1 ≤ a) (hk : 0 < k) (prof : Profile k a T bs)
    (hθ : θ = stride k ρ) (hr : 0 < ρ) (ht : z ≤ T)
    (choice : Target a (cutoff a θ k) bs b) (thin : Thin bs T)
    (hl : max 1 b.hi ≤ z) (hh' : z ≤ max 1 b.hi + (max 1 b.hi)^exponent a k) :
    let h := θ*span a k z
    ∃ j < k+2, ∃ i ≤ 3^k,
      thresholdC a θ k ≤ |read bs (left z h j + h*grid k i)| := by
  intro h
  have hθb := stride_bounds k hr
  rw [← hθ] at hθb
  obtain ⟨hp,hu,_⟩ := hθb
  have hm : 1 ≤ 3/θ := (le_div_iff₀ hp).mpr (by linarith)
  have hz := (le_max_left _ _).trans hl
  have hbz := (le_max_right _ _).trans hl
  obtain ⟨h1,h2,_⟩ := span_bounds ha hk hz
  have hs0 : 0 ≤ span a k z := by linarith
  have hs : θ ≤ h := le_mul_of_one_le_right hp.le h1
  have hs' : h ≤ span a k z := mul_le_of_le_one_left hs0 hu
  have hh := hp.trans_le hs
  have hT := hs'.trans (h2.trans ht)
  have lay (j : ℕ) (hj : j < k+2) :=
    layout hz hr ht hθ (rfl : h = θ*span a k z) ha hk hj
  obtain ⟨j,hj,hc⟩ := unobstructed ha hk prof hp hu (rfl : h = θ*span a k z)
    (fun j hj => ⟨(lay j hj).1,(lay j hj).2.1⟩) hz hbz choice
  obtain ⟨hlo,hup,_⟩ := lay j hj
  have hb := prof.good b choice.mem
  have hy : 1 ≤ max 1 b.hi := le_max_left _ _
  obtain ⟨hstep,hsize⟩ := near_scale ha hk hy hl hh'
  have gap : z-b.hi ≤ 2*span a k z := by
    rcases le_total 1 b.hi with hge|hle
    · rw [max_eq_right hge] at hstep
      linarith only [hstep,h1]
    rw [max_eq_left hle,Real.one_rpow] at hh'
    linarith only [hh',h1,hb.1,hb.2.1]
  have close : left z h j-b.hi ≤ (3/θ)*h := by
    rw [show (3/θ)*h = 3*span a k z by unfold h; rw [← mul_assoc,div_mul_cancel₀ _ hp.ne']]
    linarith only [gap,hup,hh]
  let w := min (1/32) ((b.hi-b.lo)/(4*h))
  have hw : 0 < w := lt_min (by norm_num)
    (div_pos (sub_pos.mpr hb.2.1) (by positivity))
  have hwid : 4*w*h ≤ b.hi-b.lo := by
    have h' : w ≤ (b.hi-b.lo)/(4*h) := min_le_right _ _
    linarith only [(le_div_iff₀ (by positivity : 0 < 4*h)).mp h']
  obtain ⟨i,hi,hit⟩ := window_scan prof hk hh hT hc hm hw (min_le_left _ _)
    choice.mem close (hbz.trans hlo) hwid (Or.inr thin)
  have he : 0 < cutoff a θ k := by unfold cutoff; positivity
  have hsc := scaled ha hk hy he hp hs (hs'.trans hsize) choice.big
  refine ⟨j,hj,i,hi,le_trans ?_ hit⟩
  rw [mul_left_comm]
  exact mul_le_mul_of_nonneg_left hsc (local_pos k hm).le

theorem seed (hk : 0 < k) (prof : Profile k a T bs) (ht : 1 ≤ T)
    (hp : 0 < θ) (hu : θ ≤ 1) (thick : ¬ Thin bs T) :
    ∃ i ≤ 3^k, thresholdC a θ k ≤ |read bs (T+θ*T*grid k i)| := by
  unfold Thin at thick
  push_neg at thick
  obtain ⟨b,mem,hwide⟩ := thick
  have hT := zero_lt_one.trans_le ht
  have hc : Clear bs T (θ*T) := fun d hd => Or.inl (prof.good d hd).2.2.1
  have hm : 1 ≤ 3/θ := (le_div_iff₀ hp).mpr (by linarith)
  have ht' : θ*T ≤ T := mul_le_of_le_one_left hT.le hu
  have bh := prof.good _ mem
  have close : T-b.hi ≤ (3/θ)*(θ*T) := by
    rw [← mul_assoc,div_mul_cancel₀ _ hp.ne']
    linarith only [hT,bh.1,bh.2.1]
  obtain ⟨i,hi,hit⟩ := window_scan prof hk (mul_pos hp hT) ht' hc hm
    (by norm_num : (0:ℝ) < 1/32) le_rfl mem close bh.2.2.1 (by linarith) (Or.inl rfl)
  refine ⟨i,hi,le_trans ?_ hit⟩
  rw [mul_left_comm]
  refine mul_le_mul_of_nonneg_left ((min_le_left _ _).trans ?_) (local_pos k hm).le
  exact mul_le_mul_of_nonneg_right (Real.sqrt_le_sqrt (le_mul_of_one_le_right hp.le ht))
    (by positivity)

end GrowthOrder.Layers
