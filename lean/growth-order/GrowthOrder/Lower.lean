import GrowthOrder.Bands
import GrowthOrder.Scan

noncomputable section
open GrowthOrder.Gaps
namespace GrowthOrder.Layers
open Packets

variable {a c x z m d T ρ : ℝ} {k n : ℕ}

def loss (a : ℝ) := (a-1)/a

theorem exps (ha : 1 ≤ a) (hk : 0 < k) :
    0 ≤ loss a ∧ loss a ≤ 1 ∧ loss a ≤ exponent a k := by
  have hk' : 1 ≤ (k:ℝ) := by exact_mod_cast hk
  have ha' : 0 < a := by linarith
  unfold loss exponent
  refine ⟨div_nonneg (by linarith) ha'.le, (div_le_iff₀ ha').mpr (by linarith), ?_⟩
  rw [div_le_div_iff₀ ha' (mul_pos ha' (by linarith : 0 < 2*(k:ℝ)-1))]
  nlinarith

theorem balance (ha : 1 ≤ a) (hk : 0 < k) (hx : 0 ≤ x) :
    (x^exponent a k)^(2*k-1) = (x^loss a)^(2*k) := by
  have hk' : 1 ≤ (k:ℝ) := by exact_mod_cast hk
  have ha' : 0 < a := by linarith
  have ht : 0 < 2*(k:ℝ)-1 := by linarith
  rw [← Real.rpow_mul_natCast hx,← Real.rpow_mul_natCast hx]
  congr 1
  rw [Nat.cast_sub (by omega : 1 ≤ 2*k)]
  unfold exponent loss
  norm_num
  field_simp
  ring

theorem tail_limit (hk : 0 < k) (hc : 0 < c) (hm : 0 < m) (hd : m ≤ d)
    (h : c ≤ |response k m d|) :
    c^2 * d^(2*k-1) ≤ (2*k:ℝ)^2 * m^(2*k) := by
  have hd0 := hm.trans_le hd
  have hr := h.trans (tail k hm hd)
  rw [div_pow,← mul_div_assoc,← mul_div_assoc,le_div_iff₀ (pow_pos hd0 k)] at hr
  have hp := pow_le_pow_left₀ (le_of_lt (mul_pos hc (pow_pos hd0 k))) hr 2
  rw [mul_pow,mul_pow,Real.sq_sqrt hd0.le,mul_pow,← pow_mul,← pow_mul,
      Nat.mul_comm k 2] at hp
  apply le_of_mul_le_mul_left _ hd0
  rw [← mul_assoc, mul_comm d, mul_assoc,← pow_succ',Nat.sub_add_cancel (by omega : 1 ≤ 2*k)]
  linarith only [hp]

theorem gap_bound (ha : 1 ≤ a) (hk : 0 < k) (hc : 0 < c) :
    ∃ C : ℝ, 1 ≤ C ∧ ∀ x z : ℝ, 1 ≤ x →
      c ≤ |response k (widthAt a x) (z-x)| →
      x ≤ z ∧ z ≤ x + C*x^exponent a k := by
  let W := widthFactor a
  let b := (2*k:ℝ)^2*W^(2*k)
  let C := max (max 1 W) (b/c^2)
  have h1 : 1 ≤ C := (le_max_left _ _).trans (le_max_left _ _)
  have hW : W ≤ C := (le_max_right _ _).trans (le_max_left _ _)
  have hb : b ≤ c^2 * C := by
    rw [mul_comm]
    exact (div_le_iff₀ (by positivity : 0 < c^2)).mp (le_max_right _ _)
  have hk' : 1 ≤ 2*k-1 := by omega
  have hc0 := zero_le_one.trans h1
  have hb' : b ≤ c^2 * C^(2*k-1) := by
    refine hb.trans (mul_le_mul_of_nonneg_left ?_ (sq_nonneg c))
    simpa using pow_le_pow_right₀ h1 hk'
  refine ⟨C,h1,?_⟩
  intro x z hx hit
  have hx0 := zero_le_one.trans hx
  have hm := width_pos ha hx0
  have hz : x ≤ z := by
    by_contra! h'
    rw [quiet k hm.le (sub_nonpos.mpr h'.le),abs_zero] at hit
    exact (not_le_of_gt hc) hit
  refine ⟨hz,?_⟩
  have hu : widthAt a x ≤ W*x^loss a := (width_bounds ha hx).2
  by_cases hd : z-x ≤ widthAt a x
  · have hle := mul_le_mul hW (Real.rpow_le_rpow_of_exponent_le hx (exps ha hk).2.2)
      (Real.rpow_nonneg hx0 _) hc0
    linarith only [hle,hd,hu]
  have hf := tail_limit hk hc hm (le_of_not_ge hd) hit
  have hxpow := Real.rpow_nonneg hx0 (loss a)
  have hbnd : c^2*(z-x)^(2*k-1) ≤ c^2*(C*x^exponent a k)^(2*k-1) := by
    refine hf.trans ((mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hm.le hu (2*k))
      (sq_nonneg _)).trans ?_)
    rw [mul_pow W,mul_pow C,balance ha hk hx0,← mul_assoc,← mul_assoc]
    exact mul_le_mul_of_nonneg_right hb' (pow_nonneg hxpow _)
  apply le_of_not_gt
  intro hlt
  have hgt : C*x^exponent a k < z-x := by linarith only [hlt]
  exact (not_lt_of_ge hbnd) (mul_lt_mul_of_pos_left
    (pow_lt_pow_left₀ hgt (by positivity) (by omega : 2*k-1 ≠ 0)) (by positivity))

/-- Any fixed scan that detects every admissible history must reach T
under the prescribed recurrence, up to fixed constants. -/
theorem necessary (ha : 1 ≤ a) (hk : 0 < k) (hc : 0 < c) :
    ∃ C : ℝ, 1 ≤ C ∧ ∀ (T ρ : ℝ) (family : Class k a T) (n : ℕ),
      Scans family n ρ c → T ≤ (1+widthFactor a)*frontier C (exponent a k) n := by
  obtain ⟨C,hC,gap⟩ := gap_bound ha hk hc
  have hc0 := zero_le_one.trans hC
  refine ⟨C,hC,?_⟩
  intro T ρ family n hs
  have hw : 0 ≤ widthFactor a := by unfold widthFactor; positivity
  have hp : 0 < 1+widthFactor a := by positivity
  rw [mul_comm,← div_le_iff₀ hp]
  by_cases h : T/(1+widthFactor a) ≤ 1
  · exact h.trans (frontier_ge hc0 _ _)
  obtain ⟨p,-,hit⟩ := hs
  rw [← next_iter hc0]
  have hadv (x : ℝ) : x ≤ stepAt C (exponent a k) x :=
    le_add_of_nonneg_right (mul_nonneg hc0
      (Real.rpow_nonneg (zero_le_one.trans (le_max_left _ _)) _))
  apply reach_bound (next_cont C _) hadv (le_of_not_ge h) p
  intro x hx hx'
  have hpow := Real.rpow_le_rpow_of_exponent_le hx (exps ha hk).2.1
  rw [Real.rpow_one] at hpow
  have hfit : x+widthAt a x ≤ T := by
    unfold loss at hpow
    linarith only [(le_div_iff₀ hp).mp hx', (width_bounds ha hx).2,
      mul_le_mul_of_nonneg_left hpow hw]
  obtain ⟨i,hi⟩ := hit _ (family.hard x hx hfit)
  rw [alternating_read] at hi
  refine ⟨i,?_⟩
  rw [stepAt,max_eq_right hx]
  exact gap _ _ hx hi

end GrowthOrder.Layers
