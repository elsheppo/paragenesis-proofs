import GrowthOrder.History

/-! Eliminate the frontier recurrence from both bounds. The added ones
keep the logarithmic scales positive even at the smallest specimen. -/
noncomputable section
namespace GrowthOrder.Layers
open Gaps Real

def cost (r T : ℝ) :=
  if r < 1 then T^(1-r) else if r = 1 then 1+log T else 1+log (1+log T)

variable {C D r T : ℝ} {n : ℕ}

theorem cost_ge (r : ℝ) (ht : 1 ≤ T) : 1 ≤ cost r T := by
  unfold cost
  split
  · exact one_le_rpow ht (by linarith)
  have h := log_nonneg ht
  split
  · linarith
  linarith [log_nonneg (show 1 ≤ 1+log T by linarith)]

private theorem ceil_steps {x A : ℝ} (hx : 1 ≤ x) (ha : 0 < A) :
    ∃ n : ℕ, A*x ≤ n ∧ (n:ℝ)+1 ≤ (A+2)*x ∧ 0 < n := by
  have h := mul_pos ha (zero_lt_one.trans_le hx)
  exact ⟨⌈A*x⌉₊,Nat.le_ceil _, by linarith only [Nat.ceil_lt_add_one h.le,hx],
    Nat.ceil_pos.mpr h⟩

theorem cost_upper (hr : 0 ≤ r) :
    ∃ B : ℝ, 0 < B ∧ ∀ T : ℝ, 1 ≤ T →
      ∃ n : ℕ, 0 < n ∧ T ≤ frontier 1 r n ∧ (n:ℝ) ≤ B*cost r T := by
  have hl : 0 < log 2 := log_pos (by norm_num)
  rcases lt_trichotomy r 1 with hr'|hr'|hr'
  · have h := sub_pos.mpr hr'
    refine ⟨2/(1-r)+2,by positivity,?_⟩
    intro T ht
    have hT := zero_lt_one.trans_le ht
    rw [cost,if_pos hr']
    obtain ⟨n,hn,hb,hp⟩ := ceil_steps (one_le_rpow ht h.le)
      (by positivity : 0 < 2/(1-r))
    refine ⟨n,hp,?_,by linarith only [hb]⟩
    have hf := zero_lt_one.trans_le (frontier_ge zero_le_one r n)
    by_contra! hlt
    have hs := Real.rpow_lt_rpow hf.le hlt h
    rw [div_mul_eq_mul_div,div_le_iff₀ h] at hn
    linarith only [hs,hn,(subcritical zero_le_one hr hr' n).1]
  · subst r
    refine ⟨1/log 2+2,by positivity,?_⟩
    intro T ht
    have hT := zero_lt_one.trans_le ht
    simp only [cost,lt_self_iff_false,↓reduceIte]
    obtain ⟨n,hn,hb,hp⟩ := ceil_steps
      (show 1 ≤ 1+log T by linarith [log_nonneg ht]) (by positivity : 0 < 1/log 2)
    refine ⟨n,hp,?_,by linarith only [hb]⟩
    rw [critical,one_add_one_eq_two]
    apply (Real.log_le_log_iff hT (by positivity)).mp
    rw [Real.log_pow]
    rw [div_mul_eq_mul_div,div_le_iff₀ hl] at hn
    linarith only [hn]
  have hlr := Real.log_pos hr'
  have hr0 := zero_lt_one.trans hr'
  let M := |Real.log (Real.log 2)|
  have hM : 0 ≤ M := abs_nonneg _
  have hA : 0 < (1+M)/log r := by positivity
  refine ⟨(1+M)/log r+2,by positivity,?_⟩
  intro T ht
  rw [cost,if_neg (not_lt.mpr hr'.le),if_neg (ne_of_gt hr')]
  have hT := zero_lt_one.trans_le ht
  have hu : 1 ≤ 1+log T := by linarith [log_nonneg ht]
  have hv := log_nonneg hu
  obtain ⟨n,hn,hb,_⟩ := ceil_steps (show 1 ≤ 1+log (1+log T) by linarith) hA
  refine ⟨n+1,by omega,?_,by simpa using hb⟩
  have he : 1+log T ≤ r^n*log 2 := by
    apply (Real.log_le_log_iff (zero_lt_one.trans_le hu) (by positivity)).mp
    rw [Real.log_mul (by positivity) hl.ne',Real.log_pow]
    rw [div_mul_eq_mul_div,div_le_iff₀ hlr] at hn
    have hm : -log (log 2) ≤ M := neg_le_abs _
    linarith only [hn,hm,mul_nonneg hM hv]
  apply (Real.log_le_log_iff hT (zero_lt_one.trans_le (frontier_ge zero_le_one r (n+1)))).mp
  have hs := (supercritical (C:=1) le_rfl hr' n).1
  rw [one_add_one_eq_two] at hs
  linarith only [hs,he]

theorem cost_lower (hr : 0 ≤ r) (hc : 1 ≤ C) (hd : 1 ≤ D) :
    ∃ A : ℝ, 0 < A ∧ ∀ T : ℝ, 1 ≤ T → ∀ n : ℕ, 0 < n →
      T ≤ D*frontier C r n → cost r T ≤ A*n := by
  have hd0 := zero_lt_one.trans_le hd
  have hc0 := zero_lt_one.trans_le hc
  have hd' := log_nonneg hd
  have hc' : 0 < log (1+C) := log_pos (by linarith)
  rcases lt_trichotomy r 1 with hr'|hr'|hr'
  · have h := sub_pos.mpr hr'
    refine ⟨D^(1-r)*(1+(1-r)*C),by positivity,?_⟩
    intro T ht n hn he
    rw [cost,if_pos hr',mul_assoc]
    have hb := Real.rpow_le_rpow (zero_le_one.trans ht) he h.le
    rw [Real.mul_rpow hd0.le (zero_le_one.trans (frontier_ge hc0.le r n))] at hb
    refine hb.trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
    linarith only [(subcritical hc0.le hr hr' n).2,
      show (1:ℝ) ≤ n by exact_mod_cast hn]
  · subst r
    refine ⟨1+log D+log (1+C),by positivity,?_⟩
    intro T ht n hn he
    simp only [cost,lt_self_iff_false,↓reduceIte]
    rw [critical] at he
    have hb := log_le_log (zero_lt_one.trans_le ht) he
    rw [log_mul hd0.ne' (by positivity),log_pow] at hb
    have hn' : (1:ℝ) ≤ n := by exact_mod_cast hn
    linarith only [hb,hn',mul_le_mul_of_nonneg_left hn' hd']
  have hr0 := zero_lt_one.trans hr'
  have hlr := Real.log_pos hr'
  have hp := sub_pos.mpr hr'
  let Q := 1+log D+log (1+C)/(r-1)
  have hQ : 1 ≤ Q := by
    unfold Q
    linarith only [hd',div_pos hc' hp]
  have hQ0 := zero_lt_one.trans_le hQ
  have hq := log_nonneg hQ
  refine ⟨1+log Q+log r,by positivity,?_⟩
  intro T ht n hn he
  rw [cost,if_neg (not_lt.mpr hr'.le),if_neg (ne_of_gt hr')]
  have hb := log_le_log (zero_lt_one.trans_le ht) he
  rw [log_mul hd0.ne' (zero_lt_one.trans_le (frontier_ge hc0.le r n)).ne'] at hb
  have hsub := (supercritical hc hr' (n-1)).2
  rw [Nat.sub_add_cancel hn] at hsub
  have hu : log (frontier C r n) ≤ r^n * (log (1+C)/(r-1)) := by
    rw [← mul_div_assoc,le_div_iff₀ hp]
    linarith only [hsub,hc']
  have hpow := one_le_pow₀ (n:=n) hr'.le
  have heq : 1+log T ≤ r^n*Q := by
    unfold Q
    linarith only [hu,hb,hpow,mul_le_mul_of_nonneg_right hpow hd']
  have hlog := log_le_log (show 0 < 1+log T by linarith [log_nonneg ht]) heq
  rw [log_mul (by positivity) hQ0.ne',log_pow] at hlog
  have hn' : (1:ℝ) ≤ n := by exact_mod_cast hn
  linarith only [hlog,hn',mul_le_mul_of_nonneg_left hn' hq]

end GrowthOrder.Layers
