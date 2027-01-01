import GrowthOrder.Obstruction
import GrowthOrder.Intervals

/-!
Two-sided ray budget bounds for **all translations** of one doublet. The
points are fixed before observing the translation. The comparison uses
actual square-root chord measurements, not a postulated gap condition.
-/
noncomputable section
namespace GrowthOrder.Gaps

/-- T is total available squared depth in units δ^a. x ranges over all
starting positions at which the entire doublet fits in the recording. -/
def Scans (n : ℕ) (a T c : ℝ) : Prop :=
  ∃ p : Fin n → ℝ, (∀ i, 0 ≤ p i ∧ p i ≤ T) ∧
    ∀ x : ℝ, 0 ≤ x → x + widthAt a x ≤ T →
      ∃ i, c ≤ doublet (widthAt a x) (p i - x)

variable {a c C T x m d r : ℝ} {n : ℕ}

private theorem terminal_size (ha : 1 ≤ a) (hx : 0 ≤ x) :
    1 ≤ x + widthAt a x ∧
    1 ≤ widthAt a x ∧
    ((x + widthAt a x)^(exponent a 2))^3 ≤ (widthAt a x)^4 := by
  have ha0 : 0 < a := by linarith
  let u := x^(1/a)
  have hu : 0 ≤ u := Real.rpow_nonneg hx _
  have hu' : u^a = x := by
    unfold u
    rw [← Real.rpow_mul hx, one_div_mul_cancel ha0.ne', Real.rpow_one]
  have hp : 0 < u+1 := by linarith
  have hu1 : 1 ≤ u+1 := by linarith
  have he : x+widthAt a x = (u+1)^a := by
    change x+((u+1)^a-x) = _
    ring
  have h0 := sub_nonneg.mpr ha
  have hpow (v : ℝ) (hv : 0 ≤ v) : v^(a-1)*v = v^a := by
    calc
      _ = v^(a-1)*v^(1:ℝ) := by rw [Real.rpow_one]
      _ = _ := by rw [← Real.rpow_add_of_nonneg hv h0 zero_le_one, sub_add_cancel]
  have hmid : (u+1)^(a-1) ≤ widthAt a x := by
    have hle := mul_le_mul_of_nonneg_right
      (Real.rpow_le_rpow hu (show u ≤ u+1 by linarith) h0) hu
    rw [hpow u hu,hu'] at hle
    linarith only [he,hle,hpow (u+1) hp.le]
  rw [he]
  refine ⟨Real.one_le_rpow hu1 ha0.le, (Real.one_le_rpow hu1 h0).trans hmid, ?_⟩
  have hp4 := pow_le_pow_left₀ (Real.rpow_nonneg hp.le _) hmid 4
  rw [← Real.rpow_mul hp.le, ← Real.rpow_mul_natCast hp.le]
  rw [← Real.rpow_mul_natCast hp.le] at hp4
  have halg : a * exponent a 2 * (↑(3:ℕ) : ℝ) = (a-1)*(↑(4:ℕ) : ℝ) := by
    unfold exponent
    norm_num
    field_simp
    ring
  rwa [halg]

/-- A ray just past the entire packet avoids its internal cancellation node. -/
private theorem near_hit (hm : 1 ≤ m) (hd : m ≤ d) (hb : (d-m)^3 ≤ m^4) :
    1/64 ≤ doublet m d := by
  have hm0 : 0 < m := by linarith
  have hd0 : 0 ≤ d := by linarith
  have hcube : d^3 ≤ 8*m^4 := by
    by_cases h : d ≤ 2*m
    · have h34 := pow_le_pow_right₀ hm (show (3:ℕ) ≤ 4 by decide)
      linarith only [pow_le_pow_left₀ hd0 h 3, h34]
    · linarith only [pow_le_pow_left₀ hd0 (show d ≤ 2*(d-m) by linarith) 3, hb]
  have h := (doublet_size hm0.le hd).2
  have h' : 1*m^4 ≤ (2048*(doublet m d)^2)*m^4 := by
    linarith only [h, mul_le_mul_of_nonneg_left hcube (sq_nonneg (doublet m d))]
  have he := le_of_mul_le_mul_right h' (pow_pos hm0 4)
  have hpos : 0 ≤ doublet m d := abs_nonneg _
  nlinarith

/-- A continuous monotone extension below the first unit, used only to
instantiate the generic interval covering theorems on the whole line. -/
def stepAt (C r x : ℝ) := x + C*(max 1 x)^r

theorem next_iter (hc : 0 ≤ C) (r : ℝ) (n : ℕ) :
    (stepAt C r)^[n] 1 = frontier C r n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih, stepAt, max_eq_right (frontier_ge hc r n), frontier]

theorem next_mono (hc : 0 ≤ C) (hr : 0 ≤ r) : Monotone (stepAt C r) := by
  intro x y h
  exact add_le_add h (mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow (zero_le_one.trans (le_max_left _ _)) (max_le_max le_rfl h) hr) hc)

theorem next_cont (C r : ℝ) : Continuous (stepAt C r) := by
  have hlog : Continuous (fun x : ℝ => Real.log (max 1 x)) :=
    (continuous_const.max continuous_id).log (fun x => ne_of_gt (lt_of_lt_of_le
      zero_lt_one (le_max_left _ _)))
  have hpow : Continuous (fun x : ℝ => (max 1 x)^r) := by
    have heq : (fun x : ℝ => (max 1 x)^r) =
        (fun x : ℝ => Real.exp (Real.log (max 1 x)*r)) := by
      funext x
      exact Real.rpow_def_of_pos (lt_of_lt_of_le zero_lt_one (le_max_left 1 x)) r
    rw [heq]
    exact Real.continuous_exp.comp (hlog.mul continuous_const)
  exact continuous_id.add (continuous_const.mul hpow)

theorem scan_sufficient (ha : 1 ≤ a) (hn : 0 < n)
    (hrange : T ≤ frontier 1 (exponent a 2) n) (ht : 1 ≤ T) :
    Scans n a T (1/64) := by
  let r := exponent a 2
  let f := stepAt 1 r
  have hr : 0 ≤ r := (threshold ha (by norm_num : (1:ℝ) ≤ 2)).1
  have reach : T ≤ f^[n] 1 := by rwa [show f^[n] 1 = _ from next_iter zero_le_one r n]
  refine ⟨fun i => min T (f^[i.val+1] 1), ?_, ?_⟩
  · intro i
    refine ⟨le_min (zero_le_one.trans ht) ?_, min_le_left _ _⟩
    rw [show f^[i.val+1] 1 = _ from next_iter zero_le_one r _]
    exact zero_le_one.trans (frontier_ge zero_le_one _ _)
  · intro x hx hfit
    obtain ⟨hy,hm,hpow⟩ := terminal_size ha hx
    obtain ⟨i,hi,hj⟩ := greedy_hit (next_mono zero_le_one hr) hn reach _ hy hfit
    rw [stepAt, max_eq_right hy, one_mul] at hj
    let z := min T (f^[i.val+1] 1)
    change x + widthAt a x ≤ z at hi
    change z ≤ x + widthAt a x + (x + widthAt a x)^r at hj
    have hmd : widthAt a x ≤ z-x := by linarith only [hi]
    refine ⟨i, near_hit hm hmd ?_⟩
    exact (pow_le_pow_left₀ (sub_nonneg.mpr hmd)
      (show z-x-widthAt a x ≤ (x+widthAt a x)^r by linarith only [hj]) 3).trans hpow

/-- A scan of arbitrary real sites cannot beat the growth rate of the
frontier. The fixed multiplier is independent of the number of rays. -/
theorem scan_necessary (ha : 1 ≤ a) (hc : 0 < c) (hC : Acceptable a c C)
    (hs : Scans n a T c) :
    T ≤ (1 + widthFactor a) * frontier C (exponent a 2) n := by
  let r := exponent a 2
  have hr : 0 ≤ r := (threshold ha (by norm_num : (1:ℝ) ≤ 2)).1
  have hc0 := zero_le_one.trans hC.1
  have ha0 : 0 < a := by linarith
  have hw : 0 ≤ widthFactor a := by unfold widthFactor; positivity
  have hp : 0 < 1 + widthFactor a := by positivity
  rw [mul_comm, ← div_le_iff₀ hp]
  by_cases h : T/(1+widthFactor a) ≤ 1
  · exact h.trans (frontier_ge hc0 _ _)
  obtain ⟨p,-,hit⟩ := hs
  rw [← next_iter hc0]
  have hadv (x : ℝ) : x ≤ stepAt C r x :=
    le_add_of_nonneg_right (mul_nonneg hc0
      (Real.rpow_nonneg (zero_le_one.trans (le_max_left _ _)) _))
  apply reach_bound (next_cont C r) hadv (le_of_not_ge h) p
  intro x hx hx'
  have hp' : (a-1)/a ≤ 1 := (div_le_iff₀ ha0).mpr (by linarith)
  have hpow := Real.rpow_le_rpow_of_exponent_le hx hp'
  rw [Real.rpow_one] at hpow
  have hfit : x+widthAt a x ≤ T := by
    linarith only [(le_div_iff₀ hp).mp hx', (width_bounds ha hx).2,
      mul_le_mul_of_nonneg_left hpow hw]
  obtain ⟨i,hi⟩ := hit x (zero_le_one.trans hx) hfit
  obtain ⟨hl,hu⟩ := packet_gap ha hc hC hx hi
  refine ⟨i,hl.le,?_⟩
  rw [stepAt, max_eq_right hx]
  exact hu

end GrowthOrder.Gaps
