import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
The reduced gap problem from DESIGN.md. This file proves the growth rates
for the spacing constraint itself. It does not assume a theorem about the
Abel transform, nor does it claim to derive the spacing constraint from it.
-/
noncomputable section
namespace GrowthOrder.Gaps

def exponent (a k : ℝ) := 2*k*(a-1)/(a*(2*k-1))

theorem threshold {a k : ℝ} (ha : 1 ≤ a) (hk : 1 ≤ k) :
    0 ≤ exponent a k ∧
    (exponent a k < 1 ↔ a < 2*k) ∧
    (exponent a k = 1 ↔ a = 2*k) ∧
    (1 < exponent a k ↔ 2*k < a) ∧
    a * (1 - exponent a k) = (2*k-a)/(2*k-1) := by
  have ha0 : 0 < a := by linarith
  have hk0 : 0 < 2*k-1 := by linarith
  have hd := mul_pos ha0 hk0
  unfold exponent
  refine ⟨div_nonneg (mul_nonneg (by linarith) (by linarith)) hd.le, ?_, ?_, ?_, ?_⟩
  · rw [div_lt_iff₀ hd]
    constructor <;> intro h <;> linarith
  · rw [div_eq_iff hd.ne']
    constructor <;> intro h <;> linarith
  · rw [lt_div_iff₀ hd]
    constructor <;> intro h <;> linarith
  · field_simp
    ring

/-- Start one terminal-width unit from the rim. -/
def frontier (C r : ℝ) : ℕ → ℝ
  | 0 => 1
  | n+1 => frontier C r n + C * (frontier C r n)^r

def Allowed (C r : ℝ) (g : ℕ → ℝ) : Prop :=
  g 0 = 1 ∧ ∀ j, g j ≤ g (j+1) ∧ g (j+1) ≤ g j + C*(g j)^r

variable {C r : ℝ}

theorem frontier_ge (hc : 0 ≤ C) (r : ℝ) (n : ℕ) : 1 ≤ frontier C r n := by
  induction n with
  | zero => exact le_rfl
  | succ n ih =>
    rw [frontier]
    exact ih.trans (le_add_of_nonneg_right
      (mul_nonneg hc (Real.rpow_nonneg (zero_le_one.trans ih) _)))

/-- Maximal spacing attains the greatest possible range among all allowed grids. -/
theorem optimal_reach (hc : 0 ≤ C) (hr : 0 ≤ r) (n : ℕ) (T : ℝ) :
    (∃ g, Allowed C r g ∧ T ≤ g n) ↔ T ≤ frontier C r n := by
  constructor
  · rintro ⟨g,⟨h0,hg⟩,ht⟩
    have hge (j : ℕ) : 1 ≤ g j := by
      induction j with
      | zero => exact h0.ge
      | succ j hj => exact hj.trans (hg j).1
    refine ht.trans ?_
    clear ht
    induction n with
    | zero => exact h0.le
    | succ n ih =>
      rw [frontier]
      exact (hg n).2.trans (add_le_add ih (mul_le_mul_of_nonneg_left
        (Real.rpow_le_rpow (zero_le_one.trans (hge n)) ih hr) hc))
  · intro h
    refine ⟨frontier C r, ⟨rfl, ?_⟩, h⟩
    intro n
    rw [frontier]
    exact ⟨le_add_of_nonneg_right (mul_nonneg hc
      (Real.rpow_nonneg (zero_le_one.trans (frontier_ge hc r n)) _)), le_rfl⟩

private theorem increment {x : ℝ} (hx : 1 ≤ x) (hc : 0 ≤ C)
    (hr : 0 ≤ r) (hr' : r < 1) :
    (1-r)*C/(1+C) ≤ (x+C*x^r)^(1-r) - x^(1-r) ∧
    (x+C*x^r)^(1-r) - x^(1-r) ≤ (1-r)*C := by
  let p := 1-r
  let u := C / x^p
  have hp : 0 ≤ p := sub_nonneg.mpr hr'.le
  have hp' : p ≤ 1 := sub_le_self _ hr
  have hx0 : 0 < x := lt_of_lt_of_le zero_lt_one hx
  have hxp : 1 ≤ x^p := Real.one_le_rpow hx hp
  have hxp0 : 0 < x^p := lt_of_lt_of_le zero_lt_one hxp
  have hu : x^p*u = C := mul_div_cancel₀ _ hxp0.ne'
  have hu0 : 0 ≤ u := div_nonneg hc hxp0.le
  have hu1 : u ≤ C := div_le_self hc hxp
  have hprod (z : ℝ) (hz : 0 < z) : z^p*z^r = z := by
    rw [← Real.rpow_add hz, show p+r = 1 by unfold p; ring, Real.rpow_one]
  have hstep : x+C*x^r = x*(1+u) := by
    calc
      _ = x+(x^p*u)*x^r := by rw [hu]
      _ = x+(x^p*x^r)*u := by ring
      _ = _ := by rw [hprod x hx0]; ring
  have hv : 1 ≤ 1+u := le_add_of_nonneg_right hu0
  have hv0 : 0 < 1+u := lt_of_lt_of_le zero_lt_one hv
  have hneg : -1 ≤ u := by linarith
  have hup := rpow_one_add_le_one_add_mul_self hneg hp hp'
  have haux := rpow_one_add_le_one_add_mul_self hneg hr hr'.le
  have hbound : (1+u)^r ≤ 1+C := by
    have hr1 := Real.rpow_le_rpow_of_exponent_le hv hr'.le
    rw [Real.rpow_one] at hr1
    linarith only [hr1,hu1]
  have hbase := Real.one_le_rpow hv hp
  have hlo : p*u ≤ ((1+u)^p-1)*(1+C) := by
    calc
      _ ≤ ((1+u)^p-1)*(1+u)^r := by
        have heq : p*u = u-r*u := by unfold p; ring
        linarith only [hprod (1+u) hv0, haux, heq]
      _ ≤ _ := mul_le_mul_of_nonneg_left hbound (sub_nonneg.mpr hbase)
  change p*C/(1+C) ≤ (x+C*x^r)^p - x^p ∧ (x+C*x^r)^p - x^p ≤ p*C
  rw [hstep, Real.mul_rpow hx0.le hv0.le]
  constructor
  · apply (div_le_iff₀ (by positivity : 0 < 1+C)).mpr
    linarith only [mul_le_mul_of_nonneg_left hlo hxp0.le, congrArg (fun v => p*v) hu]
  · linarith only [mul_le_mul_of_nonneg_left hup hxp0.le, congrArg (fun v => p*v) hu]

/-- Below threshold, the transformed range grows linearly with gap count. -/
theorem subcritical (hc : 0 ≤ C) (hr : 0 ≤ r) (hr' : r < 1) (n : ℕ) :
    1 + (n:ℝ)*((1-r)*C/(1+C)) ≤ (frontier C r n)^(1-r) ∧
    (frontier C r n)^(1-r) ≤ 1 + (n:ℝ)*((1-r)*C) := by
  induction n with
  | zero => simp [frontier]
  | succ n ih =>
    obtain ⟨hl,hu⟩ := increment (frontier_ge hc r n) hc hr hr'
    rw [frontier, Nat.cast_succ]
    constructor <;> linarith only [hl,hu,ih.1,ih.2]

theorem critical (C : ℝ) (n : ℕ) :
    frontier C 1 n = (1+C)^n := by
  induction n with
  | zero => simp [frontier]
  | succ n ih =>
    rw [frontier, Real.rpow_one, ih, pow_succ]
    ring

/-- Above threshold, log range itself grows exponentially. -/
theorem supercritical (hc : 1 ≤ C) (hr : 1 < r) (n : ℕ) :
    r^n * Real.log (1+C) ≤ Real.log (frontier C r (n+1)) ∧
    (r-1) * Real.log (frontier C r (n+1)) ≤ (r^(n+1)-1)*Real.log (1+C) := by
  have hc0 : 0 ≤ C := zero_le_one.trans hc
  have hr0 : 0 ≤ r := zero_le_one.trans hr.le
  induction n with
  | zero =>
    simp only [frontier, Real.one_rpow, mul_one, pow_zero, one_mul, zero_add, pow_one]
    exact ⟨le_rfl,le_rfl⟩
  | succ n ih =>
    let x := frontier C r (n+1)
    have hx : 1 ≤ x := frontier_ge hc0 r _
    have hx0 : 0 < x := lt_of_lt_of_le zero_lt_one hx
    have hp := Real.rpow_pos_of_pos hx0 r
    have hlow : x^r ≤ x+C*x^r := by
      linarith only [hx0, mul_le_mul_of_nonneg_right hc hp.le]
    have hhigh : x+C*x^r ≤ (1+C)*x^r := by
      have hs := Real.rpow_le_rpow_of_exponent_le hx hr.le
      rw [Real.rpow_one] at hs
      linarith only [hs]
    have hl := Real.log_le_log hp hlow
    have hu := Real.log_le_log (hp.trans_le hlow) hhigh
    rw [Real.log_rpow hx0] at hl
    rw [Real.log_mul (by positivity) hp.ne', Real.log_rpow hx0] at hu
    change r^n * _ ≤ Real.log x ∧ (r-1)*Real.log x ≤ _ at ih
    change r^(n+1) * _ ≤ Real.log (x+C*x^r) ∧ (r-1)*Real.log (x+C*x^r) ≤ _
    rw [pow_succ r n] at ih
    rw [pow_succ r (n+1), pow_succ r n]
    constructor
    · linarith only [hl, mul_le_mul_of_nonneg_left ih.1 hr0]
    · linarith only [mul_le_mul_of_nonneg_left hu (sub_nonneg.mpr hr.le),
        mul_le_mul_of_nonneg_left ih.2 hr0]

end GrowthOrder.Gaps
