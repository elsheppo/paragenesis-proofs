import GrowthOrder.Gaps
import Mathlib.Data.Real.Sqrt

/-!
Two programs with at most two switches. One writes A on the first half
of a squared-radius interval and the other writes A on the second half.
Use dose units δ and squared-depth units δ^a. In these units a disagreement
of one dose unit beginning at x^(1/a) has the width below.
-/
noncomputable section
namespace GrowthOrder.Gaps

def widthAt (a x : ℝ) := (x^(1/a) + 1)^a - x
def widthFactor (a : ℝ) := a * (2:ℝ)^(a-1)

/-- Absolute difference in the two half chords. d is depth past the near edge. -/
def doublet (m d : ℝ) :=
  |Real.sqrt d - 2 * Real.sqrt (d-m/2) + Real.sqrt (d-m)|

variable {m d c a C x : ℝ}

theorem width_bounds (ha : 1 ≤ a) (hx : 1 ≤ x) :
    0 ≤ widthAt a x ∧ widthAt a x ≤ widthFactor a * x^((a-1)/a) := by
  have ha0 : 0 < a := by linarith
  have hx0 : 0 < x := by linarith
  let u := x^(1/a)
  have hu : 1 ≤ u := Real.one_le_rpow hx (by positivity)
  have hu0 : 0 < u := by linarith
  have hp : 0 < u+1 := by linarith
  have hu' : u^a = x := by
    unfold u
    rw [← Real.rpow_mul hx0.le, one_div_mul_cancel ha0.ne', Real.rpow_one]
  have hr : u^(a-1) = x^((a-1)/a) := by
    unfold u
    rw [← Real.rpow_mul hx0.le]
    congr 1
    ring
  change 0 ≤ (u+1)^a-x ∧ (u+1)^a-x ≤ _
  constructor
  · have h := Real.rpow_le_rpow hu0.le (show u ≤ u+1 by linarith) ha0.le
    rw [hu'] at h
    exact sub_nonneg.mpr h
  · have hb := one_add_mul_self_le_rpow_one_add
      (s := -1/(u+1)) ((le_div_iff₀ hp).mpr (by linarith)) ha
    have heq : 1 + -1/(u+1) = u/(u+1) := by field_simp
    rw [heq, Real.div_rpow hu0.le hp.le, hu'] at hb
    have hbasic : (u+1)^a-x ≤ a*(u+1)^(a-1) := by
      rw [Real.rpow_sub hp, Real.rpow_one]
      have hmul := (le_div_iff₀ (Real.rpow_pos_of_pos hp a)).mp hb
      field_simp at hmul ⊢
      apply (le_div_iff₀ hp).mpr
      linarith only [(div_le_iff₀ hp).mp hmul]
    have h := Real.rpow_le_rpow hp.le (show u+1 ≤ 2*u by linarith) (sub_nonneg.mpr ha)
    rw [Real.mul_rpow (by norm_num : (0:ℝ) ≤ 2) hu0.le, hr] at h
    unfold widthFactor
    rw [mul_assoc]
    exact hbasic.trans (mul_le_mul_of_nonneg_left h ha0.le)

/-- Exact cancellation identity followed by the far-field estimate.
Squaring avoids fractional powers of a possibly very short interval. -/
theorem doublet_sandwich (hm : 0 ≤ m) (hd : m ≤ d) :
    256*(doublet m d)^2 * (d-m)^3 ≤ m^4 ∧ m^4 ≤ 256*(doublet m d)^2*d^3 := by
  let u := Real.sqrt d
  let v := Real.sqrt (d-m/2)
  let w := Real.sqrt (d-m)
  have hu : 0 ≤ u := Real.sqrt_nonneg _
  have hv : 0 ≤ v := Real.sqrt_nonneg _
  have hw : 0 ≤ w := Real.sqrt_nonneg _
  have hvu : v ≤ u := Real.sqrt_le_sqrt (by linarith)
  have hwv : w ≤ v := Real.sqrt_le_sqrt (by linarith)
  have hu2 : u^2 = d := Real.sq_sqrt (by linarith)
  have hv2 : v^2 = d-m/2 := Real.sq_sqrt (by linarith)
  have hw2 : w^2 = d-m := Real.sq_sqrt (by linarith)
  let D := (u+v)*(v+w)*(u+w)
  have identity : (u-2*v+w)*D = -(m^2/2) := by
    calc
      _ = ((u^2-v^2)*(v+w) - (v^2-w^2)*(u+v))*(u+w) := by unfold D; ring
      _ = (m/2)*(w^2-u^2) := by
        rw [show u^2-v^2 = m/2 by linarith, show v^2-w^2 = m/2 by linarith]
        ring
      _ = _ := by rw [hw2, hu2]; ring
  have hD : (2*w)^3 ≤ D := by
    have h1 : 2*w ≤ u+v := by linarith
    have h2 : 2*w ≤ v+w := by linarith
    have h3 : 2*w ≤ u+w := by linarith
    rw [show (2*w)^3 = 2*w*(2*w)*(2*w) by ring]
    exact mul_le_mul (mul_le_mul h1 h2 (by positivity) (by positivity)) h3 (by positivity) (by positivity)
  have hD0 : 0 ≤ D := (pow_nonneg (show 0 ≤ 2*w by positivity) 3).trans hD
  have hid := congrArg abs identity
  rw [abs_mul, abs_of_nonneg hD0, abs_neg, abs_of_nonneg (by positivity : 0 ≤ m^2/2)] at hid
  have hD' : D ≤ (2*u)^3 := by
    have h1 : u+v ≤ 2*u := by linarith
    have h2 : v+w ≤ 2*u := by linarith
    have h3 : u+w ≤ 2*u := by linarith
    rw [show (2*u)^3 = (2*u)*(2*u)*(2*u) by ring]
    exact mul_le_mul (mul_le_mul h1 h2 (by positivity) (by positivity)) h3
      (by positivity) (by positivity)
  change doublet m d * D = m^2/2 at hid
  have hs : 0 ≤ doublet m d := abs_nonneg _
  have hl := pow_le_pow_left₀ (mul_nonneg hs (pow_nonneg (show 0 ≤ 2*w by positivity) 3))
    ((mul_le_mul_of_nonneg_left hD hs).trans hid.le) 2
  have hh := pow_le_pow_left₀ (show 0 ≤ m^2/2 by positivity)
    (hid.ge.trans (mul_le_mul_of_nonneg_left hD' hs)) 2
  constructor
  · rw [← hw2]
    linarith only [hl, show 0 ≤ m^4 by positivity]
  · have heq : d^3 = u^6 := by rw [← hu2]; ring
    rw [heq]
    linarith only [hh]

/-- A looser form retained for the all-exponent estimates. -/
theorem doublet_size (hm : 0 ≤ m) (hd : m ≤ d) :
    (doublet m d)^2 * (d-m)^3 ≤ m^4 ∧ m^4 ≤ 256*(doublet m d)^2*d^3 := by
  obtain ⟨hl,hu⟩ := doublet_sandwich hm hd
  exact ⟨by linarith only [hl, pow_nonneg hm 4], hu⟩

theorem far_doublet (hm : 0 ≤ m) (hd : 2*m ≤ d) (hc : 0 < c)
    (hit : c ≤ doublet m d) : c^2 * d^3 ≤ 8 * m^4 := by
  have hmd : m ≤ d := by linarith
  have hsq := (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hc.le hit 2)
    (pow_nonneg (sub_nonneg.mpr hmd) 3)).trans (doublet_size hm hmd).1
  have hcube := pow_le_pow_left₀ (show 0 ≤ d by linarith)
    (show d ≤ 2*(d-m) by linarith) 3
  linarith only [hsq, mul_le_mul_of_nonneg_left hcube (sq_nonneg c)]

end GrowthOrder.Gaps
