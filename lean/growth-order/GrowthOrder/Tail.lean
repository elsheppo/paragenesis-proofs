import GrowthOrder.Moments

/-!
Control the finite difference without a Taylor series. If b = 1 - √(1-v),
then 2 b = v + b². In the recurrence for v^j b^p each child increases
2j+p, and total degree at least k is already small.
-/
noncomputable section
open Real
namespace GrowthOrder.Packets

variable {q m d : ℝ} {k : ℕ}

theorem jump_scale (k : ℕ) (a : ℝ) (f : ℕ → ℝ) :
    jump k (fun j => a*f j) = a*jump k f := by
  unfold jump
  rw [Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem jump_add (k : ℕ) (f g : ℕ → ℝ) :
    jump k (fun j => f j + g j) = jump k f + jump k g := by
  unfold jump
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  ring

def defect (v : ℝ) := 1-sqrt (1-v)

private theorem small (hv : 0 ≤ q) (hv' : q ≤ 1) :
    0 ≤ defect q ∧ defect q ≤ q ∧ 2*defect q = q+(defect q)^2 := by
  unfold defect
  have he := Real.sq_sqrt (sub_nonneg.mpr hv')
  have hs := Real.sqrt_nonneg (1-q)
  have ht : sqrt (1-q) ≤ 1 := by nlinarith only [he,hv,hs]
  refine ⟨by linarith,?_,by linarith only [he]⟩
  nlinarith only [he,hs,ht]

private theorem terms (k : ℕ) (hq : 0 ≤ q) (hu : q ≤ 1) (j p : ℕ) :
    |jump k (fun i => (q*node k i)^j * (defect (q*node k i))^p)| ≤ 2*k*q^k := by
  let v (i : ℕ) := q*node k i
  have h (i : ℕ) : 0 ≤ v i ∧ v i ≤ q :=
    ⟨mul_nonneg hq (node_range k i).1,mul_le_of_le_one_right hq (node_range k i).2⟩
  let f (j p i : ℕ) := (v i)^j * (defect (v i))^p
  change |jump k (f j p)| ≤ _
  by_cases high : k ≤ j+p
  · have hb (i : ℕ) : |f j p i| ≤ q^k := by
      obtain ⟨h0,h1,_⟩ := small (h i).1 ((h i).2.trans hu)
      unfold f
      rw [abs_of_nonneg (mul_nonneg (pow_nonneg (h i).1 _) (pow_nonneg h0 _))]
      refine le_trans ?_ (pow_le_pow_of_le_one hq hu high)
      rw [pow_add]
      exact mul_le_mul (pow_le_pow_left₀ (h i).1 (h i).2 _)
        (pow_le_pow_left₀ h0 (h1.trans (h i).2) _) (pow_nonneg h0 _) (by positivity)
    unfold jump
    refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
    calc
      _ ≤ ∑ _i ∈ Finset.range k, (q^k+q^k) := by
        apply Finset.sum_le_sum
        intro i _
        rw [abs_mul,abs_pow,abs_neg,abs_one,one_pow,one_mul]
        exact (abs_sub _ _).trans (add_le_add (hb _) (hb _))
      _ = _ := by simp; ring
  cases p with
  | zero =>
    have he : f j 0 = (fun i => q^j * node k i ^ j) := by
      funext i; simp [f,v,mul_pow]
    rw [he,jump_scale,moment (by omega : j < k),mul_zero,abs_zero]
    positivity
  | succ p =>
    have he : (fun i => 2 * f j (p+1) i) =
        (fun i => f (j+1) p i + f j (p+2) i) := by
      funext i
      obtain ⟨_,_,hd⟩ := small (h i).1 ((h i).2.trans hu)
      unfold f
      rw [pow_succ, pow_succ, show p+2 = (p+1)+1 from rfl, pow_succ, pow_succ]
      linarith only [congrArg (fun a : ℝ => (v i)^j * (defect (v i))^p * a) hd]
    have ht := congrArg (jump k) he
    rw [jump_scale,jump_add] at ht
    have hb : |2 * jump k (f j (p+1))| ≤ 2*k*q^k + 2*k*q^k := by
      rw [ht]
      exact (abs_add_le _ _).trans
        (add_le_add (terms k hq hu (j+1) p) (terms k hq hu j (p+2)))
    rw [abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 2)] at hb
    linarith only [hb]
termination_by 2*k - (2*j+p)
decreasing_by all_goals omega

/-- Half-chord response of the k-piece alternating example. -/
def response (k : ℕ) (m d : ℝ) := jump k (fun i => sqrt (d-m*node k i))

theorem quiet (k : ℕ) (hm : 0 ≤ m) (hd : d ≤ 0) : response k m d = 0 := by
  have hz (i : ℕ) : sqrt (d-m*node k i) = 0 :=
    sqrt_eq_zero_of_nonpos (sub_nonpos.mpr (hd.trans (mul_nonneg hm (node_range k i).1)))
  simp [response,jump,hz]

theorem tail (k : ℕ) (hm : 0 < m) (hd : m ≤ d) :
    |response k m d| ≤ sqrt d * (2*k*(m/d)^k) := by
  have h0 := hm.trans_le hd
  have h := terms k (div_nonneg hm.le h0.le) ((div_le_one h0).mpr hd) 0 1
  let f (i : ℕ) := defect (m/d*node k i)
  have he : response k m d = -sqrt d * jump k f := by
    rw [← jump_scale]
    unfold response jump
    apply Finset.sum_congr rfl
    intro i _
    have ht (j : ℕ) : sqrt (d-m*node k j) = sqrt d * (1-f j) := by
      unfold f defect
      rw [sub_sub_cancel,← Real.sqrt_mul h0.le]
      congr 1
      field_simp
    simp only [ht]
    ring
  simp only [pow_zero,one_mul,pow_one] at h
  rw [he,abs_mul,abs_neg,abs_of_nonneg (sqrt_nonneg d)]
  exact mul_le_mul_of_nonneg_left h (sqrt_nonneg d)

end GrowthOrder.Packets
