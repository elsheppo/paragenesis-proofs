import GrowthOrder.Gaps
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Real.Sqrt

/-! Exact signed cancellation for any number of switches. -/
noncomputable section
open Real
namespace GrowthOrder.Packets

def node (k j : ℕ) := (1 - cos ((j : ℝ) * (π / k))) / 2

def jump (n : ℕ) (f : ℕ → ℝ) :=
  ∑ j ∈ Finset.range n, (-1:ℝ)^j * (f j - f (j+1))

theorem node_zero (k : ℕ) : node k 0 = 0 := by simp [node]

theorem node_last {k : ℕ} (hk : 0 < k) : node k k = 1 := by
  have h : 0 < (k:ℝ) := by exact_mod_cast hk
  unfold node
  rw [mul_div_cancel₀ _ h.ne',cos_pi]
  norm_num

theorem node_range (k j : ℕ) : 0 ≤ node k j ∧ node k j ≤ 1 := by
  unfold node
  constructor
  · linarith only [cos_le_one ((j:ℝ)*(π/k))]
  · linarith only [neg_one_le_cos ((j:ℝ)*(π/k))]

theorem node_strict {i j k : ℕ} (hij : i < j) (hj : j ≤ k) : node k i < node k j := by
  have hk : 0 < k := by omega
  have hk' : 0 < (k:ℝ) := by exact_mod_cast hk
  have h : (i:ℝ)*(π/k) < (j:ℝ)*(π/k) :=
    mul_lt_mul_of_pos_right (by exact_mod_cast hij) (by positivity)
  have h' : (j:ℝ)*(π/k) ≤ π := by
    rw [← mul_div_assoc,div_le_iff₀ hk',mul_comm π]
    exact mul_le_mul_of_nonneg_right (by exact_mod_cast hj) pi_pos.le
  have t := strictAntiOn_cos (show (i:ℝ)*(π/k) ∈ Set.Icc 0 π from
    ⟨by positivity,h.le.trans h'⟩) ⟨by positivity,h'⟩ h
  unfold node
  linarith only [t]

private theorem trig (x w : ℝ) :
    (1+cos w) * (cos x-cos (x+w)) = sin w * (sin x+sin (x+w)) := by
  rw [sin_add, cos_add]
  linarith only [congrArg (fun a : ℝ => cos x*a) (sin_sq_add_cos_sq w)]

private theorem telescope (n : ℕ) (w : ℝ) :
    (1+cos w) * jump n (fun j => cos (j*w)) =
      -(-1:ℝ)^n * sin (n*w) * sin w := by
  induction n with
  | zero => simp [jump]
  | succ n ih =>
    unfold jump at *
    rw [Finset.sum_range_succ, mul_add,ih]
    simp only [Nat.cast_succ,add_mul,one_mul,pow_succ]
    linarith only [congrArg (fun a : ℝ => (-1:ℝ)^n*a) (trig (n*w) w)]

theorem cos_cancel {i k : ℕ} (hi : i < k) :
    jump k (fun j => cos (i*(j*(π/k)))) = 0 := by
  have hk : 0 < (k:ℝ) := by exact_mod_cast (show 0 < k by omega)
  let w : ℝ := i * (π/k)
  have hw : w < π := by
    unfold w
    rw [← mul_div_assoc,div_lt_iff₀ hk,mul_comm π]
    exact mul_lt_mul_of_pos_right (by exact_mod_cast hi) pi_pos
  have hcos := strictAntiOn_cos (show w ∈ Set.Icc 0 π from
    ⟨by unfold w; positivity,hw.le⟩) ⟨pi_pos.le,le_rfl⟩ hw
  rw [cos_pi] at hcos
  have h := telescope k w
  rw [show k*w = (i:ℝ)*π by unfold w; field_simp, sin_nat_mul_pi, mul_zero,zero_mul] at h
  rw [show (fun j : ℕ => cos (i*(j*(π/k)))) = (fun j : ℕ => cos (j*w)) by
    funext j; unfold w; congr 1; ring]
  exact (mul_eq_zero.mp h).resolve_left (by linarith only [hcos])

private theorem lin (k : ℕ) (a b c : ℝ) (f g h : ℕ → ℝ) :
    jump k (fun j => a*f j + b*g j + c*h j) =
    a*jump k f + b*jump k g + c*jump k h := by
  unfold jump
  rw [Finset.mul_sum,Finset.mul_sum,Finset.mul_sum,← Finset.sum_add_distrib,
    ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  ring

theorem cancel {k n i : ℕ} (h : n+i < k) :
    jump k (fun j => (node k j)^n * cos (i*(j*(π/k)))) = 0 := by
  induction n generalizing i with
  | zero => simpa using cos_cancel (show i < k by omega)
  | succ n ih =>
    let f (i j : ℕ) := (node k j)^n * cos (i*(j*(π/k)))
    let e := if i = 0 then 1 else i-1
    have he : n+e < k := by unfold e; split <;> omega
    have heq (x : ℝ) : cos ((e:ℝ)*x) = cos ((i:ℝ)*x-x) := by
      unfold e
      split
      · subst i; simp
      · rw [Nat.cast_sub (by omega : 1 ≤ i),Nat.cast_one,sub_mul,one_mul]
    have eq : (fun j : ℕ => (node k j)^(n+1) * cos (i*(j*(π/k)))) =
        (fun j => (1/2:ℝ)*f i j + (-1/4:ℝ)*f (i+1) j + (-1/4:ℝ)*f e j) := by
      funext j
      unfold f
      rw [pow_succ,heq,Nat.cast_succ,add_mul,one_mul,cos_add,cos_sub]
      unfold node
      ring
    rw [eq,lin]
    have hz (v : ℕ) (hv : n+v < k) : jump k (f v) = 0 := ih hv
    rw [hz i (by omega),hz (i+1) (by omega),hz e he]
    ring

theorem moment {k n : ℕ} (hn : n < k) :
    jump k (fun j => (node k j)^n) = 0 := by
  simpa using cancel (i:=0) (by omega : n+0 < k)

end GrowthOrder.Packets
