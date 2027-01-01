import GrowthOrder.Bands
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv

/-! Signed Abel primitives. A derivative in the ray variable can insert
a zero of our choice in the material variable. Work at ray depths [1,2]
with visible material to the left of 0. -/
noncomputable section
namespace GrowthOrder.Layers

def weight : List ℝ → ℝ → ℝ
  | [], _ => 1
  | t::ts, x => (t-x)/(1-t)*weight ts x

def prim : List ℝ → ℝ → ℝ → ℝ → ℝ
  | [], p, z, x => (z-x)^(1-p)/(p-1)
  | t::ts, p, z, x => ((t-z)*prim ts p z x + prim ts (p-1) z x)/(1-t)

def term (ts : List ℝ) (p z : ℝ) (b : Band) :=
  b.s * (prim ts p z b.hi - prim ts p z b.lo)

def test (bs : List Band) (ts : List ℝ) (p z : ℝ) :=
  (bs.map (term ts p z)).sum

def Safe (p : ℝ) := ∀ n : ℕ, p ≠ n
variable {p z x : ℝ}

theorem Safe.down (hp : Safe p) : Safe (p-1) := by
  intro n he
  apply hp (n+1)
  rw [Nat.cast_succ]
  linarith

theorem Safe.half (n : ℕ) : Safe (1/2+n) := by
  intro m he
  have hn : (n:ℝ) < m := by linarith
  have hnm : n+1 ≤ m := by exact_mod_cast hn
  have hm : (n:ℝ)+1 ≤ m := by exact_mod_cast hnm
  linarith

theorem prim_x (ts : List ℝ) (hp : Safe p) (hz : x < z) :
    HasDerivAt (prim ts p z) (weight ts x * (z-x)^(-p)) x := by
  induction ts generalizing p with
  | nil =>
    have hn : p-1 ≠ 0 := sub_ne_zero.mpr (by simpa using hp 1)
    have h := (((hasDerivAt_id' x).const_sub z).rpow_const
      (p:=1-p) (Or.inl (sub_pos.mpr hz).ne')).div_const (p-1)
    simp only [prim,weight]
    convert h using 1
    rw [show 1-p-1 = -p by ring]
    field_simp
  | cons t ts ih =>
    have h := (((ih hp).const_mul (t-z)).add (ih hp.down)).div_const (1-t)
    simp only [prim,weight]
    convert h using 1
    rw [show -(p-1) = -p+1 by ring,Real.rpow_add_one (sub_pos.mpr hz).ne']
    ring

theorem prim_z (ts : List ℝ) (hp : Safe p) (hz : x < z) :
    HasDerivAt (fun y => prim ts p y x) (-p * prim ts (p+1) z x) z := by
  induction ts generalizing p with
  | nil =>
    have hn : p-1 ≠ 0 := sub_ne_zero.mpr (by simpa using hp 1)
    have hp0 : p ≠ 0 := by simpa using hp 0
    have h := (((hasDerivAt_id' z).sub_const x).rpow_const
      (p:=1-p) (Or.inl (sub_pos.mpr hz).ne')).div_const (p-1)
    simp only [prim]
    convert h using 1
    rw [show 1-(p+1) = 1-p-1 by ring,add_sub_cancel_right]
    field_simp
    ring
  | cons t ts ih =>
    have h := ((((hasDerivAt_id' z).const_sub t).mul (ih hp)).add
      (ih hp.down)).div_const (1-t)
    simp only [prim,add_sub_cancel_right]
    convert h using 1
    rw [sub_add_cancel]
    ring

theorem test_z (bs : List Band) (ts : List ℝ) (hp : Safe p)
    (hv : ∀ b ∈ bs, b.lo < z ∧ b.hi < z) :
    HasDerivAt (test bs ts p) (-p * test bs ts (p+1) z) z := by
  induction bs with
  | nil => simpa [test] using hasDerivAt_const z (0:ℝ)
  | cons b bs ih =>
    obtain ⟨hl,hr⟩ := hv b (by simp)
    have h := (((prim_z ts hp hr).sub (prim_z ts hp hl)).const_mul b.s).add
      (ih (fun d hd => hv d (List.mem_cons_of_mem _ hd)))
    simp only [test,term,List.map_cons,List.sum_cons]
    convert h using 1
    unfold test
    ring

theorem insert_test (bs : List Band) (ts : List ℝ) (t p z : ℝ) :
    test bs (t::ts) (p+1) z =
    (test bs ts p z - (z-t)*test bs ts (p+1) z)/(1-t) := by
  induction bs with
  | nil => simp [test]
  | cons b bs ih =>
    simp only [test,term,prim,add_sub_cancel_right,List.map_cons,List.sum_cons] at *
    rw [ih]
    ring

theorem test_nil (bs : List Band) (z : ℝ) :
    test bs [] (1/2) z = 2 * read bs z := by
  induction bs with
  | nil => simp [test,read]
  | cons b bs ih =>
    have h := ih
    simp only [test,read,term,prim,chord,List.map_cons,List.sum_cons] at *
    rw [h,show (1:ℝ)-1/2 = 1/2 by norm_num, ← Real.sqrt_eq_rpow,← Real.sqrt_eq_rpow]
    ring

end GrowthOrder.Layers
