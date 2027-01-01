import GrowthOrder.Tail
import GrowthOrder.Doublet

/-!
Squared depth in units δ^a. The common phase cancels, leaving disjoint
signed bands. At most k+1 runs are possible. If there are k+1 then both
ends must be occupied, since each interior run uses two switches in total.
-/
noncomputable section
namespace GrowthOrder.Layers
open Packets Gaps

structure Band where
  lo : ℝ
  hi : ℝ
  s : ℝ

def Band.good (T : ℝ) (b : Band) :=
  0 ≤ b.lo ∧ b.lo < b.hi ∧ b.hi ≤ T ∧ |b.s| = 1

def Band.dose (a : ℝ) (b : Band) := b.hi^(1/a) - b.lo^(1/a)

def chord (z : ℝ) (b : Band) :=
  b.s * (Real.sqrt (z-b.lo) - Real.sqrt (z-b.hi))

def read (bs : List Band) (z : ℝ) := (bs.map (chord z)).sum

def Ordered (bs : List Band) := bs.Pairwise (fun b d => b.hi ≤ d.lo)

structure Profile (k : ℕ) (a T : ℝ) (bs : List Band) : Prop where
  good : ∀ b ∈ bs, Band.good T b
  ord : Ordered bs
  count : bs.length ≤ k+1
  ends : bs.length = k+1 →
    (∃ b ∈ bs, b.lo = 0) ∧ (∃ b ∈ bs, b.hi = T)
  different : 1 ≤ (bs.map (Band.dose a)).sum

def edge (k : ℕ) (x m : ℝ) (j : ℕ) := x + m * node k j

def stripe (k : ℕ) (x m : ℝ) (j : ℕ) : Band :=
  ⟨edge k x m j,edge k x m (j+1),(-1:ℝ)^j⟩

def alternating (k : ℕ) (x m : ℝ) := (List.range k).map (stripe k x m)

/-- Any study class inside the signed-band envelope and containing the
alternating two-label examples has the same ray law. -/
structure Class (k : ℕ) (a T : ℝ) where
  accept : List Band → Prop
  sound : ∀ bs, accept bs → Profile k a T bs
  hard : ∀ x : ℝ, 1 ≤ x → x + widthAt a x ≤ T →
    accept (alternating k x (widthAt a x))

variable {a T x m z : ℝ} {k n : ℕ}

def Scans (family : Class k a T) (n : ℕ) (ρ c : ℝ) : Prop :=
  ∃ p : Fin n → ℝ, (∀ i, 0 ≤ p i ∧ p i ≤ (1+ρ)*T) ∧
    ∀ bs, family.accept bs → ∃ i, c ≤ |read bs (p i)|

theorem alternating_read (k : ℕ) (x m z : ℝ) :
    read (alternating k x m) z = response k m (z-x) := by
  unfold read alternating
  have bridge (l : ℕ) (f : ℕ → ℝ) :
      ((List.range l).map f).sum = ∑ i ∈ Finset.range l, f i := by
    induction l with
    | zero => simp
    | succ l ih => simp [List.range_succ,Finset.sum_range_succ,ih]
  rw [List.map_map,bridge]
  unfold response jump
  apply Finset.sum_congr rfl
  intro j _
  simp only [Function.comp_apply,chord,stripe,edge,sub_add_eq_sub_sub]

theorem root_cancel (ha : 1 ≤ a) (hx : 0 ≤ x) : (x^(1/a))^a = x := by
  rw [← Real.rpow_mul hx, one_div_mul_cancel (by linarith : a ≠ 0),Real.rpow_one]

theorem pow_cancel (ha : 1 ≤ a) (hx : 0 ≤ x) : (x^a)^(1/a) = x := by
  rw [← Real.rpow_mul hx, mul_one_div_cancel (by linarith : a ≠ 0),Real.rpow_one]

theorem ends_at (ha : 1 ≤ a) (hx : 0 ≤ x) :
    (x + widthAt a x)^(1/a) = x^(1/a)+1 := by
  rw [widthAt,add_sub_cancel,pow_cancel ha (by positivity)]

theorem width_pos (ha : 1 ≤ a) (hx : 0 ≤ x) : 0 < widthAt a x := by
  have h' := Real.rpow_lt_rpow (Real.rpow_nonneg hx (1/a))
    (show x^(1/a) < x^(1/a) + 1 by linarith) (by linarith : 0 < a)
  rw [root_cancel ha hx] at h'
  exact sub_pos.mpr h'

theorem alt_profile (ha : 1 ≤ a) (hk : 0 < k) (hx : 1 ≤ x)
    (ht : x + widthAt a x ≤ T) :
    Profile k a T (alternating k x (widthAt a x)) := by
  let m := widthAt a x
  have hx0 := zero_le_one.trans hx
  have hm : 0 < m := width_pos ha hx0
  have hs (i j : ℕ) (hi : i < j) (hj : j ≤ k) : edge k x m i < edge k x m j :=
    add_lt_add_left (mul_lt_mul_of_pos_left (node_strict hi hj) hm) _
  have hl (j : ℕ) : 0 ≤ edge k x m j ∧ edge k x m j ≤ T :=
    ⟨add_nonneg hx0 (mul_nonneg hm.le (node_range k j).1),
      (add_le_add_left (mul_le_of_le_one_right hm.le (node_range k j).2) x).trans ht⟩
  change Profile k a T ((List.range k).map (stripe k x m))
  constructor
  · intro b hb
    obtain ⟨i,hi,rfl⟩ := List.mem_map.mp hb
    exact ⟨(hl i).1,hs i (i+1) (by omega) (List.mem_range.mp hi),(hl _).2,
      by simp [stripe,abs_pow]⟩
  · unfold Ordered
    rw [List.pairwise_map]
    have hp := List.pairwise_lt_range (n:=k)
    refine List.Pairwise.imp_of_mem ?_ hp
    intro i j _ hj hij
    have hjk := List.mem_range.mp hj
    change edge k x m (i+1) ≤ edge k x m j
    rcases (show i+1 ≤ j by omega).eq_or_lt with he|he
    · rw [he]
    exact (hs _ _ he hjk.le).le
  · simp
  · simp
  · rw [List.map_map]
    have tel (l : ℕ) :
        ((List.range l).map (Band.dose a ∘ stripe k x m)).sum =
        (edge k x m l)^(1/a) - (edge k x m 0)^(1/a) := by
      induction l with
      | zero => simp
      | succ l ih =>
        rw [List.range_succ,List.map_append,List.sum_append,ih]
        simp only [List.map_singleton,List.sum_singleton,Function.comp_apply,Band.dose,stripe]
        ring
    rw [tel,edge,edge,node_zero,node_last hk,mul_one,mul_zero,add_zero,ends_at ha hx0]
    linarith

def envelope (ha : 1 ≤ a) (hk : 0 < k) (T : ℝ) : Class k a T where
  accept := Profile k a T
  sound := fun _ h => h
  hard := fun _ hx ht => alt_profile ha hk hx ht

end GrowthOrder.Layers
