import GrowthOrder.Chord
import Mathlib.Data.Fintype.Pigeonhole

/-!
One terminal shell, known squared width, unknown location.
Ray designs can repeat offsets. Offsets are squared distances and must be nonnegative.
The detector may take any finite number of readings and sees the entire real continuum.
-/
noncomputable section
namespace GrowthOrder

/-- Fixed positions before a radius report arrives. -/
def Fixed (n : ℕ) (m t L H : ℝ) : Prop :=
  ∃ P : Fin n → ℝ, (∀ i, 0 ≤ P i) ∧
    ∀ Y : ℝ, L ≤ Y → Y ≤ H → ∃ i, t ≤ signal m Y (P i)

/-- The design may depend on the noisy report b but not on the true rim. -/
def Guided (n : ℕ) (m t L H e : ℝ) : Prop :=
  ∃ P : ℝ → Fin n → ℝ, (∀ b i, 0 ≤ P b i) ∧
    ∀ b Y : ℝ, L ≤ Y → Y ≤ H → |b-Y| ≤ e → ∃ i, t ≤ signal m Y (P b i)

variable {n : ℕ} {m t L H e : ℝ}

/-- Pigeonhole principle for arbitrary ray placement. Each ray can serve at
most one of n+1 witnesses even when the widths and thresholds vary. -/
theorem missed (r w cutoff : Fin (n+1) → ℝ)
    (apart : ∀ i j : Fin (n+1), i < j → ∀ p : ℝ,
      cutoff i ≤ signal (w i) (r i) p → cutoff j ≤ signal (w j) (r j) p → False)
    (P : Fin n → ℝ) :
    ∃ i, ∀ j, signal (w i) (r i) (P j) < cutoff i := by
  classical
  by_contra! hall
  choose f hf using hall
  obtain ⟨i,j,hne,he⟩ := Fintype.exists_ne_map_eq_of_card_lt f (by simp)
  have hi := hf i
  rw [he] at hi
  rcases lt_or_gt_of_ne hne with hij | hji
  · exact apart i j hij _ hi (hf j)
  · exact apart j i hji _ (hf j) hi

/-- A closed interval of length n*w is tiled by n closed subintervals.
The degenerate case w = 0 is intentional. -/
private theorem tile {w x : ℝ} (hn : 0 < n) (hx : 0 ≤ x) (h : x ≤ (n:ℝ)*w) :
    ∃ i : Fin n, (i.val : ℝ)*w ≤ x ∧ x ≤ (i.val : ℝ)*w + w := by
  induction n with
  | zero => omega
  | succ n ih =>
    rw [Nat.cast_succ, add_mul, one_mul] at h
    by_cases hb : 0 < n ∧ x ≤ (n:ℝ)*w
    · obtain ⟨i,hi⟩ := ih hb.1 hb.2
      exact ⟨i.castSucc, hi⟩
    · refine ⟨Fin.last n, ?_, h⟩
      change (n:ℝ)*w ≤ x
      by_cases hn' : 0 < n
      · exact le_of_not_ge (fun h' => hb ⟨hn', h'⟩)
      · have : n = 0 := by omega
        simpa [this] using hx

/-- Sharp finite covering law, with no implicit constants or asymptotic limit. -/
theorem fixed_iff (hn : 0 < n) (ht : 0 < t) (hbudget : t^2 ≤ m) (hL : m ≤ L) :
    Fixed n m t L H ↔ H - L ≤ (n:ℝ)*span m t := by
  have hm : 0 ≤ m := by nlinarith
  have hw := span_nonneg ht hbudget
  have hn' : 0 < (n:ℝ) := by exact_mod_cast hn
  constructor
  · rintro ⟨P, -, hP⟩
    by_contra! h
    let d := (H-L) / (n:ℝ)
    have hd : span m t < d := by
      apply (lt_div_iff₀ hn').mpr
      simpa [mul_comm] using h
    have hd0 : 0 ≤ d := hw.trans hd.le
    let r (i : Fin (n+1)) := L + (i.val:ℝ)*d
    have hgap (i j : Fin (n+1)) (hij : i < j) : span m t < r j - r i := by
      have hnat : i.val + 1 ≤ j.val := hij
      have hc : (i.val:ℝ) + 1 ≤ (j.val:ℝ) := by exact_mod_cast hnat
      unfold r
      nlinarith [mul_le_mul_of_nonneg_right hc hd0]
    have hsep : ∀ i j : Fin (n+1), i < j → ∀ p : ℝ,
        t ≤ signal m (r i) p → t ≤ signal m (r j) p → False := by
      intro i j hij p hi hj
      have hlo := ((visible_iff hm ht).mp hi).1
      have hhi := ((visible_iff hm ht).mp hj).2
      have hv := hgap i j hij
      unfold span at hv
      linarith
    obtain ⟨i,hi⟩ := missed r (fun _ => m) (fun _ => t) hsep P
    have hl : L ≤ r i := le_add_of_nonneg_right (mul_nonneg (Nat.cast_nonneg _) hd0)
    have hu : r i ≤ H := by
      have hnat : i.val ≤ n := Nat.le_of_lt_succ i.isLt
      have hc : (i.val:ℝ) ≤ (n:ℝ) := by exact_mod_cast hnat
      have hlast : (n:ℝ)*d = H-L := mul_div_cancel₀ _ hn'.ne'
      unfold r
      linarith [mul_le_mul_of_nonneg_right hc hd0]
    obtain ⟨j,hj⟩ := hP _ hl hu
    exact not_lt_of_ge hj (hi j)
  · intro h
    refine ⟨fun i => L + (i.val:ℝ)*span m t - t^2, ?_, ?_⟩
    · intro i
      have hp := mul_nonneg (Nat.cast_nonneg (α := ℝ) i.val) hw
      dsimp
      linarith
    · intro Y hY hY'
      obtain ⟨i,hlo,hhi⟩ := tile (w := span m t) (x := Y-L) hn
        (sub_nonneg.mpr hY) (by linarith)
      refine ⟨i, (visible_iff hm ht).mpr ?_⟩
      dsimp
      unfold span at *
      constructor <;> linarith

/-- Sharp two-stage law. A report with adversarial error e replaces the
location range by exactly min(H-L, 2e). The design is chosen before the
unknown true rim, for every report including the endpoints. -/
theorem guided_iff (hn : 0 < n) (ht : 0 < t) (hbudget : t^2 ≤ m)
    (hL : m ≤ L) :
    Guided n m t L H e ↔ min (H - L) (2*e) ≤ (n:ℝ)*span m t := by
  constructor
  · rintro ⟨P,hpos,hP⟩
    let w := min (H - L) (2*e)
    have h : Fixed n m t L (L+w) := by
      refine ⟨P (L+e), hpos _, ?_⟩
      intro Y hy hu
      have hw : w ≤ H - L := min_le_left _ _
      have he' : w ≤ 2*e := min_le_right _ _
      exact hP _ _ hy (by linarith) (abs_le.mpr ⟨by linarith, by linarith⟩)
    have hw' := (fixed_iff hn ht hbudget hL).mp h
    change w ≤ _
    linarith
  · intro h
    have hs (b : ℝ) : Fixed n m t (max L (b-e)) (min H (b+e)) := by
      apply (fixed_iff hn ht hbudget (hL.trans (le_max_left _ _))).mpr
      refine le_trans (le_min ?_ ?_) h
      · exact sub_le_sub (min_le_left _ _) (le_max_left _ _)
      · linarith [min_le_right H (b+e), le_max_right L (b-e)]
    unfold Fixed at hs
    choose P hp using hs
    refine ⟨P, fun b => (hp b).1, ?_⟩
    intro b Y hl hu hby
    obtain ⟨hbl,hbu⟩ := abs_le.mp hby
    exact (hp b).2 Y (max_le hl (by linarith)) (le_min hu (by linarith))

end GrowthOrder
