import GrowthOrder.Relative

/-!
A sharp, constructive covering result on the real line. For every z in [l,h]
one must place a point in the closed interval [z, f(z)]. The upper endpoint
is continuous, nondecreasing and never to the left of z.
-/
noncomputable section
namespace GrowthOrder

variable {f : ℝ → ℝ} {n : ℕ} {l h : ℝ}

private theorem advance (hf : ∀ z, z ≤ f z) (x : ℝ) (n : ℕ) :
    x ≤ f^[n] x := by
  induction n with
  | zero => exact le_rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply']
    exact ih.trans (hf _)

/-- Greedy construction. Place successive points at f(l), f(f(l)), ...
Every point can be clipped at h without missing an interval. -/
theorem greedy_hit (hf : Monotone f) (hn : 0 < n) (reach : h ≤ f^[n] l)
    (z : ℝ) (hz : l ≤ z) (hz' : z ≤ h) :
    ∃ i : Fin n, z ≤ min h (f^[i.val+1] l) ∧ min h (f^[i.val+1] l) ≤ f z := by
  induction n generalizing l with
  | zero => omega
  | succ n ih =>
    by_cases hfirst : z ≤ f l
    · refine ⟨0, ?_⟩
      change z ≤ min h (f l) ∧ min h (f l) ≤ f z
      exact ⟨le_min hz' hfirst, (min_le_right _ _).trans (hf hz)⟩
    · rw [Function.iterate_succ_apply] at reach
      have hn' : 0 < n := by
        by_contra! he
        have hzero : n = 0 := by omega
        rw [hzero, Function.iterate_zero_apply] at reach
        exact hfirst (hz'.trans reach)
      obtain ⟨i,hi⟩ := ih hn' reach (le_of_not_ge hfirst)
      refine ⟨i.succ, ?_⟩
      change z ≤ min h (f^[i.val+1+1] l) ∧ min h (f^[i.val+1+1] l) ≤ f z
      rw [Function.iterate_succ_apply]
      exact hi

/-- No n points can beat the greedy reach, including arbitrary real locations.
Continuity handles the closed endpoint when removing the first point. -/
theorem reach_bound (hc : Continuous f) (hf : ∀ z, z ≤ f z)
    (hl : l ≤ h) (q : Fin n → ℝ)
    (hit : ∀ z, l ≤ z → z ≤ h → ∃ i, z ≤ q i ∧ q i ≤ f z) :
    h ≤ f^[n] l := by
  induction n generalizing l with
  | zero =>
    obtain ⟨i,_⟩ := hit _ le_rfl hl
    exact Fin.elim0 i
  | succ n ih =>
    rw [Function.iterate_succ_apply]
    by_cases hend : h ≤ f l
    · exact hend.trans (advance hf _ _)
    obtain ⟨i,_,hi⟩ := hit l le_rfl hl
    have hsub : Set.Ioc (f l) h ⊆ {v : ℝ | h ≤ f^[n] v} := by
      intro v hv
      apply ih hv.2 (fun j => q (i.succAbove j))
      intro z hz hz'
      have hlt := hv.1.trans_le hz
      obtain ⟨j,hj,hj'⟩ := hit z ((hf l).trans hlt.le) hz'
      have hne : j ≠ i := by
        intro heq
        subst j
        exact (not_le_of_gt hlt) (hj.trans hi)
      obtain ⟨k,hk⟩ := Fin.exists_succAbove_eq hne
      refine ⟨k, ?_⟩
      dsimp only
      rw [hk]
      exact ⟨hj,hj'⟩
    have hc' := closure_minimal hsub (isClosed_le continuous_const (hc.iterate n))
    have hlt := lt_of_not_ge hend
    rw [closure_Ioc hlt.ne] at hc'
    exact hc' ⟨le_rfl, hlt.le⟩

end GrowthOrder
