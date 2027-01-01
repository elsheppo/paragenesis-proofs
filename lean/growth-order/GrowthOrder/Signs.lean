import GrowthOrder.Eliminate

/-! A sign change costs a single factor. We may put its zero at either
edge of the intervening gap. -/
noncomputable section
namespace GrowthOrder.Layers
open Set

theorem wt_left {ts : List ℝ} {x : ℝ} (h : ∀ t ∈ ts, x ≤ t ∧ t ≤ 0) :
    0 ≤ weight ts x := by
  induction ts with
  | nil => simp [weight]
  | cons t ts ih =>
    obtain ⟨hl,hr⟩ := h t (by simp)
    rw [weight]
    exact mul_nonneg (div_nonneg (sub_nonneg.mpr hl) (by linarith))
      (ih (fun v hv => h v (by simp [hv])))

def SameSign (bs : List Band) (ts : List ℝ) (s : ℝ) : Prop :=
  ∀ b ∈ bs, ∀ x ∈ Icc b.lo b.hi, 0 ≤ s * b.s * weight ts x

def cut (left : Bool) (b d : Band) := if left then b.hi else d.lo

structure Aligned (bs : List Band) (ts : List ℝ) (s : ℝ) (side : Bool) : Prop where
  count : ts.length+1 ≤ bs.length
  signs : SameSign bs ts s
  outside : ∀ t ∈ ts, t ≤ 0 ∧ ∀ b ∈ bs, b.hi ≤ t ∨ t ≤ b.lo
  all : ts.length+1 = bs.length →
    ∀ b ∈ bs, ∀ d ∈ bs, b.hi ≤ d.lo → cut side b d ∈ ts

theorem alignment (side : Bool) (b : Band) (bs : List Band)
    (ho : Ordered (b::bs)) (hb : Behind (b::bs)) (hs : ∀ d ∈ b::bs, |d.s| = 1) :
    ∃ ts, Aligned (b::bs) ts b.s side ∧ ∀ t ∈ ts, b.hi ≤ t := by
  induction bs generalizing b with
  | nil =>
    refine ⟨[], ⟨by simp, ?_, by simp, ?_⟩,by simp⟩
    · intro d hd x _
      have := List.mem_singleton.mp hd; subst d
      simpa [weight] using mul_self_nonneg b.s
    · intro _ d hd f hf h
      have := List.mem_singleton.mp hd; subst d
      have := List.mem_singleton.mp hf; subst f
      exact (not_le_of_gt (hb b (by simp)).1 h).elim
  | cons d bs ih =>
    obtain ⟨hle,hord⟩ := List.pairwise_cons.mp ho
    have sub (f : Band) (hf : f ∈ d::bs) : f ∈ b::d::bs := List.mem_cons_of_mem _ hf
    obtain ⟨ts,ht,hmin⟩ := ih d hord (fun f hf => hb f (sub f hf)) (fun f hf => hs _ (sub f hf))
    have hbd := hle d (by simp)
    have hd := hb d (by simp)
    have dlo (f : Band) (hf : f ∈ d::bs) : d.lo ≤ f.lo := by
      rcases List.mem_cons.mp hf with rfl|h
      · exact le_rfl
      exact hd.1.le.trans ((List.pairwise_cons.mp hord).1 f h)
    have head (us : List ℝ) (h : ∀ t ∈ us, b.hi ≤ t ∧ t ≤ 0)
        (x : ℝ) (hx : x ∈ Icc b.lo b.hi) : 0 ≤ b.s*b.s*weight us x :=
      mul_nonneg (mul_self_nonneg _) (wt_left (fun t ht' =>
        ⟨hx.2.trans (h t ht').1,(h t ht').2⟩))
    have old (t : ℝ) (h : t ∈ ts) : b.hi ≤ t ∧ t ≤ 0 :=
      ⟨hbd.trans (hd.1.le.trans (hmin t h)),(ht.outside t h).1⟩
    have outside (t : ℝ) (h : t ∈ ts) :
        t ≤ 0 ∧ ∀ f ∈ b::d::bs, f.hi ≤ t ∨ t ≤ f.lo := by
      refine ⟨(old t h).2,?_⟩
      intro f hf
      rcases List.mem_cons.mp hf with rfl|h'
      · exact Or.inl (old _ h).1
      exact (ht.outside t h).2 f h'
    have hn := ht.count
    by_cases eq : b.s = d.s
    · refine ⟨ts,⟨by simp only [List.length_cons] at *; omega, ?_,outside,?_⟩,
        fun t h => (old t h).1⟩
      · intro f hf
        rcases List.mem_cons.mp hf with h|h
        · subst f; exact head _ old
        rw [eq]
        exact ht.signs _ h
      · simp only [List.length_cons] at *
        intro h
        omega
    have flip : b.s = -d.s := by
      rcases (abs_eq (by norm_num : (0:ℝ) ≤ 1)).mp (hs b (by simp)) with h|h <;>
        rcases (abs_eq (by norm_num : (0:ℝ) ≤ 1)).mp (hs d (by simp)) with g|g <;>
        first | linarith | exact (eq (h.trans g.symm)).elim
    let t := cut side b d
    have hl : b.hi ≤ t := by unfold t cut; split <;> first | exact hbd | exact le_rfl
    have hr : t ≤ d.lo := by unfold t cut; split <;> first | exact hbd | exact le_rfl
    have ht0 := hr.trans (hd.1.le.trans hd.2)
    have hnew (v : ℝ) (hv : v ∈ t::ts) : b.hi ≤ v ∧ v ≤ 0 := by
      rcases List.mem_cons.mp hv with rfl|h
      · exact ⟨hl,ht0⟩
      exact old _ h
    refine ⟨t::ts, ⟨by simp only [List.length_cons] at *; omega,?_,?_,?_⟩,
      fun v hv => (hnew _ hv).1⟩
    · intro f hf
      rcases List.mem_cons.mp hf with h|h
      · subst f; exact head _ hnew
      intro x hx
      have htx := hr.trans ((dlo _ h).trans hx.1)
      have hmul := mul_nonneg (div_nonneg (sub_nonneg.mpr htx)
        (by linarith : 0 ≤ 1-t)) (ht.signs f h x hx)
      rw [flip,weight]
      convert hmul using 1
      ring
    · intro v hv
      rcases List.mem_cons.mp hv with hv|hv
      · subst v
        refine ⟨ht0,?_⟩
        intro f hf
        rcases List.mem_cons.mp hf with hf|hf
        · subst f; exact Or.inl hl
        exact Or.inr (hr.trans (dlo _ hf))
      exact outside v hv
    · intro h f hf g hg hfg
      have he : ts.length + 1 = (d::bs).length := by
        simp only [List.length_cons] at *
        omega
      have hf' := (hb f hf).1
      rcases List.mem_cons.mp hg with hg|hg
      · subst g
        rcases List.mem_cons.mp hf with hf|hf
        · subst f; exact (not_le_of_gt hf' hfg).elim
        linarith only [hle f hf,hf',hfg,(hb b (by simp)).1]
      rcases List.mem_cons.mp hf with hf|hf
      · subst f
        by_cases sh : side = true
        · exact List.mem_cons.mpr (Or.inl (by simp [t,cut,sh]))
        rcases List.mem_cons.mp hg with hg|hg
        · subst g; exact List.mem_cons.mpr (Or.inl rfl)
        have hm := (List.pairwise_cons.mp hord).1 _ hg
        have := ht.all he d (by simp) g (by simp [hg]) hm
        simp only [cut,sh,if_false] at this ⊢
        exact List.mem_cons_of_mem _ this
      exact List.mem_cons_of_mem _ (ht.all he f hf g hg hfg)

end GrowthOrder.Layers
