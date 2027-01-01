import GrowthOrder.Signs

noncomputable section
namespace GrowthOrder.Layers
open Set

variable {s M w x t z : ℝ} {k : ℕ} {b : Band} {bs : List Band} {ts : List ℝ}

def factor (M : ℝ) := 1/(32*(M+4))

theorem factors (hM : 1 ≤ M) : 0 < factor M ∧ factor M ≤ 1 := by
  unfold factor
  constructor
  · positivity
  · rw [div_le_iff₀ (by positivity : (0:ℝ) < 32*(M+4))]
    linarith

theorem one_factor (hM : 1 ≤ M) (hx : -M-1 ≤ x) (ht : t ≤ 0)
    (hw : 0 ≤ w) (hw' : w ≤ 1) (hd : w/32 ≤ |t-x|) :
    factor M*w ≤ |(t-x)/(1-t)| := by
  have hp : 0 < 1-t := by linarith
  unfold factor
  rw [abs_div,abs_of_pos hp,div_mul_eq_mul_div,one_mul,
    div_le_div_iff₀ (by positivity : (0:ℝ) < 32*(M+4)) hp]
  have h1 : 1-t ≤ M+2 + |t-x| := by linarith only [hx,neg_le_abs (t-x)]
  have h2 := mul_le_mul_of_nonneg_left h1 hw
  have h3 := mul_le_mul_of_nonneg_right hd (show 0 ≤ M+2 by linarith)
  have h4 := mul_le_of_le_one_left (abs_nonneg (t-x)) hw'
  linarith only [h2,h3,h4,abs_nonneg (t-x)]

private theorem product_bound {A : ℝ} (hA : 0 ≤ A)
    (h : ∀ t ∈ ts, A ≤ |(t-x)/(1-t)|) :
    A^ts.length ≤ |weight ts x| := by
  induction ts with
  | nil => simp [weight]
  | cons t ts ih =>
    rw [weight,List.length_cons,pow_succ',abs_mul]
    exact mul_le_mul (h t (by simp)) (ih (fun v hv => h v (by simp [hv])))
      (by positivity) (abs_nonneg _)

private theorem product_far {A : ℝ} (hA : 0 ≤ A) (hw : 0 ≤ w)
    (h : ∀ t ∈ ts, A*w ≤ |(t-x)/(1-t)|)
    (far : ∃ t ∈ ts, A ≤ |(t-x)/(1-t)|) :
    A^ts.length * w^(ts.length-1) ≤ |weight ts x| := by
  induction ts with
  | nil => simp at far
  | cons t ts ih =>
    have sub (v : ℝ) (hv : v ∈ ts) := h v (List.mem_cons_of_mem _ hv)
    rw [weight,List.length_cons,Nat.add_sub_cancel,pow_succ',abs_mul,mul_assoc]
    obtain ⟨v,hv,hv'⟩ := far
    rcases List.mem_cons.mp hv with rfl|hm
    · rw [← mul_pow]
      exact mul_le_mul hv' (product_bound (by positivity) sub) (by positivity) (abs_nonneg _)
    · have hl : 1 ≤ ts.length := List.length_pos_of_mem hm
      have he := mul_le_mul (h t (by simp)) (ih sub ⟨v,hm,hv'⟩)
        (by positivity) (abs_nonneg _)
      convert he using 1
      conv_lhs => rhs; rhs; rw [← Nat.sub_add_cancel hl, pow_succ]
      ring

def Room (k : ℕ) (bs : List Band) (w : ℝ) :=
  bs.length = k+1 → w = 1/32 ∨
    ∃ f ∈ bs, ∃ l ∈ bs, f.hi + 1/2 ≤ l.lo

/-- Pick the side of each gap so that one full-size factor survives
if all k reversals occur. -/
theorem select_roots (ho : Ordered bs) (hb : Behind bs) (hs : ∀ d ∈ bs, |d.s| = 1)
    (hk : 0 < k) (hn : bs.length ≤ k+1) (room : Room k bs w)
    (hM : 1 ≤ M) (hw : 0 < w) (hw' : w ≤ 1/32)
    (mem : b ∈ bs) (near : -M ≤ b.hi) (wide : 4*w ≤ b.hi-b.lo) :
    ∃ (ts : List ℝ) (s : ℝ), ts.length ≤ k ∧ |s| = 1 ∧
      (∀ t ∈ ts, t ≤ 0) ∧ SameSign bs ts s ∧
      ∀ x ∈ Icc (b.hi-3*w) (b.hi-2*w),
        factor M ^ k * w^(k-1) ≤ |weight ts x| := by
  have pick : ∃ side : Bool, ∀ ts s, Aligned bs ts s side → ts.length = k →
      ∀ x ∈ Icc (b.hi-3*w) (b.hi-2*w), ∃ t ∈ ts, 1/32 ≤ |t-x| := by
    by_cases h : bs.length = k+1
    · rcases room h with he|⟨f,hf,l,hl,hd⟩
      · refine ⟨true,?_⟩
        intro ts s ha ht x hx
        obtain ⟨t,ht'⟩ := List.exists_mem_of_ne_nil ts
          (show ts ≠ [] by intro h0; simp [h0] at ht; omega)
        refine ⟨t,ht',?_⟩
        rcases (ha.outside t ht').2 b mem with ht1|ht1
        · linarith only [le_abs_self (t-x),hx.2,ht1,he]
        · linarith only [neg_le_abs (t-x),hx.1,ht1,wide,he]
      by_cases hy : f.hi+1/4 ≤ b.hi
      · refine ⟨true,?_⟩
        intro ts s ha ht x hx
        exact ⟨f.hi,ha.all (by omega) f hf l hl (by linarith),
          by linarith only [neg_le_abs (f.hi-x),hy,hx.1,hw']⟩
      · refine ⟨false,?_⟩
        intro ts s ha ht x hx
        exact ⟨l.lo,ha.all (by omega) f hf l hl (by linarith),
          by linarith only [le_abs_self (l.lo-x),hy,hx.2,hw,hd]⟩
    · refine ⟨true,?_⟩
      intro ts s ha ht
      have := ha.count
      omega
  obtain ⟨side,pick⟩ := pick
  cases bs with
  | nil => simp at mem
  | cons d ds =>
    obtain ⟨ts,ha,_⟩ := alignment side d ds ho hb hs
    have hl : ts.length ≤ k := by have := ha.count; omega
    refine ⟨ts,d.s,hl,hs _ (by simp),fun t ht => (ha.outside t ht).1,ha.signs,?_⟩
    intro x hx
    have hx0 : -M-1 ≤ x := by linarith only [hx.1,near,hw']
    have hh (t : ℝ) (ht : t ∈ ts) : factor M*w ≤ |(t-x)/(1-t)| := by
      apply one_factor hM hx0 (ha.outside t ht).1 hw.le (by linarith)
      rcases (ha.outside t ht).2 b mem with ht1|ht1
      · linarith only [le_abs_self (t-x),hx.2,ht1,hw]
      · linarith only [neg_le_abs (t-x),hx.1,ht1,wide,hw]
    obtain ⟨h0,h1⟩ := factors hM
    rcases hl.eq_or_lt with he|he
    · obtain ⟨t,ht,hd⟩ := pick ts d.s ha he x hx
      have ht' := one_factor hM hx0 (ha.outside t ht).1 zero_le_one le_rfl hd
      rw [mul_one] at ht'
      rw [← he]
      exact product_far h0.le hw.le hh ⟨t,ht,ht'⟩
    have hp := product_bound (mul_nonneg h0.le hw.le) hh
    rw [mul_pow] at hp
    exact (mul_le_mul (pow_le_pow_of_le_one h0.le h1 hl)
      (pow_le_pow_of_le_one hw.le (by linarith : w ≤ 1) (by omega : ts.length ≤ k-1))
      (by positivity) (by positivity)).trans hp

end GrowthOrder.Layers
