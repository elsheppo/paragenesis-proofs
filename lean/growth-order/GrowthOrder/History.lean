import GrowthOrder.Design

/-! Two binary programs on a common refinement. A join changes at least
one label. The counters charge each program separately. Zero-duration
agreement is allowed at the ends, so an optional boundary flip can be
charged without adding a segment of positive width. -/
noncomputable section
namespace GrowthOrder.Layers

def flip (a b : Bool) : ℕ := if a = b then 0 else 1
def label (a : Bool) : ℝ := if a then 1 else -1

inductive Pair : ℝ → ℝ → Bool → Bool → Bool → Bool → ℕ → ℕ → List Band → Prop
  | agree {x y : ℝ} (h : x ≤ y) (a : Bool) : Pair x y a a a a 0 0 []
  | differ {x y : ℝ} (h : x < y) (a : Bool) :
      Pair x y a (!a) a (!a) 0 0 [⟨x,y,label a⟩]
  | join {x y z : ℝ} {a b c d e f g h : Bool} {i j l m : ℕ} {u v : List Band}
      (left : Pair x y a b c d i j u) (right : Pair y z e f g h l m v)
      (change : c ≠ e ∨ d ≠ f) :
      Pair x z a b g h (i + flip c e + l) (j + flip d f + m) (u ++ v)

variable {x y T a : ℝ} {A B C D : Bool} {i j k : ℕ} {bs : List Band}

theorem Pair.span (hw : Pair x y A B C D i j bs) : x ≤ y := by
  induction hw with
  | agree h _ => exact h
  | differ h _ => exact h.le
  | join _ _ _ ih ig => exact ih.trans ig

theorem Pair.bounds (hw : Pair x y A B C D i j bs) :
    ∀ b ∈ bs, x ≤ b.lo ∧ b.lo < b.hi ∧ b.hi ≤ y ∧ |b.s| = 1 := by
  induction hw with
  | agree => simp
  | differ h d => cases d <;> simp [label,h]
  | join u v _ ih ig =>
    intro b hb
    rcases List.mem_append.mp hb with h|h
    · obtain ⟨hl,hb,hr,hs⟩ := ih _ h
      exact ⟨hl,hb,hr.trans v.span,hs⟩
    obtain ⟨hl,hb,hr,hs⟩ := ig _ h
    exact ⟨u.span.trans hl,hb,hr,hs⟩

theorem Pair.ordered (hw : Pair x y A B C D i j bs) : Ordered bs := by
  induction hw with
  | agree => simp [Ordered]
  | differ => simp [Ordered]
  | join u v _ ih ig =>
    exact List.pairwise_append.mpr ⟨ih,ig,fun b hb d hd =>
      (u.bounds b hb).2.2.1.trans (v.bounds d hd).1⟩

private theorem charge (a b c d : Bool) (h : a ≠ c ∨ b ≠ d) :
    flip a b + flip c d ≤ flip a c + flip b d := by
  cases a <;> cases b <;> cases c <;> cases d <;> simp_all [flip]

theorem Pair.runs (hw : Pair x y A B C D i j bs) :
    2 * bs.length ≤ i + j + flip A B + flip C D := by
  induction hw with
  | agree => simp [flip]
  | differ h d => cases d <;> simp [flip]
  | join _ _ h ih ig =>
    have := charge _ _ _ _ h
    rw [List.length_append]
    omega

theorem Pair.edges (hw : Pair x y A B C D i j bs) :
    (A ≠ B → ∃ b ∈ bs, b.lo = x) ∧ (C ≠ D → ∃ b ∈ bs, b.hi = y) := by
  induction hw with
  | agree => simp
  | differ => simp
  | join _ _ _ ih ig =>
    constructor
    · intro h
      obtain ⟨f,hf,he⟩ := ih.1 h
      exact ⟨f,List.mem_append.mpr (Or.inl hf),he⟩
    · intro h
      obtain ⟨f,hf,he⟩ := ig.2 h
      exact ⟨f,List.mem_append.mpr (Or.inr hf),he⟩

/-- Both start labels are free. The unit lower bound is measured in
dose after converting each endpoint back through the common clock. -/
def Histories (k : ℕ) (a T : ℝ) (bs : List Band) :=
  (∃ A B C D i j, Pair 0 T A B C D i j bs ∧ i ≤ k ∧ j ≤ k) ∧
  1 ≤ (bs.map (Band.dose a)).sum

theorem profiles (h : Histories k a T bs) : Profile k a T bs := by
  obtain ⟨⟨A,B,C,D,i,j,hw,hi,hj⟩,hd⟩ := h
  have hn := hw.runs
  unfold flip at hn
  refine ⟨hw.bounds,hw.ordered,by split_ifs at hn <;> omega,?_,hd⟩
  intro hfull
  exact ⟨hw.edges.1 (by split_ifs at hn <;> first | omega | assumption),
         hw.edges.2 (by split_ifs at hn <;> first | omega | assumption)⟩

open Packets Gaps

/-- The hard packet is realized by two programs. Each interior
boundary toggles both programs, and at the outer boundaries only one
program changes at a time. -/
theorem alternating_pair {m : ℝ} (hm : 0 < m) (k n : ℕ) (hn : n < k) (x : ℝ) :
    ∃ e : Bool, label e = (-1:ℝ)^n ∧
      Pair x (edge k x m (n+1)) true false e (!e) n n
        ((List.range (n+1)).map (stripe k x m)) := by
  have hs (j : ℕ) (hj : j < k) : edge k x m j < edge k x m (j+1) :=
    add_lt_add_left (mul_lt_mul_of_pos_left (node_strict (Nat.lt_succ_self j) hj) hm) x
  induction n with
  | zero =>
    refine ⟨true,by simp [label],?_⟩
    simpa [List.range_succ,stripe,edge,node_zero,label] using Pair.differ (hs _ hn) true
  | succ n ih =>
    obtain ⟨e,he,hpair⟩ := ih (by omega)
    refine ⟨!e,?_,?_⟩
    · rw [pow_succ,← he]
      cases e <;> simp [label]
    have ch : e ≠ !e := by cases e <;> decide
    have hnext := Pair.join hpair (Pair.differ (hs (n+1) hn) (!e)) (Or.inl ch)
    rw [List.range_succ,List.map_append,List.map_singleton]
    have hlast : stripe k x m (n+1) =
        ⟨edge k x m (n+1),edge k x m (n+1+1),label (!e)⟩ := by
      unfold stripe
      rw [pow_succ,← he]
      cases e <;> simp [label]
    rw [hlast]
    have he1 : flip e (!e) = 1 := by cases e <;> rfl
    have he2 : flip (!e) (!(!e)) = 1 := by cases e <;> rfl
    rw [he1,he2,Nat.add_zero] at hnext
    exact hnext

theorem hard_histories (ha : 1 ≤ a) (hk : 0 < k) (hx : 1 ≤ x)
    (ht : x+widthAt a x ≤ T) :
    Histories k a T (alternating k x (widthAt a x)) := by
  have h := alt_profile ha hk hx ht
  refine ⟨?_,h.different⟩
  have hx0 := zero_le_one.trans hx
  have hm := width_pos ha hx0
  obtain ⟨e,_,hw⟩ := alternating_pair hm k (k-1) (by omega) x
  rw [Nat.sub_add_cancel hk,edge,node_last hk,mul_one] at hw
  have left := Pair.join (Pair.agree hx0 false) hw (Or.inl (by decide))
  have right := Pair.join left (Pair.agree ht e) (Or.inr (by cases e <;> decide))
  refine ⟨false,false,e,e,k,k,?_,le_rfl,le_rfl⟩
  have he : flip (!e) e = 1 := by cases e <;> rfl
  have he' : flip e e = 0 := by simp [flip]
  rw [he,he'] at right
  have hx' : 1+(k-1) = k := by omega
  simpa only [alternating,flip,if_true,Bool.false_eq_true,↓reduceIte,Nat.add_zero,
    Nat.zero_add,List.nil_append,List.append_nil,hx',Nat.sub_add_cancel hk] using right

def binary (ha : 1 ≤ a) (hk : 0 < k) (T : ℝ) : Class k a T where
  accept := Histories k a T
  sound := fun _ => profiles
  hard := fun _ => hard_histories ha hk

/-- The quantified observation problem, with no certificate hypotheses. -/
def Detect (k : ℕ) (a T ρ c : ℝ) (n : ℕ) :=
  ∃ p : Fin n → ℝ, (∀ i, 0 ≤ p i ∧ p i ≤ (1+ρ)*T) ∧
    ∀ bs, Histories k a T bs → ∃ i, c ≤ |read bs (p i)|

theorem binary_design {ρ : ℝ} (ha : 1 ≤ a) (hk : 0 < k) (hr : 0 < ρ) :
    ∃ c₀ : ℝ, 0 < c₀ ∧ ∀ c : ℝ, 0 < c → c ≤ c₀ →
      ∃ C : ℝ, 1 ≤ C ∧ ∀ (T : ℝ) (n : ℕ), 1 ≤ T → 0 < n →
        (T ≤ frontier 1 (exponent a k) n → Detect k a T ρ c (budget n k)) ∧
        (Detect k a T ρ c n → T ≤ (1+widthFactor a)*frontier C (exponent a k) n) := by
  obtain ⟨c₀,hc₀,hd⟩ := design ha hk hr
  refine ⟨c₀,hc₀,?_⟩
  intro c hc hu
  obtain ⟨C,hC,h⟩ := hd c hc hu
  exact ⟨C,hC,fun T => h T (binary ha hk T)⟩

end GrowthOrder.Layers
