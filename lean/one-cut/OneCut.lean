import Mathlib.Topology.MetricSpace.Lipschitz
import Mathlib.Topology.MetricSpace.HausdorffDistance
import Mathlib.Topology.Connected.Basic
import Mathlib.Tactic.Linarith

/-!
# What one cut says about the stone behind it

`S x` is how far the growth front had travelled when it reached `x`.
A front that moves along its own normal, at a speed that depends on time only,
makes `S` a distance function. A cut `P` shows `S` on `P` and nowhere else.
-/

namespace OneCut

variable {X : Type*} [PseudoMetricSpace X] {S T : X → ℝ} {P Q C W : Set X} {y : X}

/-- The front never covers ground faster than distance allows. -/
def Front (S : X → ℝ) : Prop := ∀ x y, |S x - S y| ≤ dist x y

/-- The growth line through `y` meets the cut `P`. -/
def Crossed (S : X → ℝ) (P : Set X) (y : X) : Prop :=
  ∃ x ∈ P, |S y - S x| = dist x y

/-- Latest arrival at `y` allowed by the cut. -/
noncomputable def late (S : X → ℝ) (P : Set X) (y : X) : ℝ := ⨅ x : P, (S x + dist (x : X) y)

/-- Earliest arrival at `y` allowed by the cut. -/
noncomputable def early (S : X → ℝ) (P : Set X) (y : X) : ℝ := ⨆ x : P, (S x - dist (x : X) y)

theorem below (h : Front S) (y : X) : BddBelow (Set.range fun x : P => S x + dist (x : X) y) := by
  refine ⟨S y, ?_⟩
  rintro _ ⟨x, rfl⟩
  have := (abs_le.mp (h x y)).1
  simp only; linarith

theorem above (h : Front S) (y : X) : BddAbove (Set.range fun x : P => S x - dist (x : X) y) := by
  refine ⟨S y, ?_⟩
  rintro _ ⟨x, rfl⟩
  have := (abs_le.mp (h x y)).2
  simp only; linarith

theorem le_late (h : Front S) (hP : P.Nonempty) (y : X) : S y ≤ late S P y := by
  haveI := hP.to_subtype
  refine le_ciInf fun x => ?_
  have := (abs_le.mp (h x y)).1
  linarith

theorem early_le (h : Front S) (hP : P.Nonempty) (y : X) : early S P y ≤ S y := by
  haveI := hP.to_subtype
  refine ciSup_le fun x => ?_
  have := (abs_le.mp (h x y)).2
  linarith

/-- **One cut leaves two answers.** Wherever the growth line crosses the cut,
the arrival is exactly the latest or exactly the earliest value the cut allows. -/
theorem one_of_two (h : Front S) (hy : Crossed S P y) :
    S y = late S P y ∨ S y = early S P y := by
  obtain ⟨x, hx, e⟩ := hy
  have hP : P.Nonempty := ⟨x, hx⟩
  rcases abs_cases (S y - S x) with ⟨a, _⟩ | ⟨a, _⟩
  · left
    refine le_antisymm (le_late h hP y) ?_
    have := ciInf_le (below (P := P) h y) ⟨x, hx⟩
    simp only at this
    unfold late; linarith
  · right
    refine le_antisymm ?_ (early_le h hP y)
    have := le_ciSup (above (P := P) h y) ⟨x, hx⟩
    simp only at this
    unfold early; linarith

/-- Both faces of a slab: a growth line running from one face to the other
leaves nothing to choose. -/
theorem both_faces (h : Front S) {p q : X} (hp : p ∈ P) (hq : q ∈ Q)
    (ep : S y = S p + dist p y) (eq : S y = S q - dist q y) :
    S y = late S P y ∧ S y = early S Q y := by
  constructor
  · refine le_antisymm (le_late h ⟨p, hp⟩ y) ?_
    have := ciInf_le (below (P := P) h y) ⟨p, hp⟩
    simp only at this
    unfold late; linarith
  · refine le_antisymm ?_ (early_le h ⟨q, hq⟩ y)
    have := le_ciSup (above (P := Q) h y) ⟨q, hq⟩
    simp only at this
    unfold early; linarith

/-- **It degrades gently.** Read the cut with error `η`, and let the front lag
its ideal travel by at most `δ` along the line. One of the two answers is
within `η + δ`. No slope is ever measured. -/
theorem robust {η δ : ℝ} (h : Front S) (hT : ∀ x ∈ P, |T x - S x| ≤ η)
    (hy : ∃ x ∈ P, dist x y - δ ≤ |S y - S x|) :
    |S y - late T P y| ≤ η + δ ∨ |S y - early T P y| ≤ η + δ := by
  obtain ⟨x, hx, e⟩ := hy
  haveI : Nonempty P := ⟨⟨x, hx⟩⟩
  have hd : 0 ≤ δ := by
    have := h y x; rw [dist_comm] at this; linarith
  have lo : ∀ z : P, S y - η ≤ T z + dist (z : X) y := fun z => by
    have a := (abs_le.mp (h z y)).1
    have b := (abs_le.mp (hT z z.2)).1
    linarith
  have hi : ∀ z : P, T z - dist (z : X) y ≤ S y + η := fun z => by
    have a := (abs_le.mp (h z y)).2
    have b := (abs_le.mp (hT z z.2)).2
    linarith
  have tx := abs_le.mp (hT x hx)
  rcases abs_cases (S y - S x) with ⟨a, _⟩ | ⟨a, _⟩
  · left
    have u : late T P y ≤ T x + dist x y :=
      ciInf_le ⟨S y - η, by rintro _ ⟨z, rfl⟩; exact lo z⟩ (⟨x, hx⟩ : P)
    have l : S y - η ≤ late T P y := le_ciInf lo
    rw [abs_le]; constructor <;> linarith
  · right
    have u : T x - dist x y ≤ early T P y :=
      le_ciSup (f := fun z : P => T z - dist (z : X) y)
        ⟨S y + η, by rintro _ ⟨z, rfl⟩; exact hi z⟩ (⟨x, hx⟩ : P)
    have l : early T P y ≤ S y + η := ciSup_le hi
    rw [abs_le]; constructor <;> linarith

theorem late_front (h : Front S) (hP : P.Nonempty) : Front (late S P) := by
  haveI := hP.to_subtype
  have key : ∀ a b, late S P a - late S P b ≤ dist a b := fun a b => by
    have : late S P a - dist a b ≤ late S P b := by
      refine le_ciInf fun z => ?_
      have u := ciInf_le (below (P := P) h a) z
      simp only at u
      have t := dist_triangle (z : X) b a
      rw [dist_comm b a] at t
      unfold late; linarith
    linarith
  intro a b
  rw [abs_le]; constructor
  · have := key b a; rw [dist_comm] at this; linarith
  · exact key a b

theorem early_front (h : Front S) (hP : P.Nonempty) : Front (early S P) := by
  haveI := hP.to_subtype
  have key : ∀ a b, early S P a - early S P b ≤ dist a b := fun a b => by
    have : early S P a ≤ early S P b + dist a b := by
      refine ciSup_le fun z => ?_
      have u := le_ciSup (above (P := P) h b) z
      simp only at u
      have t := dist_triangle (z : X) a b
      unfold early; linarith
    linarith
  intro a b
  rw [abs_le]; constructor
  · have := key b a; rw [dist_comm] at this; linarith
  · exact key a b

theorem Front.continuous (h : Front S) : Continuous S :=
  (LipschitzWith.of_dist_le_mul (K := 1) fun a b => by
    simpa [Real.dist_eq] using h a b).continuous

/-- **One yes or no per region.** On a connected region where the two answers
differ everywhere, the right choice is the same throughout. -/
theorem one_bit (h : Front S) (hP : P.Nonempty) (hC : IsPreconnected C)
    (hy : ∀ y ∈ C, Crossed S P y) (gap : ∀ y ∈ C, early S P y ≠ late S P y) :
    (∀ y ∈ C, S y = late S P y) ∨ (∀ y ∈ C, S y = early S P y) := by
  by_contra hne
  push_neg at hne
  obtain ⟨⟨a, ha, na⟩, ⟨b, hb, nb⟩⟩ := hne
  have cs := h.continuous
  have cu := (late_front h hP).continuous
  have cl := (early_front h hP).continuous
  have A := (one_of_two h (hy a ha)).resolve_left na
  have B := (one_of_two h (hy b hb)).resolve_right nb
  obtain ⟨z, hz, zu, zl⟩ := isPreconnected_closed_iff.mp hC
    {y | S y = late S P y} {y | S y = early S P y}
    (isClosed_eq cs cu) (isClosed_eq cs cl)
    (fun y hyC => one_of_two h (hy y hyC)) ⟨b, hb, B⟩ ⟨a, ha, A⟩
  exact gap z hz (zl.symm.trans zu)

/-- A mirror image through the cut is also a valid front, and shows the same face. -/
theorem mirror (h : Front S) (σ : X → X) (iso : Isometry σ) (fix : ∀ x ∈ P, σ x = x) :
    Front (S ∘ σ) ∧ ∀ x ∈ P, (S ∘ σ) x = S x :=
  ⟨fun a b => by simpa [iso.dist_eq] using h (σ a) (σ b), fun x hx => by simp [fix x hx]⟩

/-- The yes or no cannot be saved. If the stone differs at a point and at its
mirror image, no rule that sees only the face is right about both stones. -/
theorem no_reader (σ : X → X) (fix : ∀ x ∈ P, σ x = x) (differ : S (σ y) ≠ S y) :
    ¬ ∃ R : (P → ℝ) → ℝ, R (fun x => S x) = S y ∧ R (fun x => (S ∘ σ) x) = (S ∘ σ) y := by
  rintro ⟨R, a, b⟩
  have same : (fun x : P => (S ∘ σ) x) = fun x : P => S x := by
    funext x; simp [fix x x.2]
  rw [same, a] at b
  exact differ b.symm

/-- Reading a clock. A photograph shows a band label `T`, and travel is some
unknown function `g` of it. The distance between two bands on the visible faces
caps the travel between them, and equals it when a growth line shows both. -/
theorem clock {g : ℝ → ℝ} (h : Front fun x => g (T x)) (a b : X) :
    g (T b) - g (T a) ≤ dist a b ∧
      (Crossed (fun x => g (T x)) {a} b → g (T a) ≤ g (T b) → g (T b) - g (T a) = dist a b) := by
  constructor
  · have := (abs_le.mp (h a b)).1; linarith
  · rintro ⟨x, hx, e⟩ le
    rw [Set.mem_singleton_iff.mp hx, abs_of_nonneg (by linarith)] at e
    exact e

/-- Growth from a wall `W` satisfies the hypotheses: if `x` lies between `y`
and its nearest wall point, the growth line of `y` passes through `x`. -/
theorem from_wall {w x : X} (hw : w ∈ W) (near : Metric.infDist y W = dist w y)
    (mid : dist w x + dist x y = dist w y) (hx : x ∈ P) :
    Front (fun z => Metric.infDist z W) ∧ Crossed (fun z => Metric.infDist z W) P y := by
  refine ⟨fun a b => ?_, x, hx, ?_⟩
  · have := (Metric.lipschitz_infDist_pt W).dist_le_mul a b
    simpa [Real.dist_eq] using this
  · have a : Metric.infDist x W ≤ dist x w := Metric.infDist_le_dist_of_mem hw
    have b : Metric.infDist y W ≤ Metric.infDist x W + dist y x :=
      Metric.infDist_le_infDist_add_dist
    rw [dist_comm x w] at a
    rw [dist_comm y x] at b
    show |Metric.infDist y W - Metric.infDist x W| = dist x y
    rw [abs_of_nonneg] <;> linarith [dist_nonneg (x := x) (y := y)]

end OneCut
