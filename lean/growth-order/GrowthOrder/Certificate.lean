import GrowthOrder.Measurements
import GrowthOrder.Relative

/-! A finite certificate for the 65 two-ending comparisons at δ = 1/1024.
The only input from the numerical solver is the literal list in Measurements.
The physics producing that list is not axiomatized or claimed as a theorem.
-/
noncomputable section
namespace GrowthOrder

private def scale : ℕ := 2^64
private def observed (i : Fin 65) : ℕ × ℕ := measurements.get i

def rim (i : Fin 65) : ℝ := (observed i).1 / (scale : ℝ)
def width (i : Fin 65) : ℝ := (observed i).2 / (scale : ℝ)

def narrow : ℝ := 67520 / 10^10
def wide : ℝ := 68925 / 10^10
def separation : ℝ := 187 / 100000
def radiusError : ℝ := 3 / 10^10

-- All the integers, including the 2,080 gap comparisons, reduce in the kernel.
private def Valid (v : ℕ × ℕ) : Prop :=
  (7 * scale ≤ v.1 ∧ v.1 ≤ 9 * scale) ∧
  (67520 * scale ≤ 10^10 * v.2 ∧ 10^10 * v.2 ≤ 68925 * scale)

private def Apart (u v : ℕ × ℕ) : Prop :=
  187 * scale + 100000 * u.1 ≤ 100000 * v.1

set_option maxRecDepth 8192 in
set_option maxHeartbeats 2000000 in
private theorem table :
    (∀ v ∈ measurements, Valid v) ∧ measurements.Pairwise Apart := by
  unfold Valid Apart
  decide +kernel

theorem bounds (i : Fin 65) :
    (7 ≤ rim i ∧ rim i ≤ 9) ∧ (narrow ≤ width i ∧ width i ≤ wide) := by
  have h : Valid (observed i) := table.1 _ (List.get_mem measurements i)
  obtain ⟨⟨h1,h2⟩,h3,h4⟩ := h
  have hs : (0:ℝ) < scale := by norm_num [scale]
  unfold rim width narrow wide
  refine ⟨⟨(le_div_iff₀ hs).mpr ?_, (div_le_iff₀ hs).mpr ?_⟩,
          (div_le_div_iff₀ (by norm_num) hs).mpr ?_,
          (div_le_div_iff₀ hs (by norm_num)).mpr ?_⟩
  · exact_mod_cast h1
  · exact_mod_cast h2
  · rw [mul_comm ((observed i).2 : ℝ)]
    exact_mod_cast h3
  · rw [mul_comm ((observed i).2 : ℝ)]
    exact_mod_cast h4

theorem separated (i j : Fin 65) (hij : i < j) :
    separation ≤ rim j - rim i := by
  have h : Apart (observed i) (observed j) :=
    (List.pairwise_iff_get.mp table.2) i j hij
  unfold Apart at h
  have hr : (187:ℝ) * scale + 100000 * (observed i).1 ≤ 100000 * (observed j).1 := by
    exact_mod_cast h
  have hs : (0:ℝ) < scale := by norm_num [scale]
  unfold separation rim
  rw [← sub_div, div_le_div_iff₀ (by norm_num) hs]
  linarith only [hr]

/-- An arbitrary array of 64 real offsets, even including unphysical negative
squared offsets, has a pair below 3.04% of that pair's optimal contrast. -/
theorem fixed64 (P : Fin 64 → ℝ) :
    ∃ i : Fin 65, ∀ j, signal (width i) (rim i) (P j) <
      (304/10000) * Real.sqrt (width i) := by
  apply fixed_misses (b := wide) (g := separation) rim width
    (by norm_num) (by norm_num [factor, wide, separation]) _ separated P
  intro i
  exact ⟨lt_of_lt_of_le (by norm_num [narrow] : 0 < narrow) (bounds i).2.1, (bounds i).2.2⟩

/-- One nonnegative real offset chosen solely from the report suffices, even
if the squared-radius report is wrong by as much as 3 × 10⁻¹⁰. -/
theorem guided1 :
    ∃ p : ℝ → ℝ, (∀ z, 0 ≤ p z) ∧
      ∀ (i : Fin 65) (z : ℝ), |z - rim i| ≤ radiusError →
        (9897/10000)*Real.sqrt (width i) ≤ signal (width i) (rim i) (p z) := by
  have h : OneRay narrow wide (9897/10000) 7 9 radiusError := by
    apply (oneRay_iff (by norm_num [narrow] : 0 < narrow)
      (by norm_num [narrow, wide] : narrow ≤ wide)
      (by norm_num : (0:ℝ) < 9897/10000) (by norm_num)
      (by norm_num [wide] : wide ≤ 7) (by norm_num : (7:ℝ) ≤ 9)
      (by norm_num [radiusError] : 0 ≤ radiusError)).mpr
    exact (min_le_right _ _).trans (by norm_num [factor, narrow, wide, radiusError])
  obtain ⟨p, hp, hit⟩ := h
  refine ⟨p, hp, ?_⟩
  intro i z hz
  obtain ⟨⟨hl,hu⟩,ha,hb⟩ := bounds i
  exact hit z _ _ hl hu hz ha hb

end GrowthOrder
