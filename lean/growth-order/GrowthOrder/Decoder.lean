import GrowthOrder.Transition
import GrowthOrder.Chord

/-! The difference of two ideal readings is sufficient to decide whether
bounded-error observations could be identical. A second result allows
imperfect templates, as in the calibration experiment. -/

noncomputable section
namespace GrowthOrder.Layers

variable {ι : Type} {a ρ c : ℝ} {k : ℕ}

/-- For errors strictly below c/2 in every channel, two predictions are
distinguishable exactly when they differ by at least c somewhere. -/
theorem disjoint_iff (x y : ι → ℝ) (c : ℝ) :
    (¬ ∃ z : ι → ℝ, ∀ i, |z i - x i| < c/2 ∧ |z i - y i| < c/2) ↔
      ∃ i, c ≤ |x i - y i| := by
  constructor
  · intro h
    by_contra! hn
    apply h
    refine ⟨fun i => (x i + y i) / 2, fun i => ?_⟩
    have hi := abs_lt.mp (hn i)
    constructor <;> apply abs_lt.mpr <;> constructor <;> linarith
  · rintro ⟨i,hi⟩ ⟨z,hz⟩
    obtain ⟨h₁,h₂⟩ := hz i
    rw [abs_sub_comm] at h₁
    linarith [abs_sub_le (x i) (z i) (y i)]

/-- A single set of offsets must rule out ambiguous readings on every
admissible pair. Subtracting the second prediction from all three vectors
lets us use only the signed difference and a zero baseline. -/
def Robust (k : ℕ) (a T ρ c : ℝ) (n : ℕ) :=
  ∃ p : Fin n → ℝ, (∀ i, 0 ≤ p i ∧ p i ≤ (1+ρ)*T) ∧
    ∀ bs, Histories k a T bs →
      ¬ ∃ z : Fin n → ℝ, ∀ i, |z i - read bs (p i)| < c/2 ∧ |z i| < c/2

theorem robust_iff (k : ℕ) (a T ρ c : ℝ) (n : ℕ) :
    Robust k a T ρ c n ↔ Detect k a T ρ c n := by
  unfold Robust Detect
  refine exists_congr fun p => and_congr_right fun _ => forall_congr' fun bs => ?_
  refine imp_congr_right fun _ => ?_
  simpa only [sub_zero] using disjoint_iff (fun i => read bs (p i)) (fun _ => 0) c

theorem robust_transition (ha : 1 ≤ a) (hk : 0 < k) (hr : 0 < ρ) :
    ∃ c₀ : ℝ, 0 < c₀ ∧ ∀ c : ℝ, 0 < c → c ≤ c₀ →
      ∃ A B : ℝ, 0 < A ∧ 0 < B ∧ ∀ U : ℝ, 1 ≤ U →
        (∀ n : ℕ, Robust k a (U^a) ρ c n → A * rate a k U ≤ n) ∧
        (∃ n : ℕ, Robust k a (U^a) ρ c n ∧ (n:ℝ) ≤ B * rate a k U) := by
  simpa only [robust_iff] using transition ha hk hr

/-- Let x be a true readout, t its stored template, and w a rival.
If the rival's maximum error exceeds the correct template's by more
than 2ε, every perturbation z within ε still selects t over w. -/
theorem decoder_gap (x t w z : ι → ℝ) (r ε : ℝ)
    (fit : ∀ j, |x j - t j| ≤ r)
    (gap : ∃ i, r + 2*ε < |x i - w i|)
    (noise : ∀ j, |z j - x j| ≤ ε) :
    ∃ i, ∀ j, |z j - t j| < |z i - w i| := by
  obtain ⟨i,hi⟩ := gap
  refine ⟨i,fun j => ?_⟩
  have h := noise i
  rw [abs_sub_comm] at h
  linarith [abs_sub_le (z j) (x j) (t j), abs_sub_le (x i) (z i) (w i), noise j, fit j]

/-- Even a continuum of offsets cannot uniformly promise a scaled
threshold above one. Two histories differ only on the last unit of
dose. Their largest reading occurs at the inner tangent of that layer. -/
theorem terminal_witness {T : ℝ} (ha : 1 ≤ a) (hk : 0 < k) (ht : 1 ≤ T) :
    ∃ bs, Histories k a T bs ∧ |read bs 1| = 1 ∧ ∀ z, |read bs z| ≤ 1 := by
  let bs : List Band := [⟨0,1,label true⟩]
  have hd := Pair.differ (show (0:ℝ) < 1 by norm_num) true
  have hw := Pair.join hd (Pair.agree ht true) (Or.inr (by decide))
  have hdose : 0 < 1/a := one_div_pos.mpr (by linarith)
  refine ⟨bs,⟨⟨true,false,true,true,0,1,?_,Nat.zero_le _,hk⟩,?_⟩,?_,?_⟩
  · simpa [bs,flip] using hw
  · simp only [bs,List.map_singleton,List.sum_singleton,Band.dose,
      Real.zero_rpow hdose.ne',Real.one_rpow,sub_zero,le_refl]
  · simp [bs,read,chord,label]
  · intro z
    have h₀ := signal_nonneg (Y:=z) (P:=0) (show (0:ℝ) ≤ 1 by norm_num)
    have h₁ := signal_le_peak (Y:=z) (P:=0) (show (0:ℝ) ≤ 1 by norm_num)
    have he : read bs z = signal 1 z 0 := by simp [bs,read,chord,label,signal]
    rw [he,abs_of_nonneg h₀]
    simpa using h₁

/-- The target used to count rays stays within constant factors of the
worst continuous scan, uniformly across all inverse dose resolutions. -/
theorem continuous_scan (ha : 1 ≤ a) (hk : 0 < k) (hr : 0 < ρ) :
    ∃ c : ℝ, 0 < c ∧ ∀ U : ℝ, 1 ≤ U →
      (∀ bs, Histories k a (U^a) bs →
        ∃ z, 0 ≤ z ∧ z ≤ (1+ρ)*U^a ∧ c ≤ |read bs z|) ∧
      (∃ bs, Histories k a (U^a) bs ∧ |read bs 1| = 1 ∧ ∀ z, |read bs z| ≤ 1) := by
  obtain ⟨c,hc,h⟩ := transition ha hk hr
  obtain ⟨_,_,_,_,hf⟩ := h c hc le_rfl
  refine ⟨c,hc,fun U hU => ⟨?_,terminal_witness ha hk
    (Real.one_le_rpow hU (zero_le_one.trans ha))⟩⟩
  intro bs hbs
  obtain ⟨_,⟨p,hp,hit⟩,_⟩ := (hf U hU).2
  obtain ⟨i,hi⟩ := hit bs hbs
  exact ⟨p i,(hp i).1,(hp i).2,hi⟩

end GrowthOrder.Layers
