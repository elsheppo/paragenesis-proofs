import GrowthOrder.Separation

/-! Local lower bound on a fixed cluster of actual Abel rays. -/
noncomputable section
namespace GrowthOrder.Layers
open Set

variable {s p M w x t z : ℝ} {k : ℕ} {b : Band} {bs : List Band} {ts : List ℝ}

theorem material_slope (hp : Safe p) (hxy : x < t) (ht : t < z) (ts : List ℝ) :
    ∃ v ∈ Ioo x t, prim ts p z t - prim ts p z x =
      weight ts v * (z-v)^(-p) * (t-x) :=
  mean hxy (fun _ hv => prim_x ts hp (hv.2.trans_lt ht))

theorem increase (hb : Behind bs) (hs : SameSign bs ts s)
    (hz : 1 ≤ z) (hp : Safe p) (mem : b ∈ bs)
    (hl : b.lo ≤ x) (hr : t ≤ b.hi) (hxt : x ≤ t) :
    0 ≤ s*b.s*(prim ts p z t - prim ts p z x) := by
  rcases hxt.eq_or_lt with h|h
  · simp [h]
  have ht : t < z := by linarith [(hb _ mem).2]
  obtain ⟨v,hv,he⟩ := material_slope hp h ht ts
  have hsign := hs b mem v ⟨hl.trans hv.1.le,hv.2.le.trans hr⟩
  rw [he,← mul_assoc,← mul_assoc]
  exact mul_nonneg (mul_nonneg hsign
    (Real.rpow_nonneg (sub_nonneg.mpr (hv.2.trans ht).le) _)) (sub_nonneg.mpr h.le)

theorem lower_sum (hb : Behind bs) (hs : SameSign bs ts s)
    (hz : 1 ≤ z) (hp : Safe p) (mem : b ∈ bs) :
    s * term ts p z b ≤ s * test bs ts p z := by
  have pos (d : Band) (hd : d ∈ bs) : 0 ≤ s * term ts p z d := by
    rw [term,← mul_assoc]
    exact increase hb hs hz hp hd le_rfl le_rfl (hb _ hd).1.le
  have aux (l : List Band) (hl : l ⊆ bs) : 0 ≤ s * test l ts p z := by
    induction l with
    | nil => simp [test]
    | cons d ds ih =>
      rw [test,List.map_cons,List.sum_cons,mul_add]
      exact add_nonneg (pos d (hl (by simp))) (ih (fun _ h => hl (List.mem_cons_of_mem _ h)))
  suffices ∀ l : List Band, l ⊆ bs → b ∈ l → s * term ts p z b ≤ s * test l ts p z from
    this bs (List.Subset.refl _) mem
  intro l
  induction l with
  | nil => simp
  | cons d ds ih =>
    intro hl hmem
    have sub : ds ⊆ bs := fun _ h => hl (List.mem_cons_of_mem _ h)
    rw [test,List.map_cons,List.sum_cons,mul_add]
    rcases List.mem_cons.mp hmem with he|he
    · subst d; exact le_add_of_nonneg_right (aux ds sub)
    exact (ih sub he).trans (le_add_of_nonneg_left (pos d (hl (by simp))))

def strength (k : ℕ) (M : ℝ) := (factor M)^k / (M+3)^(k+1)

theorem strength_pos (k : ℕ) (hM : 1 ≤ M) : 0 < strength k M := by
  have := (factors hM).1
  unfold strength
  positivity

theorem local_mass (hb : Behind bs) (hs : SameSign bs ts s)
    (hz : z ∈ Icc (1:ℝ) 2) (hu : |s| = 1) (hu' : |b.s| = 1)
    (hk : 0 < k) (hn : ts.length ≤ k) (hM : 1 ≤ M)
    (hw : 0 < w) (hw' : w ≤ 1/32)
    (mem : b ∈ bs) (near : -M ≤ b.hi) (wide : 4*w ≤ b.hi-b.lo)
    (large : ∀ x ∈ Icc (b.hi-3*w) (b.hi-2*w),
      factor M ^ k * w^(k-1) ≤ |weight ts x|) :
    strength k M * w^k ≤ |test bs ts (1/2+ts.length) z| := by
  let p : ℝ := 1/2+ts.length
  have hp : Safe p := Safe.half _
  have hhi := (hb _ mem).2
  have hlow : b.lo ≤ b.hi-3*w := by linarith
  have hhigh : b.hi-2*w ≤ b.hi := by linarith
  have hlo := increase hb hs hz.1 hp mem le_rfl
    (show b.hi-3*w ≤ b.hi by linarith) hlow
  have hup := increase hb hs hz.1 hp mem
    (show b.lo ≤ b.hi-2*w by linarith) le_rfl hhigh
  obtain ⟨v,hv,he⟩ := material_slope hp
    (show b.hi-3*w < b.hi-2*w by linarith)
    (show b.hi-2*w < z by linarith [hz.1]) ts
  have h0 : 1 ≤ z-v := by linarith [hv.2,hz.1]
  have h1 : z-v ≤ M+3 := by linarith [hv.1,hz.2]
  have h2 : p ≤ ((k+1:ℕ):ℝ) := by
    unfold p
    push_cast
    linarith only [show (ts.length:ℝ) ≤ k by exact_mod_cast hn]
  have hm : 1/(M+3)^(k+1) ≤ (z-v)^(-p) := by
    have hd := zero_lt_one.trans_le h0
    rw [Real.rpow_neg hd.le, ← one_div]
    apply one_div_le_one_div_of_le (Real.rpow_pos_of_pos hd _)
    refine (Real.rpow_le_rpow_of_exponent_le h0 h2).trans ?_
    rw [Real.rpow_natCast]
    exact pow_le_pow_left₀ hd.le h1 _
  have hv' := large v (Ioo_subset_Icc_self hv)
  have hsign := hs _ mem v ⟨hlow.trans hv.1.le,hv.2.le.trans hhigh⟩
  have hwg : |weight ts v| = s*b.s*weight ts v := by
    conv_rhs => rw [← abs_of_nonneg hsign,abs_mul,abs_mul,hu,hu',one_mul,one_mul]
  rw [hwg] at hv'
  have hp0 := (factors hM).1
  have hbnd := mul_le_mul_of_nonneg_right
    (mul_le_mul hv' hm (by positivity) hsign) hw.le
  have heq : strength k M * w^k =
      (factor M^k*w^(k-1)) * (1/(M+3)^(k+1)) * w := by
    unfold strength
    conv_lhs => rhs; rw [← Nat.sub_add_cancel hk,pow_succ]
    ring
  have ht := lower_sum hb hs hz.1 hp mem
  unfold term at ht
  have hfinal : s * test bs ts p z ≤ |test bs ts p z| := by
    simpa only [abs_mul,hu,one_mul] using le_abs_self (s * test bs ts p z)
  rw [heq]
  refine hbnd.trans (le_trans ?_ (ht.trans hfinal))
  linarith only [hlo,hup,congrArg (fun a : ℝ => s*b.s*a) he]

def localC (k : ℕ) (M : ℝ) := strength k M / (4 * (gain k)^k)

theorem local_pos (k : ℕ) (hM : 1 ≤ M) : 0 < localC k M :=
  div_pos (strength_pos k hM) (mul_pos (by norm_num)
    (pow_pos (zero_lt_one.trans_le (gain_ge k)) k))

theorem local_scan (ho : Ordered bs) (hb : Behind bs) (hs : ∀ d ∈ bs, |d.s| = 1)
    (hk : 0 < k) (hn : bs.length ≤ k+1) (room : Room k bs w)
    (hM : 1 ≤ M) (hw : 0 < w) (hw' : w ≤ 1/32)
    (mem : b ∈ bs) (near : -M ≤ b.hi) (wide : 4*w ≤ b.hi-b.lo) :
    ∃ i ≤ 3^k, localC k M * w^k ≤ |read bs (grid k i)| := by
  obtain ⟨ts,s,hl,hu,ht,hsign,large⟩ :=
    select_roots ho hb hs hk hn room hM hw hw' mem near wide
  by_contra! h
  obtain ⟨z,hz,he⟩ := eliminate hb
    (mul_nonneg (local_pos k hM).le (pow_nonneg hw.le k))
    (fun i hi => (h i hi).le) ht hl
  have ha := (local_mass hb hsign hz hu (hs _ mem) hk hl hM hw hw' mem near wide large).trans he
  have hpos := pow_pos (zero_lt_one.trans_le (gain_ge k)) k
  have hh : (gain k)^k * (2*(localC k M*w^k)) = strength k M*w^k/2 := by
    unfold localC
    field_simp
    ring
  rw [hh] at ha
  linarith only [ha,mul_pos (strength_pos k hM) (pow_pos hw k)]

end GrowthOrder.Layers
