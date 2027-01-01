import GrowthOrder.Primitive

/-! One weighted mean value step per sign reversal. -/
noncomputable section
namespace GrowthOrder.Layers
open Set

def Behind (bs : List Band) := ∀ b ∈ bs, b.lo < b.hi ∧ b.hi ≤ 0

def Tiny (f : ℝ → ℝ) (h e : ℝ) :=
  ∀ x : ℝ, 1 ≤ x → x+h ≤ 2 → ∃ z ∈ Icc x (x+h), |f z| ≤ e

def R (t z : ℝ) := (z-t)/(1-t)

variable {bs : List Band} {ts : List ℝ} {t z p h e u : ℝ} {k : ℕ}

theorem quotient (ht : t ≤ 0) (hz : z ∈ Icc (1:ℝ) 2) : 1 ≤ R t z ∧ R t z ≤ 2 := by
  unfold R
  have h0 : 0 < 1-t := by linarith
  exact ⟨(le_div_iff₀ h0).mpr (by linarith [hz.1]),(div_le_iff₀ h0).mpr (by linarith [hz.2])⟩

theorem weighted_z (hb : Behind bs) (ht : t ≤ 0) (hp : Safe p)
    (hz : z ∈ Icc (1:ℝ) 2) (ts : List ℝ) :
    HasDerivAt (fun y => R t y ^ p * test bs ts p y)
      ((p * R t z ^ (p-1))*test bs (t::ts) (p+1) z) z := by
  have hpos := zero_lt_one.trans_le (quotient ht hz).1
  have h : HasDerivAt (R t) (1/(1-t)) z :=
    ((hasDerivAt_id' z).sub_const t).div_const _
  have hv (b : Band) (h : b ∈ bs) : b.lo < z ∧ b.hi < z := by
    obtain ⟨hl,hr⟩ := hb b h
    constructor <;> linarith [hz.1]
  have hd := (h.rpow_const (p:=p) (Or.inl hpos.ne')).mul (test_z bs ts hp hv)
  convert hd using 1
  have hh := Real.rpow_sub_one hpos.ne' p
  rw [insert_test,hh]
  have hn : 1-t ≠ 0 := by linarith
  have hn' : z-t ≠ 0 := by linarith [hz.1]
  unfold R
  field_simp
  ring

theorem mean {x y : ℝ} {f f' : ℝ → ℝ} (hxy : x < y)
    (hd : ∀ z ∈ Icc x y, HasDerivAt f (f' z) z) :
    ∃ z ∈ Ioo x y, f y - f x = f' z * (y-x) := by
  obtain ⟨z,hz,he⟩ := exists_hasDerivAt_eq_slope f f' hxy
    (fun w hw => (hd w hw).continuousAt.continuousWithinAt)
    (fun w hw => hd w (Ioo_subset_Icc_self hw))
  exact ⟨z,hz,((eq_div_iff (sub_pos.mpr hxy).ne').mp he).symm⟩

theorem tiny_step (hb : Behind bs) (ht : t ≤ 0) (hp : Safe p)
    (hp' : 1/2 ≤ p) (hp'' : p ≤ k+1) (hu : 0 < u) (hh : u ≤ h)
    (small : Tiny (test bs ts p) h e) :
    Tiny (test bs (t::ts) (p+1)) (3*h) (8 * (2:ℝ)^(k+1)/u * e) := by
  intro x hx hx'
  obtain ⟨l,hl,h1⟩ := small x hx (by linarith)
  obtain ⟨r,hr,h2⟩ := small (x+2*h) (by linarith) (by linarith)
  have hlr : h ≤ r-l := by linarith [hl.2,hr.1]
  have hsub (z : ℝ) (hz : z ∈ Icc l r) : z ∈ Icc (1:ℝ) 2 :=
    ⟨by linarith [hz.1,hl.1],by linarith [hz.2,hr.2]⟩
  obtain ⟨z,hz,hd⟩ := mean (show l < r by linarith)
    (fun z hz => weighted_z hb ht hp (hsub z hz) ts)
  refine ⟨z,⟨by linarith [hl.1,hz.1],by linarith [hr.2,hz.2]⟩,?_⟩
  have bound (v : ℝ) (hv : v ∈ Icc l r) (hs : |test bs ts p v| ≤ e) :
      |R t v ^ p * test bs ts p v| ≤ (2:ℝ)^(k+1) * e := by
    obtain ⟨hlo,hhi⟩ := quotient ht (hsub v hv)
    have hr0 := zero_lt_one.trans_le hlo
    rw [abs_mul,abs_of_pos (Real.rpow_pos_of_pos hr0 p)]
    apply mul_le_mul _ hs (abs_nonneg _) (by positivity)
    have hpow := Real.rpow_le_rpow hr0.le hhi (by linarith : 0 ≤ p)
    refine hpow.trans ?_
    rw [← Real.rpow_natCast]
    exact Real.rpow_le_rpow_of_exponent_le (by norm_num) (by simpa using hp'')
  have hab := (abs_sub (R t r ^ p * test bs ts p r) (R t l ^ p * test bs ts p l)).trans
    (add_le_add (bound r ⟨by linarith,le_rfl⟩ h2) (bound l ⟨le_rfl,by linarith⟩ h1))
  obtain ⟨hq,hq'⟩ := quotient ht (hsub z (Ioo_subset_Icc_self hz))
  have hq0 := zero_lt_one.trans_le hq
  have hpw : 1/2 ≤ R t z ^ (p-1) := by
    rw [Real.rpow_sub_one hq0.ne']
    exact (le_div_iff₀ hq0).mpr (by linarith [Real.one_le_rpow hq (by linarith : 0 ≤ p)])
  have ha : 1/4 ≤ p * R t z ^ (p-1) := by nlinarith only [hp',hpw]
  rw [hd,abs_mul,abs_mul,abs_of_pos (by linarith : 0 < p * R t z ^ (p-1)),
    abs_of_pos (by linarith : 0 < r-l)] at hab
  have hm := mul_le_mul_of_nonneg_right
    (mul_le_mul ha (hh.trans hlr) hu.le (by linarith)) (abs_nonneg (test bs (t::ts) (p+1) z))
  rw [div_mul_eq_mul_div,le_div_iff₀ hu]
  linarith only [hm,hab]

def grid (k : ℕ) (i : ℕ) : ℝ := 1 + (i:ℝ)/3^k
def gain (k : ℕ) : ℝ := 8 * (2:ℝ)^(k+1)/(1/3^k)

theorem gain_ge (k : ℕ) : 1 ≤ gain k := by
  unfold gain
  rw [le_div_iff₀ (by positivity : (0:ℝ) < 1/3^k)]
  have hu := one_le_pow₀ (n:=k) (show (1:ℝ) ≤ 3 by norm_num)
  have hv := one_le_pow₀ (n:=k+1) (show (1:ℝ) ≤ 2 by norm_num)
  linarith only [one_div_le_one_div_of_le zero_lt_one hu,hv]

theorem grid_in (i : ℕ) (hi : i ≤ 3^k) : grid k i ∈ Icc (1:ℝ) 2 := by
  unfold grid
  have h : (i:ℝ) / 3^k ≤ 1 := (div_le_one (by positivity)).mpr (by exact_mod_cast hi)
  exact ⟨le_add_of_nonneg_right (by positivity),by linarith⟩

theorem start_tiny (bs : List Band)
    (hit : ∀ i ≤ 3^k, |read bs (grid k i)| ≤ e) :
    Tiny (test bs [] (1/2)) (1/3^k) (2*e) := by
  intro x hx hx'
  have hp : (0:ℝ) < 3^k := by positivity
  let i := ⌈(x-1)*3^k⌉₊
  have hi : i ≤ 3^k := by
    apply Nat.ceil_le.mpr
    norm_cast
    push_cast
    exact mul_le_of_le_one_left hp.le
      (by linarith [show (0:ℝ) < 1/3^k by positivity])
  have hlo : (x-1)*3^k ≤ i := Nat.le_ceil _
  have hhi : (i:ℝ) < (x-1)*3^k+1 :=
    Nat.ceil_lt_add_one (mul_nonneg (sub_nonneg.mpr hx) hp.le)
  refine ⟨grid k i,?_,?_⟩
  · unfold grid
    constructor
    · linarith only [(le_div_iff₀ hp).mpr hlo]
    · have hh : (i:ℝ) / 3^k ≤ x-1+1/3^k := by
        rw [div_le_iff₀ hp,add_mul,div_mul_cancel₀ _ hp.ne']
        exact hhi.le
      linarith
  rw [test_nil,abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 2)]
  exact mul_le_mul_of_nonneg_left (hit i hi) (by norm_num)

theorem eliminate (hb : Behind bs) (he : 0 ≤ e)
    (hit : ∀ i ≤ 3^k, |read bs (grid k i)| ≤ e)
    (ht : ∀ t ∈ ts, t ≤ 0) (hl : ts.length ≤ k) :
    ∃ z ∈ Icc (1:ℝ) 2, |test bs ts (1/2+ts.length) z| ≤ (gain k)^k * (2*e) := by
  have hg := gain_ge k
  have hg0 := zero_le_one.trans hg
  have hsmall : Tiny (test bs ts (1/2+ts.length)) (3^ts.length * (1/3^k))
      ((gain k)^ts.length * (2*e)) := by
    induction ts with
    | nil => simpa using start_tiny bs hit
    | cons t ts ih =>
      simp only [List.length_cons] at hl ⊢
      have hsub := ih (fun r hr => ht r (by simp [hr])) (by omega)
      have hlen : (ts.length:ℝ) ≤ k := by exact_mod_cast (show ts.length ≤ k by omega)
      have hu : (0:ℝ) < 1/3^k := by positivity
      have hh := le_mul_of_one_le_left hu.le
        (one_le_pow₀ (n:=ts.length) (show (1:ℝ) ≤ 3 by norm_num))
      have step := tiny_step (k:=k) hb (ht t (by simp)) (Safe.half ts.length)
        (by linarith [Nat.cast_nonneg (α:=ℝ) ts.length]) (by linarith)
        hu hh hsub
      rw [Nat.cast_succ,← add_assoc,pow_succ',pow_succ',mul_assoc,mul_assoc (gain k)]
      exact step
  have hle : (3:ℝ)^ts.length * (1/3^k) ≤ 1 := by
    rw [← mul_div_assoc,mul_one,div_le_one (by positivity)]
    exact pow_le_pow_right₀ (by norm_num) hl
  obtain ⟨z,hz,h⟩ := hsmall 1 le_rfl (by linarith)
  exact ⟨z,⟨hz.1,by linarith [hz.2]⟩,h.trans
    (mul_le_mul_of_nonneg_right (pow_le_pow_right₀ hg hl) (by positivity))⟩

end GrowthOrder.Layers
