import GrowthOrder.Budget

/-!
At the quartic clock, the exact exponential base for the squared depth that n
rays can scan is B = 1 + c^(-2/3) at any fixed threshold 0 < c ≤ 1/64.
The construction reserves one site for the rim, then takes geometric steps in
a shifted dose coordinate. All sites are chosen before the doublet location.
-/

noncomputable section
namespace GrowthOrder.Gaps
namespace Quartic

variable {x m d u v s : ℝ}

def root (x : ℝ) := x^(1/4:ℝ)

theorem root_nonneg (hx : 0 ≤ x) : 0 ≤ root x := Real.rpow_nonneg hx _

theorem root_pow (hx : 0 ≤ x) : (root x)^4 = x := by
  unfold root
  rw [← Real.rpow_mul_natCast hx]
  norm_num

theorem compare (hv : 0 ≤ v) (h : u^4 ≤ v^4) : u ≤ v := by
  by_contra! h'
  exact (not_lt_of_ge h) (pow_lt_pow_left₀ h' hv (by decide))

theorem pow_root (hx : 0 ≤ x) : root (x^4) = x := by
  have h := root_pow (pow_nonneg hx 4)
  exact le_antisymm (compare hx h.le) (compare (root_nonneg (pow_nonneg hx 4)) h.ge)

/-- The algebraic relation fixes the unique positive base, avoiding any
rounding in the statement for a particular threshold. -/
structure Setting where
  B : ℝ
  c : ℝ
  hb : 17 ≤ B
  hc : 0 < c
  eqn : c^2 * (B-1)^3 = 1

variable (A : Setting)

def ratio := root A.B

theorem fourth : (ratio A)^4 = A.B := root_pow (by linarith [A.hb])

theorem two : 2 ≤ ratio A := by
  have h : 0 ≤ A.B := by linarith [A.hb]
  apply compare (root_nonneg h)
  rw [show (root A.B)^4 = A.B from fourth A]
  linarith only [A.hb]

theorem ratio_pos : 0 < ratio A := by linarith [two A]

def band (u : ℝ) := (u+1)^4-u^4

theorem width (hu : 0 ≤ u) : widthAt 4 (u^4) = band u := by
  unfold widthAt
  rw [show (u^4:ℝ)^(1/(4:ℝ)) = u from pow_root hu]
  change (u+1)^(↑(4:ℕ):ℝ)-u^4 = (u+1)^4-u^4
  rw [Real.rpow_natCast]

theorem estimates (hu : 0 ≤ u) :
    1 ≤ band u ∧ 4*(u+1/2)^3 ≤ band u ∧ band u ≤ 4*(u+1)^3 := by
  unfold band
  constructor
  · linarith only [hu, sq_nonneg u, pow_nonneg hu 3]
  constructor
  · linarith only [hu]
  · linarith only [hu, sq_nonneg u]

/-- The two bounds on reach differ by at most one width. -/
theorem enough (hm : 1 ≤ m) (hd : m ≤ d) (h : 256*d^3 ≤ (A.B-1)^3*m^4) :
    A.c ≤ doublet m d := by
  have hm0 : 0 < m := by linarith
  have hd0 : 0 < d := hm0.trans_le hd
  have hs : 0 ≤ doublet m d := abs_nonneg _
  by_contra! hsmall
  have he := mul_lt_mul_of_pos_right
    (pow_lt_pow_left₀ hsmall hs (show (2:ℕ) ≠ 0 by decide)) (pow_pos hd0 3)
  have h' := mul_le_mul_of_nonneg_left h (sq_nonneg A.c)
  rw [← mul_assoc (A.c^2) ((A.B-1)^3), A.eqn] at h'
  linarith only [he,h',(doublet_sandwich hm0.le hd).2]

theorem limit (hm : 1 ≤ m) (hit : A.c ≤ doublet m d) :
    0 ≤ d ∧ 256*(d-m)^3 ≤ (A.B-1)^3*m^4 := by
  constructor
  · by_contra! h
    unfold doublet at hit
    rw [Real.sqrt_eq_zero_of_nonpos h.le,
        Real.sqrt_eq_zero_of_nonpos (by linarith : d-m/2 ≤ 0),
        Real.sqrt_eq_zero_of_nonpos (by linarith : d-m ≤ 0)] at hit
    norm_num at hit
    exact (not_lt_of_ge hit) A.hc
  have hb : 0 < A.B-1 := by linarith [A.hb]
  by_cases hd : m ≤ d
  · have he := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ A.hc.le hit 2)
      (pow_nonneg (sub_nonneg.mpr hd) 3)
    have h' : A.c^2 * (256*(d-m)^3) ≤ m^4 := by
      linarith only [he,(doublet_sandwich (by linarith : 0 ≤ m) hd).1]
    have h'' := mul_le_mul_of_nonneg_left h' (pow_pos hb 3).le
    rwa [← mul_assoc,mul_comm _ (A.c^2),A.eqn,one_mul] at h''
  · have h : d-m ≤ 0 := by linarith
    have hm0 : 0 < m := by linarith
    have h' : 0 ≤ (A.B-1)^3*m^4 := by positivity
    linarith only [mul_nonpos_of_nonneg_of_nonpos (sq_nonneg (d-m)) h,h']

theorem necessary_site (hu : 0 ≤ u) (hv : 0 ≤ v)
    (hit : A.c ≤ doublet (band u) (v^4-u^4)) :
    u ≤ v ∧ v ≤ ratio A*(u+1) := by
  obtain ⟨hm,_,hmax⟩ := estimates hu
  obtain ⟨h0,h⟩ := limit A hm hit
  have hB : 0 < A.B-1 := by linarith [A.hb]
  have hb : v^4-u^4-band u ≤ (A.B-1)*(u+1)^4 := by
    by_contra! hlt
    have hc := pow_lt_pow_left₀ hlt (by positivity) (show (3:ℕ) ≠ 0 by decide)
    have hup := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (zero_le_one.trans hm) hmax 4)
      (pow_pos hB 3).le
    linarith only [hc,h,hup]
  have hr := ratio_pos A
  refine ⟨compare hv (sub_nonneg.mp h0), compare (by positivity) ?_⟩
  rw [mul_pow, fourth]
  unfold band at hb
  linarith only [hb]

theorem sufficient_site (hu : 0 ≤ u) (hl : u+1 ≤ v)
    (hh : v ≤ ratio A*(u+7/16)) : A.c ≤ doublet (band u) (v^4-u^4) := by
  obtain ⟨hm,hmin,_⟩ := estimates hu
  have hmd : band u ≤ v^4-u^4 := sub_le_sub (pow_le_pow_left₀ (by positivity) hl 4) le_rfl
  refine enough A hm hmd ?_
  have h1 := pow_le_pow_left₀ (by linarith : 0 ≤ v) hh 4
  rw [mul_pow,fourth] at h1
  have h2 : v^4-u^4 ≤ (A.B-1)*(u+1/2)^4 := by
    have h4 := pow_le_pow_left₀ (by positivity : 0 ≤ u+7/16)
      (by linarith : u+7/16 ≤ u+1/2) 4
    have hadj := mul_nonneg (sub_nonneg.mpr A.hb) (sub_nonneg.mpr h4)
    linarith only [h1,hu,sq_nonneg u,pow_nonneg hu 3,hadj]
  have h3 := pow_le_pow_left₀ (zero_le_one.trans (hm.trans hmd)) h2 3
  have hB : 0 < A.B-1 := by linarith [A.hb]
  have hlow := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity) hmin 4)
    (pow_pos hB 3).le
  linarith only [h3,hlow]

def step (v : ℝ) := ratio A * max v 0

theorem mono : Monotone (step A) := by
  intro a b hab
  exact mul_le_mul_of_nonneg_left (max_le_max hab le_rfl) (ratio_pos A).le

theorem it (hv : 0 ≤ v) (n : ℕ) : (step A)^[n] v = (ratio A)^n * v := by
  induction n with
  | zero => simp
  | succ n ih =>
    have hr := ratio_pos A
    rw [Function.iterate_succ_apply',ih,step,max_eq_left (by positivity),pow_succ]
    ring

theorem advance (v : ℝ) : v ≤ step A v := by
  have hr : 1 ≤ ratio A := by linarith [two A]
  exact (le_max_left v 0).trans
    (le_mul_of_one_le_left (le_max_right v 0) hr)

theorem rim (hu : 0 ≤ u) (hs : (u+1)^4 ≤ s) (hu' : u ≤ 1/4) :
    A.c ≤ doublet (band u) (min s (5/2)-u^4) := by
  have h1 : (u+1)^4 ≤ 5/2 := by
    linarith only [pow_le_pow_left₀ (by positivity : 0 ≤ u+1)
      (show u+1 ≤ 5/4 by linarith) 4]
  have hm := (estimates hu).1
  have hd : band u ≤ min s (5/2)-u^4 := sub_le_sub (le_min hs h1) le_rfl
  refine enough A hm hd ?_
  have h2 : min s (5/2)-u^4 ≤ 5/2 := by
    linarith only [min_le_right s (5/2), pow_nonneg hu 4]
  have hb := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 16)
    (by linarith [A.hb] : 16 ≤ A.B-1) 3
  have hm4 := pow_le_pow_left₀ zero_le_one hm 4
  have hprod := mul_le_mul hb hm4 (by norm_num) (by linarith)
  linarith only [pow_le_pow_left₀ (zero_le_one.trans (hm.trans hd)) h2 3,hprod]

end Quartic

open Quartic

variable (A : Setting)

/-- Every successful fixed design for quartic doublets obeys this bound. -/
theorem quartic_necessary {n : ℕ} {T : ℝ} (ht : 1 ≤ T) (hs : Scans n 4 T A.c) :
    T ≤ 16 * A.B^n := by
  obtain ⟨p,hp,hit⟩ := hs
  have ht0 := zero_le_one.trans ht
  have hr := ratio_pos A
  have ht1 : 1 ≤ root T := compare (root_nonneg ht0) (by rw [root_pow ht0]; simpa)
  have he : root T + 1 ≤ (step A)^[n] 2 := by
    apply reach_bound (f := step A) (continuous_const.mul (continuous_id.max continuous_const))
      (advance A) (by linarith) (fun i => root (p i) + 2)
    intro y hy hy'
    let u := y-2
    have hu : 0 ≤ u := by unfold u; linarith
    have hs : (u+1)^4 ≤ T := by
      have h := pow_le_pow_left₀ (by positivity : 0 ≤ u+1)
        (show u+1 ≤ root T by unfold u; linarith only [hy']) 4
      rwa [root_pow ht0] at h
    have hfit : u^4 + widthAt 4 (u^4) ≤ T := by
      rw [width hu,band]
      linarith only [hs]
    obtain ⟨i,hi⟩ := hit _ (pow_nonneg hu 4) hfit
    rw [width hu] at hi
    have hp0 := (hp i).1
    obtain ⟨hl,hh⟩ := necessary_site A hu (root_nonneg hp0) (by rwa [root_pow hp0])
    refine ⟨i,?_,?_⟩
    · unfold u at hl
      linarith only [hl]
    · rw [step, max_eq_left (by linarith : 0 ≤ y)]
      unfold u at hh
      linarith only [hh,two A]
  rw [it A (by norm_num)] at he
  have h := pow_le_pow_left₀ (root_nonneg ht0)
    (show root T ≤ (ratio A)^n*2 by linarith only [he]) 4
  rw [root_pow ht0,mul_pow,← pow_mul,Nat.mul_comm,pow_mul,fourth] at h
  linarith only [h]

/-- One site at the rim and n in a shifted geometric sequence suffice.
The 4096 here is 8^4, the cost of a shift in dose, independent of n. -/
theorem quartic_sufficient {n : ℕ} {T : ℝ} (ht : 1 ≤ T) (h : 4096*T ≤ A.B^n) :
    Scans (n+1) 4 T A.c := by
  have hn : 0 < n := by
    by_contra! hzero
    rw [Nat.eq_zero_of_le_zero hzero,pow_zero] at h
    linarith
  have ht0 := zero_le_one.trans ht
  let s := root T
  have hs : 0 ≤ s := root_nonneg ht0
  have hs4 : s^4 = T := root_pow ht0
  have hr := ratio_pos A
  have hs' : s ≤ (ratio A)^n * (1/8) := by
    apply compare (by positivity)
    rw [hs4,mul_pow,← pow_mul,Nat.mul_comm,pow_mul,fourth]
    linarith only [h]
  have reach : s-9/8 ≤ (step A)^[n] (1/8) := by
    rw [it A (by norm_num)]
    linarith only [hs']
  let ray (i : Fin n) := min (s-9/8) ((step A)^[i.val+1] (1/8)) + 9/8
  let p : Fin (n+1) → ℝ := Fin.cons (min T (5/2)) (fun i => (ray i)^4)
  refine ⟨p,?_,?_⟩
  · intro j
    refine Fin.cases ?_ (fun i => ?_) j
    · simp only [p,Fin.cons_zero]
      exact ⟨le_min ht0 (by norm_num),min_le_left _ _⟩
    · simp only [p,Fin.cons_succ]
      have hv : 0 ≤ ray i := by
        unfold ray
        rw [it A (by norm_num : (0:ℝ) ≤ 1/8)]
        apply sub_le_iff_le_add.mp
        exact le_min (by linarith only [hs]) (by linarith only [show 0 ≤ (ratio A)^(i.val+1) * (1/8) by positivity])
      have hv' : ray i ≤ s := by
        unfold ray
        linarith only [min_le_left (s-9/8) ((step A)^[i.val+1] (1/8))]
      exact ⟨pow_nonneg hv 4,(pow_le_pow_left₀ hv hv' 4).trans hs4.le⟩
  intro x hx
  let u := root x
  have hu : 0 ≤ u := root_nonneg hx
  have he : u^4 = x := root_pow hx
  rw [← he,width hu]
  intro fit
  have hf : (u+1)^4 ≤ T := by unfold band at fit; linarith only [fit]
  by_cases hsmall : u ≤ 1/4
  · refine ⟨0,?_⟩
    simp only [p,Fin.cons_zero]
    exact rim A hu hf hsmall
  have hmax := compare hs (hf.trans hs4.ge)
  obtain ⟨i,hl,hh⟩ := greedy_hit (mono A) hn reach (u-1/8)
    (by linarith only [hsmall]) (by linarith only [hmax])
  refine ⟨i.succ,?_⟩
  simp only [p,Fin.cons_succ]
  apply sufficient_site A hu
  · unfold ray
    linarith only [hl]
  · rw [step,max_eq_left (by linarith : 0 ≤ u-1/8)] at hh
    unfold ray
    linarith only [hh,two A]

/-- The logarithmic ray count has an additive uncertainty of at most
four above the first n for which the desired depth is at most A.B^n. -/
theorem quartic_rate {T : ℝ} (ht : 1 ≤ T) (n : ℕ) :
    (T ≤ A.B^n → Scans (n+4) 4 T A.c) ∧
    (Scans n 4 T A.c → T ≤ 16 * A.B^n) := by
  refine ⟨fun h => quartic_sufficient A (n:=n+3) ht ?_,quartic_necessary A ht⟩
  rw [pow_add]
  have hb := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 17) A.hb 3
  have ht' : 0 ≤ A.B^n := (zero_le_one.trans ht).trans h
  linarith only [ht,h,mul_le_mul_of_nonneg_left hb ht']

/-- A direct statement in terms of the detector threshold alone. -/
theorem quartic_threshold {c T : ℝ} (hc : 0 < c) (hc' : c ≤ 1/64)
    (ht : 1 ≤ T) (n : ℕ) :
    let B := 1 + (1/c^2)^(1/3:ℝ)
    (T ≤ B^n → Scans (n+4) 4 T c) ∧
    (Scans n 4 T c → T ≤ 16 * B^n) := by
  let y := (1/c^2)^(1/3:ℝ)
  have hy : y^3 = 1/c^2 := by
    unfold y
    rw [← Real.rpow_mul_natCast (by positivity : 0 ≤ 1/c^2)]
    norm_num
  have hy16 : 16 ≤ y := by
    have h : 4096 ≤ 1/c^2 := (le_div_iff₀ (by positivity)).mpr
      (by linarith only [pow_le_pow_left₀ hc.le hc' 2])
    by_contra! hlt
    have hy0 : 0 ≤ y := by unfold y; positivity
    linarith only [pow_lt_pow_left₀ hlt hy0 (show (3:ℕ) ≠ 0 by decide),h,hy]
  have heq : c^2 * (1+y-1)^3 = 1 := by
    rw [show 1+y-1 = y by ring,hy]
    field_simp
  exact quartic_rate ⟨1+y,c,by linarith,hc,heq⟩ ht n

/-- The particular threshold used throughout the rest of the study. -/
theorem quartic_base {T : ℝ} (ht : 1 ≤ T) (n : ℕ) :
    (T ≤ 17^n → Scans (n+4) 4 T (1/64)) ∧
    (Scans n 4 T (1/64) → T ≤ 16 * 17^n) :=
  quartic_rate ⟨17,1/64,le_rfl,by norm_num,by norm_num⟩ ht n

/-- At integer powers of the base, four rays separate the lower and upper
budgets. This also rules out an improvement to any larger exponential base
even with an arbitrary fixed multiplicative constant. -/
theorem quartic_window (n : ℕ) :
    (¬ Scans n 4 (17^(n+1)) (1/64)) ∧ Scans (n+1+4) 4 (17^(n+1)) (1/64) := by
  have ht : (1:ℝ) ≤ 17^(n+1) := one_le_pow₀ (by norm_num)
  refine ⟨fun hs => ?_, (quartic_base ht (n+1)).1 le_rfl⟩
  have h := (quartic_base ht n).2 hs
  rw [pow_succ] at h
  linarith only [h,show 0 < (17:ℝ)^n by positivity]

end GrowthOrder.Gaps
