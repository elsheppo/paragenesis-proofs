import GrowthOrder.Rates

/-!
The phase law in inverse dose resolution U = 1/δ. The threshold c
in these coordinates is a physical half-chord threshold c δ^(a/2).
Both inequalities use the same c. The cost factors never depend on U.
-/
noncomputable section
namespace GrowthOrder.Layers
open Gaps Real

def rate (a : ℝ) (k : ℕ) (U : ℝ) :=
  if a < 2*k then U^((2*k-a)/(2*k-1))
  else if a = 2*k then 1 + a*log U
  else 1 + log (1+a*log U)

variable {k n : ℕ} {a T U ρ c : ℝ}

theorem rates_agree (ha : 1 ≤ a) (hk : 0 < k) (hU : 1 ≤ U) :
    cost (exponent a k) (U^a) = rate a k U := by
  obtain ⟨_,h1,h2,_,h4⟩ := threshold ha (show (1:ℝ) ≤ k by exact_mod_cast hk)
  unfold cost rate
  simp only [h1,h2,Real.log_rpow (zero_lt_one.trans_le hU),← Real.rpow_mul
    (zero_le_one.trans hU),h4]

theorem not_empty (ht : 1 ≤ T) (det : Detect k a T ρ c n) (ha : 1 ≤ a) : 0 < n := by
  have ht0 := zero_lt_one.trans_le ht
  let bs : List Band := [⟨0,T,label true⟩]
  have h : Histories k a T bs := by
    refine ⟨⟨_,_,_,_,0,0,Pair.differ ht0 true,Nat.zero_le _,Nat.zero_le _⟩,?_⟩
    have ha0 : 0 < a := by linarith
    have hd : 0 < 1/a := by positivity
    simpa only [bs,List.map_singleton,List.sum_singleton,Band.dose,Real.zero_rpow hd.ne',sub_zero] using one_le_rpow ht hd.le
  obtain ⟨_,_,f⟩ := det
  obtain ⟨i,_⟩ := f _ h
  exact Nat.zero_lt_of_lt i.isLt

theorem linear_cost (k : ℕ) (hn : 0 < n) : budget n k ≤ budget 1 k * n := by
  unfold budget
  rw [one_mul,mul_right_comm,mul_comm (k+2+1) n]
  apply Nat.mul_le_mul_right
  rw [Nat.mul_add n (k+2) 1, Nat.mul_one]
  omega

/-- For any prescribed number of changes, a sufficiently small fixed
contrast target admits matching upper and lower budgets. The lower bound
quantifies over every fixed set of offsets, including repeated positions.
The upper bound constructs one design before seeing either history. -/
theorem transition (ha : 1 ≤ a) (hk : 0 < k) (hr : 0 < ρ) :
    ∃ c₀ : ℝ, 0 < c₀ ∧ ∀ c : ℝ, 0 < c → c ≤ c₀ →
      ∃ A B : ℝ, 0 < A ∧ 0 < B ∧ ∀ U : ℝ, 1 ≤ U →
        (∀ n : ℕ, Detect k a (U^a) ρ c n → A * rate a k U ≤ n) ∧
        (∃ n : ℕ, Detect k a (U^a) ρ c n ∧ (n:ℝ) ≤ B * rate a k U) := by
  obtain ⟨c₀,h₀,hd⟩ := binary_design ha hk hr
  have he := (exps ha hk).1.trans (exps ha hk).2.2
  have hw : 1 ≤ 1+widthFactor a := by
    have ha0 : 0 < a := by linarith
    apply le_add_of_nonneg_right
    unfold widthFactor
    positivity
  obtain ⟨B,hB,up⟩ := cost_upper he
  refine ⟨c₀,h₀,?_⟩
  intro c hc h
  obtain ⟨C,hC,hscan⟩ := hd c hc h
  obtain ⟨A,hA,down⟩ := cost_lower he hC hw
  have hb : 0 < budget 1 k := by unfold budget; positivity
  refine ⟨1/A,budget 1 k * B,by positivity,by positivity,?_⟩
  intro U hU
  have ht := one_le_rpow hU (zero_le_one.trans ha)
  rw [← rates_agree ha hk hU]
  constructor
  · intro n det
    have hn := not_empty ht det ha
    rw [div_mul_eq_mul_div,one_mul,div_le_iff₀ hA,mul_comm (n:ℝ)]
    exact down _ ht n hn ((hscan _ n ht hn).2 det)
  obtain ⟨n,hn,hit,hsize⟩ := up _ ht
  refine ⟨budget n k,(hscan _ n ht hn).1 hit,?_⟩
  rw [mul_assoc]
  exact le_trans (by exact_mod_cast linear_cost k hn :
    (budget n k:ℝ) ≤ budget 1 k * (n:ℝ))
    (mul_le_mul_of_nonneg_left hsize (by positivity))

end GrowthOrder.Layers
