import GrowthOrder.Local

/-! Put a normalized cluster into an empty window of the actual stone. -/
noncomputable section
namespace GrowthOrder.Layers

def Clear (bs : List Band) (l h : ℝ) :=
  ∀ b ∈ bs, b.hi ≤ l ∨ l+2*h ≤ b.lo

def Thin (bs : List Band) (T : ℝ) := ∀ b ∈ bs, b.hi-b.lo ≤ T/4

def shift (l h : ℝ) (b : Band) : Band := ⟨(b.lo-l)/h,(b.hi-l)/h,b.s⟩

def before (l : ℝ) (bs : List Band) := bs.filter (fun b => decide (b.hi ≤ l))
def visible (bs : List Band) (l h : ℝ) := (before l bs).map (shift l h)

variable {bs : List Band} {b : Band} {a T l h M w : ℝ} {k : ℕ}

theorem mem_before : b ∈ before l bs ↔ b ∈ bs ∧ b.hi ≤ l := by simp [before]

theorem window_read (valid : ∀ d ∈ bs, d.lo ≤ d.hi) (hc : Clear bs l h) (hh : 0 < h) {z : ℝ} (hz : z ≤ 2) :
    read bs (l+h*z) = Real.sqrt h * read (visible bs l h) z := by
  induction bs with
  | nil => simp [read,visible,before]
  | cons b bs ih =>
    have hbh := valid b (by simp)
    have i := ih (fun d hd => valid _ (List.mem_cons_of_mem _ hd)) (fun d hd => hc _ (List.mem_cons_of_mem _ hd))
    by_cases hb : b.hi ≤ l
    · have he (x : ℝ) : Real.sqrt (l+h*z-x) =
          Real.sqrt h * Real.sqrt (z-(x-l)/h) := by
        rw [← Real.sqrt_mul hh.le]
        congr 1
        field_simp
        ring
      have hv : visible (b::bs) l h = shift l h b :: visible bs l h := by
        simp [visible,before,hb]
      rw [hv,read,List.map_cons,List.sum_cons,read,List.map_cons,List.sum_cons,mul_add]
      unfold read at i
      rw [i]
      simp only [chord,shift]
      rw [he,he]
      ring
    · have hr := (hc b (by simp)).resolve_left hb
      have ht := mul_le_mul_of_nonneg_left hz hh.le
      have hv : visible (b::bs) l h = visible bs l h := by simp [visible,before,hb]
      rw [hv,read,List.map_cons,List.sum_cons]
      have he : chord (l+h*z) b = 0 := by
        rw [chord,Real.sqrt_eq_zero_of_nonpos (by linarith : l+h*z-b.lo ≤ 0),
          Real.sqrt_eq_zero_of_nonpos (by linarith : l+h*z-b.hi ≤ 0)]
        simp
      rw [he,zero_add]
      exact i

theorem window_scan (prof : Profile k a T bs) (hk : 0 < k)
    (hh : 0 < h) (hh' : h ≤ T) (hc : Clear bs l h)
    (hM : 1 ≤ M) (hw : 0 < w) (hw' : w ≤ 1/32)
    (mem : b ∈ bs) (close : l-b.hi ≤ M*h) (hl : b.hi ≤ l)
    (wide : 4*w*h ≤ b.hi-b.lo) (thin : w = 1/32 ∨ Thin bs T) :
    ∃ i ≤ 3^k, Real.sqrt h * (localC k M * w^k) ≤ |read bs (l+h*grid k i)| := by
  have hin (d : Band) (hd : d ∈ before l bs) := (mem_before.mp hd).1
  have hsub : List.Sublist (before l bs) bs := List.filter_sublist
  have ho : Ordered (visible bs l h) := by
    unfold Ordered visible
    rw [List.pairwise_map]
    refine (prof.ord.sublist hsub).imp ?_
    intro d f hdf
    exact div_le_div_of_nonneg_right (sub_le_sub hdf (le_refl l)) hh.le
  have hb : Behind (visible bs l h) := by
    intro d hd
    obtain ⟨f,hf,rfl⟩ := List.mem_map.mp hd
    have h' := (prof.good f (hin _ hf)).2.1
    exact ⟨div_lt_div_of_pos_right (sub_lt_sub_right h' _) hh,
      div_nonpos_of_nonpos_of_nonneg (sub_nonpos.mpr (mem_before.mp hf).2) hh.le⟩
  have hs : ∀ d ∈ visible bs l h, |d.s| = 1 := by
    intro d hd
    obtain ⟨f,hf,rfl⟩ := List.mem_map.mp hd
    exact (prof.good f (hin _ hf)).2.2.2
  have len : (visible bs l h).length = (before l bs).length := by simp [visible]
  have hn := len.le.trans (hsub.length_le.trans prof.count)
  have hr : Room k (visible bs l h) w := by
    intro he
    rcases thin with heq|ht
    · exact Or.inl heq
    have heq := hsub.eq_of_length_le (prof.count.trans (he.symm.le.trans len.le))
    have hb' : bs.length = k+1 := by rw [← heq,← len,he]
    obtain ⟨⟨f,hf,hf'⟩,⟨g,hg,hg'⟩⟩ := prof.ends hb'
    right
    unfold visible
    rw [heq]
    refine ⟨shift l h f,List.mem_map_of_mem hf,shift l h g,List.mem_map_of_mem hg,?_⟩
    simp only [shift]
    rw [← le_sub_iff_add_le',← sub_div,le_div_iff₀ hh]
    linarith only [ht f hf,ht g hg,hf',hg',hh']
  have hmem : shift l h b ∈ visible bs l h :=
    List.mem_map_of_mem (mem_before.mpr ⟨mem,hl⟩)
  have hnear : -M ≤ (shift l h b).hi := (le_div_iff₀ hh).mpr (by linarith only [close])
  have hwid : 4*w ≤ (shift l h b).hi - (shift l h b).lo := by
    simp only [shift,← sub_div]
    exact (le_div_iff₀ hh).mpr (by linarith only [wide])
  obtain ⟨i,hi,hi'⟩ := local_scan ho hb hs hk hn hr hM hw hw' hmem hnear hwid
  refine ⟨i,hi,?_⟩
  rw [window_read (fun _ hm => (prof.good _ hm).2.1.le) hc hh (grid_in i hi).2,abs_mul,abs_of_nonneg (Real.sqrt_nonneg h)]
  exact mul_le_mul_of_nonneg_left hi' (Real.sqrt_nonneg _)

end GrowthOrder.Layers
