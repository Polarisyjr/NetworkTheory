import M244_Isolation

namespace Route1.TransportTie
open Classical Finset Isolation Terminal Fibers
noncomputable section
variable {V E : Type} [Fintype E] {r : ℕ}
variable (a b : E → V) (d : V → ℝ)

def feasible := {f : E → ℝ | (∀ j, 0 ≤ f j) ∧ net a b f = d}

def line (f g : E → ℝ) (t : ℝ) (j : E) := f j+t*(f j-g j)

theorem along {f g : E → ℝ} (hf : f ∈ feasible a b d) (hg : g ∈ feasible a b d)
    (t : ℝ) (pos : ∀ j, 0 ≤ line f g t j) : line f g t ∈ feasible a b d := by
  refine ⟨pos,?_⟩
  have row (p : E → V) (v) :
      collect p (line f g t) 1 v = collect p f 1 v + t*(collect p f 1 v-collect p g 1 v) := by
    unfold collect
    rw [← sum_sub_distrib,mul_sum,← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    by_cases h : p i = v <;> simp [h,line]
  funext v
  have u := congrFun hf.2 v
  have w := congrFun hg.2 v
  unfold net at u w ⊢
  rw [row,row]
  linarith only [u,congrArg (fun z => t*z) u,congrArg (fun z => t*z) w]

theorem edge {f g : E → ℝ} (hf : ∀ i, 0 ≤ f i)
    (larger : ∃ i, f i < g i) :
    ∃ t i, (∀ j, 0 ≤ line f g t j) ∧ line f g t i = 0 ∧ 0 < g i := by
  let S := univ.filter (fun i => f i < g i)
  obtain ⟨j,hj⟩ := larger
  have hs : S.Nonempty := ⟨j,mem_filter.mpr ⟨mem_univ _,hj⟩⟩
  let ratio (i) := f i/(g i-f i)
  obtain ⟨i,hi,minimal⟩ := exists_min_image S ratio hs
  have le : f i < g i := (mem_filter.mp hi).2
  have t : 0 ≤ ratio i := div_nonneg (hf i) (sub_nonneg.mpr le.le)
  refine ⟨ratio i,i,?_,?_,(hf i).trans_lt le⟩
  · intro k
    unfold line
    by_cases h : f k < g k
    · have z := (le_div_iff₀ (sub_pos.mpr h)).mp
        (minimal k (mem_filter.mpr ⟨mem_univ _,h⟩))
      linarith only [z]
    exact add_nonneg (hf _) (mul_nonneg t (sub_nonneg.mpr (le_of_not_gt h)))
  have z := div_mul_cancel₀ (f i) (sub_pos.mpr le).ne'
  unfold line ratio
  linarith only [z]

variable (c : E → ℝ) (x : Seed E r)

theorem different {f g : E → ℝ}
    (hf : optimal (feasible a b d) c x f) (hg : optimal (feasible a b d) c x g)
    (larger : ∃ i, f i < g i) : tie (feasible a b d) c x = 1 := by
  obtain ⟨t,i,pos,zero,used⟩ := edge hf.1.1 larger
  have same : cost c x (line f g t) = cost c x f+t*(cost c x f-cost c x g) := by
    unfold cost
    rw [← sum_sub_distrib,mul_sum,← sum_add_distrib]
    apply sum_congr rfl
    intro j _
    unfold line
    ring
  rw [le_antisymm (hg.2 _ hf.1) (hf.2 _ hg.1),sub_self,mul_zero,add_zero] at same
  have ok : optimal (feasible a b d) c x (line f g t) :=
    ⟨along a b d hf.1 hg.1 t pos,fun z hz => same.le.trans (hf.2 z hz)⟩
  exact if_pos ⟨i,_,g,ok,hg,zero,used⟩

theorem unique (no : tie (feasible a b d) c x ≠ 1)
    {f g} (hf : optimal (feasible a b d) c x f) (hg : optimal (feasible a b d) c x g) :
    f = g := by
  funext i
  exact le_antisymm
    (le_of_not_gt fun h => no (different a b d c x hg hf ⟨i,h⟩))
    (le_of_not_gt fun h => no (different a b d c x hf hg ⟨i,h⟩))

end
end Route1.TransportTie
