import M204_EscapeMass
import M185_Expansion

namespace Route1.OuterPorts
open Finset Classical Lazy Decision Levels Replay
noncomputable section
variable {I E : Type} [Fintype E] {D : ℤ}
variable (G : Graph I E (D:ℝ)) (C : Finset I)

def ends (u v i : I) : ℤ :=
  (if u = i then 1 else 0)+(if v = i then 1 else 0)

theorem degree (i : I) : ∑ e ∈ edges G C, ends (G.u e) (G.v e) i ≤ D := by
  have q := G.degree i
  unfold Terminal.collect at q
  have a : (∑ e, ends (G.u e) (G.v e) i : ℤ) ≤ D := by
    unfold ends
    rw [sum_add_distrib]
    simp only [one_mul] at q
    exact_mod_cast q
  refine le_trans ?_ a
  apply sum_le_sum_of_subset_of_nonneg (subset_univ _)
  intro e _ _
  unfold ends
  split_ifs <;> norm_num

def core : HeightCut.Graph I ↥(edges G C) where
  u e := G.u e.val
  v e := G.v e.val
  d _ := D
  lost i := ∑ e, if e ∈ edges G C then 0 else if i ∈ C then ends (G.u e) (G.v e) i else 0
  nonneg i := by
    apply sum_nonneg
    intro e _
    unfold ends
    split_ifs <;> norm_num
  degree i := by
    change (∑ e : ↥(edges G C), ends (G.u e.val) (G.v e.val) i) ≤ D
    rw [Finset.sum_coe_sort (f := fun e => ends (G.u e) (G.v e) i)]
    exact degree G C i

def cross (X : Finset I) (e : E) : ℤ :=
  if G.u e ∈ X then (if G.v e ∈ X then 0 else 1) else (if G.v e ∈ X then 1 else 0)

theorem inner (X : Finset I) :
    (∑ e, HeightCut.width (core G C) X e) =
      ∑ e, if e ∈ edges G C then cross G X e else 0 := by
  change (∑ e : ↥(edges G C), cross G X e.val) = _
  rw [Finset.sum_coe_sort,← sum_filter,filter_mem_eq_inter,univ_inter]

theorem ports (X : Finset I) (sub : X ⊆ C) :
    (∑ i ∈ X, (core G C).lost i) =
      ∑ e, if e ∈ edges G C then 0 else cross G X e := by
  simp only [core]
  rw [sum_comm]
  apply sum_congr rfl
  intro e _
  by_cases h : e ∈ edges G C
  · simp [h]
  have dis : G.u e ∈ X → G.v e ∉ X := fun a b =>
    h (mem_filter.mpr ⟨mem_univ _,sub a,sub b⟩)
  simp only [h,if_false]
  rw [sum_congr (s₁ := X) rfl (fun i hi => if_pos (sub hi))]
  unfold ends
  rw [sum_add_distrib]
  by_cases a : G.u e ∈ X
  · simp [cross,a,dis a]
  by_cases b : G.v e ∈ X <;> simp [cross,a,b]

theorem split (X : Finset I) (sub : X ⊆ C) :
    variation G (mark X) =
      (((∑ e, HeightCut.width (core G C) X e) + ∑ i ∈ X, (core G C).lost i : ℤ) : ℝ) := by
  rw [inner,ports G C X sub,← sum_add_distrib,Int.cast_sum]
  apply sum_congr rfl
  intro e _
  by_cases a : G.u e ∈ X <;> by_cases b : G.v e ∈ X <;>
    by_cases h : e ∈ edges G C <;> norm_num [diff,mark,a,b,h,cross]

end
end Route1.OuterPorts
