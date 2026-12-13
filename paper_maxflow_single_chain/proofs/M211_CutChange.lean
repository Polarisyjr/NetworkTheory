import M209_NodeLaw

namespace Route1.CutChange
open Finset Classical Decision Levels Replay OuterPorts Evolve
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {D : ℤ}
variable (G : Lazy.Graph I E (D:ℝ))

def bd (C : Finset I) := ∑ e, cross G C e

omit [Fintype I] in
theorem orig (C : Finset I) : variation G (mark C) = (bd G C:ℝ) := by
  rw [bd,Int.cast_sum]
  apply sum_congr rfl
  intro e _
  by_cases a : G.u e ∈ C <;> by_cases b : G.v e ∈ C <;>
    norm_num [Lazy.diff,mark,cross,a,b]

omit [Fintype I] in
theorem current (C S : Finset I) :
    variation (induced G C) (mark S) = ((∑ e, HeightCut.width (core G C) S e : ℤ):ℝ) := by
  rw [Int.cast_sum]
  apply sum_congr rfl
  intro e _
  by_cases a : G.u e.val ∈ S <;> by_cases b : G.v e.val ∈ S <;>
    norm_num [Lazy.diff,mark,induced,HeightCut.width,core,a,b]

omit [Fintype I] in
theorem change (C S : Finset I) (sub : S ⊆ C) :
    bd G (C \ S) + (∑ i ∈ S, (core G C).lost i) =
    bd G C + ∑ e, HeightCut.width (core G C) S e := by
  rw [bd,bd,ports G C S sub,OuterPorts.inner,← sum_add_distrib,← sum_add_distrib]
  apply sum_congr rfl
  intro e _
  have x : G.u e ∈ S → G.u e ∈ C := fun h => sub h
  have y : G.v e ∈ S → G.v e ∈ C := fun h => sub h
  by_cases a : G.u e ∈ C <;> by_cases b : G.v e ∈ C <;>
    by_cases c : G.u e ∈ S <;> by_cases f : G.v e ∈ S <;>
    simp_all [cross,edges]

def cheap (p : ℝ) (R : Finset I) :=
  variation G (mark R) ≤ p*D*((Fintype.card I:ℝ)-R.card)

theorem start (p : ℝ) : cheap G p univ := by
  simp [cheap,variation,Lazy.diff,mark]

theorem keep (hd : 0 < D) (p : ℝ) (hp : 0 < p)
    (L : List (Finset I)) (R : Finset I) (g : I → Bool) (h : cheap G p R) :
    cheap G p (active G p L R g) ∧ R.card ≤ 9*(active G p L R g).card := by
  unfold active
  split
  · exact ⟨h,by omega⟩
  rename_i fail
  let S := cut G p L R g
  obtain ⟨_,sub,bal,width,_⟩ := (Evolve.take G p L R (by exact_mod_cast hd) hp g fail).1
  have card (A : Finset I) : size A = A.card := by simp [size,mark,← sum_filter]
  rw [card,card] at bal
  rw [card,current] at width
  have less : bd G (R \ S) ≤ bd G R + ∑ e, HeightCut.width (core G R) S e := by
    rw [← change G R S sub]
    exact le_add_of_nonneg_right (sum_nonneg fun i _ => (core G R).nonneg i)
  have v := (Int.cast_le (R := ℝ)).mpr less
  rw [Int.cast_add] at v
  unfold cheap at *
  rw [orig] at h ⊢
  rw [card_sdiff sub]
  constructor
  · rw [Nat.cast_sub (card_le_card sub)]
    unfold S at v
    linarith
  · have q : 9*S.card ≤ 8*R.card := by unfold S; exact_mod_cast bal
    unfold S at q
    omega

end
end Route1.CutChange
