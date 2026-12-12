import M170_Projection

namespace Route1.EditSet
open Classical Finset Projection
noncomputable section
variable {E V U : Type} [Fintype E]

def gone (x y : E → Option U) := univ.filter fun e => x e ≠ y e ∧ x e ≠ none
def added (x y : E → Option U) := univ.filter fun e => x e ≠ y e ∧ y e ≠ none

theorem charge (x y : E → Option U) :
    (gone x y).card + (added x y).card = ∑ e, edit (x e) (y e) := by
  unfold gone added
  simp only [card_filter,← sum_add_distrib]
  apply sum_congr rfl
  intro i _
  unfold edit
  split_ifs <;> simp_all

def count {m : ℕ} (R : Finset E) (who : E → Option (Fin m)) (j : Fin m) :=
  (R.filter fun e => who e = some j).card

omit [Fintype E] in
theorem single {m : ℕ} (R : Finset E) (who : E → Option (Fin m)) :
    ∑ j, count R who j ≤ R.card := by
  unfold count
  simp only [card_filter]
  rw [sum_comm]
  refine le_trans (b := ∑ _e ∈ R, 1) (sum_le_sum ?_) (by simp)
  intro i _
  cases who i with
  | none => simp
  | some k => simp

omit [Fintype E] in
theorem released {m : ℕ} (P : Fin m → Finset E) :
    (univ.biUnion P).card ≤ ∑ j, (P j).card := card_biUnion_le

-- Opaque output names are stable as long as they survive a publication.
-- Simultaneous drop/add of a payload gets a fresh output name.
def net (x y : Finset U) := (x \ y).card + (y \ x).card

theorem flux (x y : Finset U) :
    net x y + y.card = 2*(y \ x).card+x.card := by
  have h := card_sdiff_add_card_inter x y
  have k := card_sdiff_add_card_inter y x
  rw [inter_comm y] at k
  unfold net
  omega

theorem conservation (o : ℕ → Finset U) (t : ℕ) :
    (o 0).card + (∑ i ∈ range t, net (o i) (o (i+1))) + (o t).card =
    2*((o 0).card+∑ i ∈ range t, (o (i+1) \ o i).card) := by
  induction t with
  | zero => simp [two_mul]
  | succ t ih =>
    rw [sum_range_succ,sum_range_succ (f := fun i => (o (i+1) \ o i).card)]
    have h := flux (o t) (o (t+1))
    omega

end
end Route1.EditSet
