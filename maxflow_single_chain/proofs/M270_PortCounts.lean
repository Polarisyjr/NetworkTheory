import M178_BlockBill

namespace Route1.PortCounts
open Classical Finset Departures
noncomputable section
variable {V E : Type} [Fintype E] {D k : ℕ} (G : Graph V E (D:ℝ))

def inc (v : V) := univ.filter (touches G.u G.v v)

theorem degree (v : V) : (inc G v).card ≤ D := by
  have h := G.degree v
  rw [sum_boole] at h
  exact_mod_cast h

def rows (w : Fin k → V) (S : Finset (Fin k)) := S.biUnion fun i => inc G (w i)

theorem volume (w : Fin k → V) (S : Finset (Fin k)) :
    (rows G w S).card ≤ D*S.card := by
  refine card_biUnion_le.trans ((sum_le_sum fun i _ => degree G (w i)).trans ?_)
  simp [mul_comm]

theorem twice (w : Fin k → V) (simple : Function.Injective w)
    (A : Finset (Fin k)) (R : Finset E) :
    (∑ i ∈ A, (R ∩ inc G (w i)).card) ≤ 2*R.card := by
  have one (e) :
      (∑ i ∈ A, if e ∈ inc G (w i) then 1 else 0 : ℕ) ≤ 2 := by
    have z (v) : (∑ i ∈ A, if v = w i then 1 else 0 : ℕ) ≤ 1 := by
      simp only [sum_boole,Nat.cast_id]
      apply card_le_one.mpr
      intro i hi j hj
      exact simple ((mem_filter.mp hi).2.symm.trans (mem_filter.mp hj).2)
    refine le_trans ?_ (Nat.add_le_add (z (G.u e)) (z (G.v e)))
    rw [← sum_add_distrib]
    apply sum_le_sum
    intro i _
    simp only [inc,mem_filter,mem_univ,true_and,touches]
    split_ifs <;> simp_all
  have h := sum_le_sum (s := R) fun e _ => one e
  rw [sum_comm] at h
  simpa only [sum_boole,Nat.cast_id,filter_mem_eq_inter,sum_const,smul_eq_mul,mul_comm] using h

theorem forced {δ : ℝ} (w : Fin k → V) (simple : Function.Injective w)
    (A : Finset (Fin k)) (R : Finset E)
    (trigger : ∀ i ∈ A, δ*D < ((R ∩ inc G (w i)).card:ℝ)) :
    δ*(D*(A.card:ℝ)) ≤ 2*R.card := by
  have h := sum_le_sum (s := A) (fun i hi => (trigger i hi).le)
  rw [sum_const,nsmul_eq_mul] at h
  have z : (∑ i ∈ A, ((R ∩ inc G (w i)).card:ℝ)) ≤ 2*R.card := by
    exact_mod_cast twice G w simple A R
  linarith

-- The erasures entered into the height algorithm include drains.
-- Each such edge is either external or incident to a chosen drain.
theorem actual (w : Fin k → V) (A S : Finset (Fin k)) (R J : Finset E)
    (side : J ⊆ R ∪ rows G w (A ∪ S)) :
    J.card ≤ R.card+D*(A.card+S.card) :=
  (card_le_card side).trans ((card_union_le _ _).trans
    (Nat.add_le_add_left ((volume G w _).trans (Nat.mul_le_mul_left _ (card_union_le _ _))) _))

theorem moved (w : Fin k → V) (M : Finset E)
    (side : M ⊆ rows G w univ) : M.card ≤ D*k :=
  (card_le_card side).trans (by simpa using volume G w univ)

end
end Route1.PortCounts
