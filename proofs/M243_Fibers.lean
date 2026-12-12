import M242_Execution

namespace Route1.Fibers
open Classical Finset
noncomputable section
variable {E : Type} [Fintype E] {r : ℕ}

abbrev Seed (E : Type) (r : ℕ) := E → Fin r

def exchange (e : E) (z : Seed E r × Fin r) :=
  (Function.update z.1 e z.2, z.1 e)

omit [Fintype E] in
theorem twice (e : E) : Function.Involutive (exchange (r := r) e) := by
  intro z
  simp [exchange]

def bit (p : Prop) : ℝ := if p then 1 else 0

omit [Fintype E] in
theorem bit_pos (p : Prop) : 0 ≤ bit p := by unfold bit; split <;> norm_num

theorem fiber (e : E) (bad : Seed E r → Prop)
    (unique : ∀ x a b, bad (Function.update x e a) → bad (Function.update x e b) → a = b) :
    (∑ x, bit (bad x))*r ≤ Fintype.card (Seed E r) := by
  have one (x) : ∑ i : Fin r, bit (bad (Function.update x e i)) ≤ 1 := by
    by_cases h : ∃ i, bad (Function.update x e i)
    · obtain ⟨i,hi⟩ := h
      rw [sum_eq_single i]
      · simp [bit,hi]
      · intro j _ ne
        exact if_neg (fun hj => ne (unique x j i hj hi))
      simp
    push_neg at h
    simp [bit,h]
  let f := fun (z : Seed E r × Fin r) => bit (bad z.1)
  have eq := Equiv.sum_comp (Function.Involutive.toPerm _ (twice (r := r) e)) f
  change ∑ z : Seed E r × Fin r, bit (bad (Function.update z.1 e z.2)) =
    ∑ z : Seed E r × Fin r, bit (bad z.1) at eq
  rw [Fintype.sum_prod_type,Fintype.sum_prod_type] at eq
  simp only [sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul,← mul_sum] at eq
  rw [mul_comm,← eq]
  simpa using sum_le_sum (s := univ) (fun x _ => one x)

def average (f : Seed E r → ℝ) := (∑ x, f x)/(Fintype.card (Seed E r) : ℝ)

theorem union (positive : 0 < r) (room : 8*Fintype.card E ≤ r)
    (bad : E → Seed E r → Prop)
    (unique : ∀ e x a b, bad e (Function.update x e a) → bad e (Function.update x e b) → a = b) :
    average (fun x => bit (∃ e, bad e x)) ≤ 1/8 := by
  have cover (x) : bit (∃ e, bad e x) ≤ ∑ e, bit (bad e x) := by
    by_cases h : ∃ e, bad e x
    · rw [bit,if_pos h]
      obtain ⟨e,he⟩ := h
      simpa [bit,he] using single_le_sum (f := fun j => bit (bad j x))
        (fun _ _ => bit_pos _) (mem_univ e)
    rw [bit,if_neg h]
    exact sum_nonneg fun _ _ => bit_pos _
  have all := sum_le_sum (s := univ) (fun e _ => fiber e (bad e) (unique e))
  rw [← sum_mul,sum_comm,sum_const,card_univ,nsmul_eq_mul] at all
  have u := mul_le_mul_of_nonneg_right (sum_le_sum (s := univ) (fun i _ => cover i))
    (Nat.cast_nonneg (α := ℝ) r)
  have a := u.trans all
  haveI : Nonempty (Seed E r) := ⟨fun _ => ⟨0,positive⟩⟩
  unfold average
  rw [div_le_iff₀ (by positivity)]
  apply le_of_mul_le_mul_right _ (show (0:ℝ) < r by exact_mod_cast positive)
  refine a.trans ?_
  have q : 8*(Fintype.card E:ℝ) ≤ r := by exact_mod_cast room
  linarith [mul_le_mul_of_nonneg_right q
    (Nat.cast_nonneg (α := ℝ) (Fintype.card (Seed E r)))]

end
end Route1.Fibers
