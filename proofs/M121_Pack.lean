import Mathlib.Tactic

namespace Route1.Pack

variable {V : Type}

-- The XOR of two cut indicators is constant along a forest path
-- whenever both cuts induce the same subset of forest edges.
theorem project {F : V → V → Prop} (x y : V → Bool)
    (same : ∀ a b, F a b → (x a != x b) = (y a != y b))
    {u v : V} (path : Relation.EqvGen F u v) :
    (x u != x v) = (y u != y v) := by
  have h : (x u != y u) = (x v != y v) := by
    induction path with
    | rel i j e =>
      have s := same i j e
      revert s
      cases x i <;> cases x j <;> cases y i <;> cases y j <;> decide
    | refl => rfl
    | symm _ _ _ ih => exact ih.symm
    | trans _ _ _ _ _ ih jh => exact ih.trans jh
  revert h
  cases x u <;> cases x v <;> cases y u <;> cases y v <;> decide

theorem short_code {q c : ℕ} (hq : 0 < q) (count : Fin q → ℕ)
    (disjoint : ∑ i, count i ≤ c) : ∃ i, count i ≤ c / q := by
  by_contra! all
  have h : ∑ _i : Fin q, (c / q + 1) ≤ c :=
    (Finset.sum_le_sum (fun i _ => Nat.succ_le_of_lt (all i))).trans disjoint
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, smul_eq_mul] at h
  rw [mul_add, mul_one] at h
  have t := Nat.mod_add_div c q
  have u := Nat.mod_lt c hq
  omega

theorem grade_size {q v : ℕ} (load : Fin (2*q) → ℕ) (size : ∀ i, load i ≤ v) :
    ∑ i, load i ≤ 2*q*v := by
  simpa using Finset.sum_le_sum (s := Finset.univ) (fun i _ => size i)

-- A failed test forces a nonempty projection. The cut then has size ≥ q.
theorem price {q c : ℕ} (hq : 0 < q) (paths : q ≤ c) :
    1 ≤ c/q ∧ c < 2 * (c/q) * q := by
  have a : 1 ≤ c/q := (Nat.le_div_iff_mul_le hq).mpr (by simpa)
  have h := Nat.mul_le_mul_left q a
  have t := Nat.mod_add_div c q
  have u := Nat.mod_lt c hq
  rw [mul_assoc, mul_comm (c/q) q]
  omega

end Route1.Pack
