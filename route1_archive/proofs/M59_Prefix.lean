import Mathlib.Tactic

namespace Route1.Prefix

theorem delayed_bound (seen : ℕ → ℕ) (R : ℕ) (hzero : seen 0 = 0)
    (hstep : ∀ i, seen (i+1) ≤ seen i + (R+1)) (i : ℕ) :
    seen i ≤ i*(R+1) := by
  induction i with
  | zero => simp [hzero]
  | succ i ih => rw [Nat.succ_mul]; exact (hstep i).trans (Nat.add_le_add_right ih _)

theorem flat_suffix (d a : ℕ) (hd : d ≤ a) (ha : 0 < a) (L : ℕ) :
    min d a = d ∧ L*a/(a+0) = L := by
  simp [min_eq_left hd, Nat.mul_div_cancel _ ha]

end Route1.Prefix
