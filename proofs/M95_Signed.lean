import Mathlib.Tactic

namespace Route1.Signed

theorem common_sign (a b : ℤ) (ha : a = 1 ∨ a = -1)
    (hb : b = 1 ∨ b = -1) (hh : 0 ≤ a*b) :
    a = b := by
  rcases ha with h|h <;> rcases hb with k|k <;> subst a <;> subst b <;> norm_num at *

theorem join (I : Finset ℕ) (p q : ℕ → ℝ) (z b : ℝ)
    (hp : z - ∑ i ∈ I, p i ≤ b) (h : ∀ i ∈ I, p i ≤ q i) :
    z - ∑ i ∈ I, q i ≤ b := by
  linarith [Finset.sum_le_sum h]

end Route1.Signed
