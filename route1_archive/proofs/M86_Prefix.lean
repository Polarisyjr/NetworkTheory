import Mathlib.Tactic

namespace Route1.Prefix

theorem prefix_size (k l : ℕ) (budget : ℝ) (old now : ℕ → ℝ)
    (ok : old k ≤ budget)
    (minimal : ∀ t, old t ≤ budget → k ≤ t)
    (nk : now l ≤ budget)
    (nmin : ∀ t, now t ≤ budget → l ≤ t)
    (up : ∀ t, old t ≤ now t)
    (drop : now (k+1) ≤ old k) :
    k ≤ l ∧ l ≤ k+1 :=
  ⟨minimal l ((up l).trans nk), nmin _ (drop.trans ok)⟩

theorem path_charge (s : Finset ℕ) (a : ℕ → ℝ) (h : ℝ) (hh : 0 ≤ h) :
    |∑ i ∈ s, a i| * h ≤ ∑ i ∈ s, |a i| * h := by
  rw [← Finset.sum_mul]
  exact mul_le_mul_of_nonneg_right (Finset.abs_sum_le_sum_abs _ _) hh

end Route1.Prefix
