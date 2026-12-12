import Mathlib.Tactic

namespace Route1.Refresh

-- A deletion at d must record a refresh of an endpoint at d.
theorem alive {i j d : ℕ} (later : max i j < d) (recorded : d ≤ i ∨ d ≤ j) :
    False := by omega

-- Refreshing the first failed row at time a separates even adjacent witnesses.
theorem distinct {i j a u v : ℕ} (before : max i j < a)
    (after : a ≤ u ∨ a ≤ v) : max i j ≠ max u v := by omega

-- Summing degrees counts an internal edge twice and a boundary edge once.
theorem incidence (a b : Bool) (w : ℝ) :
    (if a then w else 0) + (if b then w else 0) -
      2 * (if a && b then w else 0) = (if a != b then w else 0) := by
  cases a <;> cases b <;> simp
  ring

theorem cut_error {V : Type} (X : Finset V) (d : V → ℝ) (err δ Δ : ℝ)
    (degrees : ∀ v ∈ X, |d v| ≤ δ * Δ)
    (inside : |err| ≤ X.card * (δ * Δ)) :
    |(∑ v ∈ X, d v) - 2 * err| ≤ 3 * X.card * (δ * Δ) := by
  have h := (Finset.abs_sum_le_sum_abs d X).trans (Finset.sum_le_sum degrees)
  rw [Finset.sum_const, nsmul_eq_mul] at h
  refine (abs_sub _ _).trans ?_
  rw [abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)]
  linarith

theorem expand {δ Δ ε φ k c a : ℝ} (scale : δ ≤ ε * φ / 4)
    (ep : 0 ≤ ε) (mass : 0 ≤ k * Δ) (boundary : 3 * φ * Δ * k / 4 ≤ c)
    (err : |a - c| ≤ 3 * k * (δ * Δ)) :
    (1 - ε) * c ≤ a ∧ a ≤ (1 + ε) * c := by
  have h := mul_le_mul_of_nonneg_right scale mass
  have g := mul_le_mul_of_nonneg_left boundary ep
  obtain ⟨l,r⟩ := abs_le.mp err
  constructor <;> linarith

end Route1.Refresh
