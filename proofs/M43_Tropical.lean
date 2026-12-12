import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace Route1.Tropical

theorem rank_one_preserves_diagonal_and_triangle
    {V : Type*} (D : V → V → ℝ) (u0 v0 : V) (w' : ℝ)
    (hdiag : ∀ x, D x x = 0)
    (htri : ∀ x y z, D x z ≤ D x y + D y z)
    (hnoneg : 0 ≤ D v0 u0 + w') :
    let D' : V → V → ℝ := fun a b => min (D a b) (D a u0 + w' + D v0 b)
    (∀ a, D' a a = 0) ∧
    (∀ a b c, D' a c ≤ D' a b + D' b c) := by
  dsimp only
  constructor
  · intro a
    rw [hdiag a]
    apply min_eq_left
    have h1 : D v0 u0 ≤ D v0 a + D a u0 := htri v0 a u0
    linarith
  · intro a b c
    have h1 : D a c ≤ D a b + D b c := htri a b c
    have h2 : D a u0 ≤ D a b + D b u0 := htri a b u0
    have h3 : D v0 c ≤ D v0 b + D b c := htri v0 b c
    have h4 : D v0 u0 ≤ D v0 b + D b u0 := htri v0 b u0
    rcases le_total (D a b) (D a u0 + w' + D v0 b) with hab | hab <;>
    rcases le_total (D b c) (D b u0 + w' + D v0 c) with hbc | hbc
    · rw [min_eq_left hab, min_eq_left hbc]
      exact le_trans (min_le_left _ _) h1
    · rw [min_eq_left hab, min_eq_right hbc]
      exact le_trans (min_le_right _ _) (by linarith)
    · rw [min_eq_right hab, min_eq_left hbc]
      exact le_trans (min_le_right _ _) (by linarith)
    · rw [min_eq_right hab, min_eq_right hbc]
      exact le_trans (min_le_right _ _) (by linarith)

theorem l1_ipm_dual_arc_opposite_monotonicity
    {alpha c x1 x2 : ℝ} (halpha : 0 < alpha) (hx : x1 < x2) :
    c + (alpha + alpha / 4) * x1 < c + (alpha + alpha / 4) * x2 ∧
    -c + (-alpha + alpha / 4) * x2 < -c + (-alpha + alpha / 4) * x1 := by
  constructor
  · nlinarith
  · nlinarith

end Route1.Tropical
