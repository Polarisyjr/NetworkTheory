import Mathlib.Tactic

namespace Route1.Peel

theorem permanent (z g q c : ℝ) (h : z+g ≤ c) (hq : |q| ≤ g) :
    z-q ≤ c := by linarith [neg_le_abs q]

theorem saturate (z q c : ℝ) (h : q ≤ c) :
    z-c ≤ z-q := by linarith

theorem lost_orientation (g u : ℝ) (hu : 0 ≤ u) :
    g*|u| = g*u := by rw [abs_of_nonneg hu]

end Route1.Peel
