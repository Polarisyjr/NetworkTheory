import Mathlib.Tactic

namespace Route1.Groups

theorem coupling_budget (d W current common : ℝ)
    (ha : common ≤ (d-1)*W) (hc : current ≤ 2*common) :
    current ≤ 2*(d-1)*W := by linarith

theorem interference (d W beta R X : ℝ)
    (hb : 1 ≤ beta) (hw : 0 ≤ W)
    (hr : |R| ≤ 2*W) (hx : |X| ≤ 2*beta*(d-1)*W) :
    |R-X| ≤ 2*beta*d*W := by
  nlinarith [abs_sub R X,mul_le_mul_of_nonneg_right hb hw]

theorem common_count (k total : ℕ) (h : 0 < k) (hw : total ≤ k) :
    total ≤ k^2 := by nlinarith

end Route1.Groups
