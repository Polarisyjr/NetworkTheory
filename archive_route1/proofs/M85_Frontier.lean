import Mathlib.Tactic

namespace Route1.Frontier

theorem join_score (J r s w v : ℝ) :
    J*(r+s)-(w+v) = (J*r-w)+(J*s-v) := by ring

theorem complement_bound (J r w : ℝ) (hj : 0 ≤ J)
    (h : J*r-w ≤ 0) (g : J*(-r)-w ≤ 0) :
    J*|r| ≤ w := by
  rw [← abs_of_nonneg hj, ← abs_mul, abs_le]
  constructor <;> linarith

theorem terminal_repair (z h : ℝ) (hw : 0 ≤ h) (hz : 16*|z| ≤ h) :
    0 ≤ 4*(h+z)/5 ∧ 4*(h+z)/5 ≤ h := by
  constructor <;> linarith [le_abs_self z, neg_le_abs z]

end Route1.Frontier
