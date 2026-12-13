import Mathlib.Tactic

namespace Route1.Static

theorem aggregate_width (a b c d : ℝ) (hprev : a ≤ b + 2*c)
    : a + 2*d ≤ b + 2*(c+d) := by linarith

theorem relative_to_old (err old fresh J : ℝ) (he : J*|err| ≤ fresh)
    (h : fresh ≤ 2*old) : J*|err|/2 ≤ old := by linarith

theorem correction (h z w : ℝ) (hh : 0 ≤ h) (hz : 8*|z| ≤ w)
    (hw : w ≤ 2*h) : 0 ≤ h+z ∧ 4*(h+z) ≤ 5*h := by
  constructor
  · linarith [neg_le_abs z]
  · linarith [le_abs_self z]

end Route1.Static
