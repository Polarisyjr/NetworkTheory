import Mathlib.Tactic

namespace Route1.Averaging

theorem old_error (e h u d p z : ℝ)
    (he : 8*|e| ≤ u+2*h+d) (hz : 8*|z| ≤ p) :
    8*|e+z| ≤ u+2*h+d+p := by
  linarith [abs_add_le e z]

theorem upper_slack (x h u r : ℝ) (hh : h ≤ u)
    (hx : 8*|x-h| ≤ r+2*h) :
    4*x/5 - u ≤ r/10 := by
  have := le_abs_self (x-h)
  linarith

theorem lower_slack (x h r : ℝ) (hh : 0 ≤ h)
    (hx : 8*|x-h| ≤ r+2*h) :
    -(4*x/5) ≤ r/10 := by
  have := neg_le_abs (x-h)
  linarith

end Route1.Averaging
