import Mathlib.Tactic

namespace Route1.Sweep

theorem boxed_smooth (a b h w : ℝ) (hw : 0 < w) :
    h*(b-a)-(b-a)^2/(2*w^2) ≤ w^2*h^2/2 := by
  have hs := sq_nonneg (b-a-w^2*h)
  rw [sub_le_iff_le_add, ← sub_le_iff_le_add']
  rw [le_div_iff₀ (by positivity : 0 < 2*w^2)]
  nlinarith

theorem sufficient_progress (r s err step : ℝ) (hh : 0 ≤ step)
    (he : err ≤ r/4) (hs : 2*s*step ≤ r) :
    r*step/2 ≤ (r-err)*step - s*step^2/2 := by
  nlinarith [mul_le_mul_of_nonneg_right he hh, mul_le_mul_of_nonneg_right hs hh]

theorem work_charge (r W J l : ℝ) (hl : 0 ≤ l)
    (hw : W ≤ 2*J*r) : l*W ≤ 2*J*(r*l) := by
  nlinarith [mul_le_mul_of_nonneg_right hw hl]

theorem iteration_charge (r W J s l : ℝ) (hs : 0 < s)
    (hw : W ≤ 2*J*r) (hw0 : 0 ≤ W) (hq : s ≤ W^2) (hl : r ≤ 4*s*l)
    (hr : 0 ≤ r) : 1 ≤ 16*J^2*r*l := by
  have ht := pow_le_pow_left₀ hw0 hw 2
  have hp := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right hl hr) (sq_nonneg J)
  apply le_of_mul_le_mul_left _ hs
  nlinarith

end Route1.Sweep
