import Mathlib.Tactic

namespace Route1.Boxes

theorem lift_difference (a b c d : ℝ)
    (hab : a-b = c-d) (hc : c=0 ∨ c=1) (hd : d=0 ∨ d=1) :
    |a-b| = (c-d)^2 := by
  rw [hab]
  rcases hc with h|h <;> rcases hd with i|i <;> rw [h,i] <;> norm_num

theorem active_width (r W J step : ℝ)
    (hr : W < J*|r|) (hs : 0 < step) :
    step*W < J*(step*|r|) := by
  nlinarith [mul_lt_mul_of_pos_left hr hs]

theorem count_runs (k n : ℕ) (h : n ≤ 2*k+1) :
    n^2 ≤ 4*(k+1)^2 := by
  nlinarith

end Route1.Boxes
