import Mathlib.Tactic

namespace Route1.Contraction

theorem upper_charge (N pos neg : ℝ) (hp : 0 ≤ neg-pos/2)
    (hn : neg ≤ N/2) : pos ≤ N := by linarith

theorem real_cap (u h price step : ℝ) (hp : 0 ≤ price)
    (hh : 0 ≤ h) (hu : u ≤ 2*h) (hz : price ≤ step) :
    u*price ≤ 2*(h*step) := by
  nlinarith [mul_le_mul_of_nonneg_right hu hp, mul_le_mul_of_nonneg_left hz hh]

theorem one_round_residual (w old current L : ℝ) (hw : old ≤ 2*current)
    (hl : 0 < L) (he : w ≤ old/(32*L)) : w ≤ current/(16*L) := by
  apply he.trans
  rw [div_le_div_iff₀ (by positivity : (0:ℝ) < 32*L) (by positivity : (0:ℝ) < 16*L)]
  nlinarith [mul_le_mul_of_nonneg_right hw hl.le]

theorem shift_progress (err R S step : ℝ) (hs : 0 ≤ step)
    (he : 4*err ≤ R) (hl : 8*S*step ≤ R) :
    step*R/2 ≤ step*(R-err)-2*S*step^2 := by
  nlinarith [mul_le_mul_of_nonneg_right he hs, mul_le_mul_of_nonneg_right hl hs]

end Route1.Contraction
