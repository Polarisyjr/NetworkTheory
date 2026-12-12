import Mathlib.Tactic

namespace Route1.Absorb

theorem cut_bound (J d z B h : ℝ) (hj : 0 ≤ J)
    (h1 : J*|d| ≤ z) (h2 : z ≤ B*h) :
    |J*d| ≤ B*h := by
  rw [abs_mul, abs_of_nonneg hj]
  exact h1.trans h2

theorem layer (a b x y J : ℝ)
    (hy : 0 ≤ y) (hj : 2*y+2 ≤ J)
    (h : J*|a-b| ≤ a+b) (hd : 0 ≤ a+b)
    (hx : y+4 ≤ x) (ha : 0 ≤ a) :
    a+b ≤ x*a-y*b := by
  have h0 : (y+2)*|a-b| ≤ a+b := by
    nlinarith [mul_le_mul_of_nonneg_right hj (abs_nonneg (a-b))]
  nlinarith [mul_le_mul_of_nonneg_right hx ha,
    mul_le_mul_of_nonneg_left (neg_le_abs (a-b)) (by linarith : 0 ≤ y+2)]

theorem label_floor (a b c w : ℝ) (hw : 0 < w)
    (hab : a ≤ b) (hc : b ≤ w*c) :
    a/w ≤ c := by
  rw [div_le_iff₀ hw, mul_comm c]
  exact hab.trans hc

end Route1.Absorb
