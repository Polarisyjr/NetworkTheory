import Mathlib.Tactic

namespace Route1.Kernel

theorem lift_demand (old chord d : ℝ) (h : |d-chord| ≤ old) :
    |d| ≤ old + |chord| := by
  calc
    |d| = |(d-chord)+chord| := by ring_nf
    _ ≤ |d-chord|+|chord| := abs_add_le _ _
    _ ≤ old+|chord| := by linarith

theorem crossing_bound (tree chord light : ℝ)
    (hl : light ≤ 2*tree) (hc : 0 ≤ chord) :
    light + chord ≤ 2*(tree+chord) := by linarith

theorem remove_cache (w h z : ℝ)
    (hw : 0 ≤ w) (hh : 0 ≤ h) (hz : z ≤ 2*h) :
    w + z + z/16 ≤ 4*(w+h) := by linarith

theorem correction_budget (old new h z j a b : ℝ)
    (hw : 0 ≤ old) (hh : 0 ≤ new) (ha : 1 ≤ a) (hb : 1 ≤ b)
    (hj : j = 128*a*b) (hp : h ≤ 2*new)
    (hz : j*z ≤ a*b*old + b*h + h/16) :
    32*z ≤ old+new := by
  have hab : 1 ≤ a*b := by nlinarith
  have hb' : b ≤ a*b := by nlinarith
  have h1 := mul_le_mul_of_nonneg_left hp (by linarith : 0 ≤ b)
  have h2 := mul_le_mul_of_nonneg_right hb' hh
  have h3 := mul_le_mul_of_nonneg_right hab hh
  have h4 := mul_le_mul_of_nonneg_right hab hw
  by_contra! hc
  have h5 := mul_lt_mul_of_pos_left hc (by linarith : 0 < a*b)
  subst j
  nlinarith

end Route1.Kernel
