import Mathlib.Tactic

namespace Route1.Stamped

theorem clipping (a k : ℝ) (hk : 0 ≤ k) :
    |max (-k) (min a k) - a| = max 0 (|a|-k) := by
  rcases le_total a (-k) with h|h
  · rw [min_eq_left (by linarith : a ≤ k), max_eq_left h,
      abs_of_nonneg (by linarith : 0 ≤ -k-a), abs_of_nonpos (by linarith : a ≤ 0),
      max_eq_right (by linarith : 0 ≤ -a-k)]
    ring
  rcases le_total a k with g|g
  · have hh : |a| ≤ k := abs_le.mpr ⟨h,g⟩
    rw [min_eq_left g, max_eq_right h, sub_self, abs_zero, max_eq_left (by linarith : |a|-k ≤ 0)]
  · rw [min_eq_right g, max_eq_right (by linarith : -k ≤ k),
      abs_of_nonpos (by linarith : k-a ≤ 0), abs_of_nonneg (by linarith : 0 ≤ a),
      max_eq_right (by linarith : 0 ≤ a-k)]
    ring

theorem loss (a q x g k : ℝ) (hk : 0 ≤ k) (hq : |q| ≤ g) (ha : a = q-x) :
    |max (-k) (min a k) - a| ≤ max 0 (g+|x|-k) := by
  rw [clipping a k hk, ha]
  apply max_le_max le_rfl
  linarith [abs_sub q x]

theorem reuse (r s b : ℝ) (hr : |r| ≤ b) (hs : |s| ≤ b) :
    |r-s| ≤ 2*b := by linarith [abs_sub r s]

theorem final_budget (J alpha w h v : ℝ)
    (ha : 1 ≤ alpha) (hw : 0 ≤ w) (hv : 0 ≤ v)
    (hj : 128*alpha ≤ J) (hh : 15*h ≤ 16*v) :
    32*(4*alpha*w+2*h+h/16) ≤ J*(w+v) := by
  nlinarith [mul_le_mul_of_nonneg_right hj (add_nonneg hw hv),
    mul_le_mul_of_nonneg_right ha hv]

end Route1.Stamped
