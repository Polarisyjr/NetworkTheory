import Mathlib.Tactic

namespace Route1.Balls

theorem survive (s p copies q t : ℕ)
    (h : q*(s*copies) ≤ p) (hc : p ≤ copies*t) (hp : 0 < copies) :
    q*s ≤ t := by
  apply Nat.le_of_mul_le_mul_left _ hp
  calc
    copies*(q*s) = q*(s*copies) := by ring
    _ ≤ copies*t := h.trans hc

theorem diameter (M R q x y D : ℝ) (hr : 0 ≤ R) (hq : 0 ≤ q)
    (hx : 0 ≤ x) (hm : 2*R+1 ≤ M) (hd : D ≤ 2*q*x-y) :
    (2*R+1)*D + 2*R*y ≤ 2*q*(x*M)-y := by
  have h := mul_le_mul_of_nonneg_left hd (show 0 ≤ 2*R+1 by linarith)
  linarith [mul_le_mul_of_nonneg_right hm (show 0 ≤ 2*q*x by positivity)]

theorem excess (W p j T P s : ℝ) (hw : 0 < W)
    (h : s*T*W ≤ p*P*W) (ht : p*P ≤ j*T) (hp : 0 < T) :
    s ≤ j := by
  exact le_of_mul_le_mul_right ((le_of_mul_le_mul_right h hw).trans ht) hp

theorem round_cost (W p T P Z : ℝ) (ht : 0 < T) (h : p*T ≤ W)
    (hz : Z ≤ P*W) : W + Z/T + p ≤ W*(1+(P+1)/T) := by
  field_simp
  apply (div_le_div_iff_of_pos_right ht).mpr
  linarith

end Route1.Balls
