import Mathlib.Tactic

namespace Route1.Chain

theorem propagate (Q A t W Z H V U : ℝ) (hq : 1 ≤ Q) (ha : 8*Q^2 ≤ A)
    (ht : 1 ≤ t) (hw : 0 ≤ W) (hz : 0 ≤ Z) (hh : 0 ≤ H)
    (hv : V ≤ 4*Q*t*(W+Z)) (hu : U ≤ A*t*H+W) :
    Q*(V+U) ≤ 4*Q*(A*t)*(W+Z+H) := by
  have ha' : 4*Q+1 ≤ 4*A := by nlinarith
  have htp : 0 ≤ t := by linarith
  have h₁ := mul_le_mul_of_nonneg_right ha' (show 0 ≤ t*(W+Z) by positivity)
  have h₂ : 0 ≤ A*t*H := by
    have : 0 ≤ A := by nlinarith
    positivity
  have h₃ : W ≤ t*(W+Z) := by nlinarith
  rw [show 4*Q*(A*t)*(W+Z+H) = Q*(4*(A*t)*(W+Z+H)) by ring]
  exact mul_le_mul_of_nonneg_left (by linarith) (by linarith)

theorem sample (P Q A V Z : ℝ) (hp : 0 ≤ P) (hq : P ≤ Q)
    (ha : 8*Q^2 ≤ A) (hz : 0 ≤ Z) (hv : V ≤ 4*Q*Z) :
    P*V ≤ A*Z := by
  have h : 4*P*Q ≤ A := by nlinarith
  linarith [mul_le_mul_of_nonneg_left hv hp, mul_le_mul_of_nonneg_right h hz]

theorem fail (L R J G W H : ℝ) (hl : 0 < L) (hr : 0 ≤ R)
    (hw : 0 ≤ W) (hj : 8*(1+2*R)*L ≤ J)
    (hg : W/2 ≤ G) (hc : J*G ≤ L*(W+H)) : 2*R*W ≤ H := by
  have ha : 0 ≤ 8*(1+2*R)*L := by positivity
  have hb := mul_le_mul hj hg (by positivity) (ha.trans hj)
  apply le_of_mul_le_mul_left _ hl
  linarith [show 0 ≤ L*W by positivity, show 0 ≤ L*R*W by positivity]

end Route1.Chain
