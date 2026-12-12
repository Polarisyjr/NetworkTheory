import Mathlib.Tactic

namespace Route1.Quotient

theorem cold_residual (res chord H W beta J : ℝ)
    (hb : 1 ≤ beta) (hj : 0 < J) (hw : 0 ≤ W)
    (hc : H ≤ 2*W) (hr : J*|res| ≤ H)
    (hq : J*|chord| ≤ beta*H) :
    J*|res-chord| ≤ 4*beta*W := by
  have h1 := mul_le_mul_of_nonneg_left (abs_sub res chord) hj.le
  nlinarith [mul_le_mul_of_nonneg_left hc (by linarith : 0 ≤ beta),
    mul_le_mul_of_nonneg_right hb hw]

theorem checked_width (w h v alpha beta J z : ℝ)
    (ha : 1 ≤ alpha) (hb : 1 ≤ beta) (hv : 0 ≤ v)
    (hj : J = 128*alpha*beta) (hh : h ≤ 2*v)
    (hz : J*z ≤ 4*alpha*beta*w + beta*h + h/16) :
    32*z ≤ w+v := by
  have he : 0 < alpha*beta := by nlinarith
  have hm : beta ≤ alpha*beta := by nlinarith
  have h1 := mul_le_mul_of_nonneg_right hm hv
  have h2 := mul_le_mul_of_nonneg_left hh (by linarith : 0 ≤ beta)
  have h3 := mul_le_mul_of_nonneg_right hb hv
  apply le_of_mul_le_mul_left _ he
  subst J
  nlinarith

end Route1.Quotient
