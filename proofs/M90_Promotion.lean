import Mathlib.Tactic

namespace Route1.Promotion

theorem terminal_margin (z B beta h : ℝ) (hz : z ≤ B) (hh : 0 ≤ h) :
    (z-(B+beta))*h ≤ -beta*h := by
  nlinarith [mul_le_mul_of_nonneg_right hz hh]

theorem remainder (d q J beta h a : ℝ)
    (hj : 0 < J) (hq : J*|q| ≤ beta*h)
    (h : J*|d| ≤ a-beta*h) :
    J*|d-q| ≤ a := by
  nlinarith [mul_le_mul_of_nonneg_left (abs_sub d q) hj.le]

theorem final_bound (alpha J w h v B beta : ℝ)
    (ha : 1 ≤ alpha) (hb : 1 ≤ B) (hp : 1 ≤ beta)
    (hw : 0 ≤ w) (hv : 0 ≤ v) (hh : h ≤ 2*v)
    (hj : J = 128*alpha*(B+beta)) :
    32*(B*alpha*w+(B+beta)*h+h/16) ≤ J*(w+v) := by
  have h1 := mul_le_mul_of_nonneg_right ha (by linarith : 0 ≤ B+beta)
  have h2 := mul_le_mul_of_nonneg_right h1 hv
  have h3 := mul_le_mul_of_nonneg_left hh (by linarith : 0 ≤ B+beta)
  have h4 := mul_le_mul_of_nonneg_right hp hv
  have h5 : 0 ≤ B*alpha*w := by positivity
  have h6 : 0 ≤ beta*alpha*w := by positivity
  subst J
  nlinarith [mul_le_mul_of_nonneg_right hb hv]

end Route1.Promotion
