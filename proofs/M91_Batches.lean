import Mathlib.Tactic

namespace Route1.Batches

theorem boundary (bad x B beta cut cross slack : ℝ)
    (hb : bad ≤ slack-beta*cross) (hs : 0 ≤ bad)
    (hx : slack ≤ B*x) (hc : x ≤ cut) (h : 0 ≤ B) :
    beta*cross ≤ B*cut := by
  linarith [mul_le_mul_of_nonneg_left hc h]

theorem assemble (q d cut edges cross B beta k : ℝ)
    (h : q ≤ beta*edges) (h1 : d ≤ B*cut)
    (hb : 0 ≤ beta) (he : edges ≤ cut + 2*cross)
    (hc : beta*cross ≤ k*B*cut) :
    q+d ≤ (beta+(2*k+1)*B)*cut := by
  nlinarith [mul_le_mul_of_nonneg_left he hb]

theorem budget (J alpha gamma w h v : ℝ)
    (hj : J = 128*alpha*gamma) (ha : 1 ≤ alpha) (hg : 1 ≤ gamma)
    (hw : 0 ≤ w) (hv : 0 ≤ v) (hh : h ≤ 2*v) :
    32*(gamma*(alpha*w+h)+h/16) ≤ J*(w+v) := by
  subst J
  nlinarith [mul_le_mul_of_nonneg_right ha (by positivity : 0 ≤ gamma*v),
    mul_le_mul_of_nonneg_right hg hv, mul_le_mul_of_nonneg_left hh (by linarith : 0 ≤ gamma),
    show 0 ≤ alpha*gamma*w by positivity]

end Route1.Batches
