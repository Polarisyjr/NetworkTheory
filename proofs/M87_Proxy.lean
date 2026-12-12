import Mathlib.Tactic

namespace Route1.Proxy

theorem remaining_row (J W load z : ℝ) (hl : load ≤ 2*W)
    (hz : J*|z| ≤ load) : J*|z| ≤ 2*W := hz.trans hl

theorem correction (alpha J w v h : ℝ)
    (ha : 1 ≤ alpha) (hw : 0 ≤ w) (hv : 0 ≤ v)
    (hj : 128*alpha ≤ J) (hc : h ≤ 2*v) :
    (2*alpha*w+h+h/16)/J ≤ (w+v)/32 := by
  rw [div_le_iff₀ (by linarith : 0 < J)]
  nlinarith [mul_le_mul_of_nonneg_right hj (add_nonneg hw hv),
    mul_le_mul_of_nonneg_right ha hv, mul_nonneg (by linarith : 0 ≤ alpha) hw]

theorem pending_copies (J d m L : ℝ) (hj : 0 < J) (hd : 0 < d)
    (hl : 0 < L) (h : m ≤ d*L*(1/(128*J*L*d))) :
    m ≤ 1/(128*J) := by
  apply h.trans
  apply le_of_eq
  field_simp
  ring

end Route1.Proxy
