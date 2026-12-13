import Mathlib.Tactic

namespace Route1.Reciprocal

theorem level_budget (mass cost gain upslope loss : ℝ)
    (hobj : 0 ≤ gain - cost + loss)
    (hflow : 2*gain = upslope - mass) (hcap : upslope ≤ cost)
    (hc : 0 ≤ cost) (hm : 0 ≤ mass) :
    cost ≤ 2*loss ∧ mass ≤ 2*loss ∧ -loss ≤ gain := by
  constructor
  · linarith
  constructor <;> linarith

theorem spread (R m K : ℝ) (hr : 0 < R)
    (hs : R^2 ≤ 200*m^2*K*R) : R ≤ 200*m^2*K := by
  apply le_of_mul_le_mul_right _ hr
  nlinarith

theorem stable (f g w : ℝ) (hw' : 0 < w) (hg : 0 ≤ g)
    (hw : w ≤ f) (hq : 64*f ≤ 65*w)
    (h : 64*w*|g-f| ≤ g*f) :
    16*|g-w| ≤ w := by
  have h1 : 64*w*(g-f) ≤ g*f :=
    le_trans (mul_le_mul_of_nonneg_left (le_abs_self _) (by linarith)) h
  have h2 : 64*w*(f-g) ≤ g*f := by
    rw [← neg_sub g f]
    exact le_trans (mul_le_mul_of_nonneg_left (neg_le_abs _) (by linarith)) h
  rw [← abs_of_pos (by norm_num : (0:ℝ)<16), ← abs_mul, abs_le]
  constructor
  · apply le_of_mul_le_mul_left _ hw'
    nlinarith [mul_le_mul_of_nonneg_left hq hg, mul_le_mul_of_nonneg_left hw hw'.le]
  · apply le_of_mul_le_mul_left _ hw'
    nlinarith [mul_le_mul_of_nonneg_left hq hg, mul_le_mul_of_nonneg_left hq hw'.le]

theorem advance (r e l S : ℝ) (hl : 0 ≤ l) (hr : 0 ≤ r)
    (herr : 8*e ≤ r) (hstep : 3*S*l ≤ r) :
    r*l/2 ≤ (r-e)*l - S*l^2 := by
  nlinarith [mul_nonneg hr hl, mul_le_mul_of_nonneg_right herr hl,mul_le_mul_of_nonneg_right hstep hl]

end Route1.Reciprocal
