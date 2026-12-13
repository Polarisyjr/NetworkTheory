import Mathlib.Tactic

namespace Route1.Stars

theorem adjacent_charge (a b w : ℝ) (hw : 0 ≤ w) :
    w*(a-b)^2 ≤ 2*w*a^2 + 2*w*b^2 := by
  nlinarith [mul_nonneg hw (sq_nonneg (a+b))]

theorem relaxed_step (r d l : ℝ) (hl : 0 ≤ l) (hr : 2*d*l ≤ 3*r) :
    d*l^2 ≤ 3*(2*r*l-d*l^2) := by
  nlinarith [mul_le_mul_of_nonneg_right hr hl]

theorem box_decrease (x v y w a : ℝ) (hw : 0 < w)
    (hproj : (v-y)^2 ≤ (x+w*a-y)^2) :
    (x-y)^2/w-(v-y)^2/w ≥ 2*a*(y-x)-w*a^2 := by
  rw [← sub_div, ge_iff_le, le_div_iff₀ hw]
  nlinarith

theorem blocked_gate (C H h entry exit zin zout flow : ℕ)
    (hC : C ≤ H) (hh : 2*H ≤ h)
    (hzin : zin ≤ H) (hfirst : C ≤ zout ∨ exit ≥ 2*H)
    (hin : entry+zin = flow) (hout : exit+zout = flow)
    (hblock : entry ≥ H ∨ exit ≥ H ∨ flow ≥ h) : C ≤ entry := by
  omega

end Route1.Stars
