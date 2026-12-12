import Mathlib.Tactic

namespace Route1.Local

theorem slope (a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) :
    4*a^2 + b^2 ≤ 4*(a+b)^2 := by nlinarith [mul_nonneg ha hb]

theorem gain (step W J S r : ℝ) (he : 0 < step) (hj : 0 < J)
    (hw : W ≤ J*r) (hs : 4*S*step ≤ r) (hr : 0 ≤ r) :
    step*r/2 ≤ step*(r-W/(8*J))-step^2*S := by
  have ht : W/(8*J) ≤ r/8 := by
    rw [div_le_iff₀ (by positivity : 0 < 8*J)]
    linarith
  nlinarith [mul_le_mul_of_nonneg_left ht he.le, mul_le_mul_of_nonneg_left hs he.le,
    mul_nonneg he.le hr]

theorem aggregate (N u E F : ℝ) (he : E ≤ u + 2*F)
    (h1 : E ≤ N*u) (h2 : F ≤ N*u) :
    (E+F)/2 ≤ N*u ∧ (E+F)/2 ≤ (u+3*F)/2 := by
  constructor <;> linarith

theorem repair (F u W Z : ℝ) (hf : 0 ≤ F) (hw : 2*W ≤ u+3*F)
    (hz : |Z| ≤ W/8) :
    -u/20 ≤ 4*(F+Z)/5 ∧ 4*(F+Z)/5 ≤ F+u/20 := by
  rcases abs_le.mp hz with ⟨h1,h2⟩
  constructor <;> linarith

end Route1.Local
