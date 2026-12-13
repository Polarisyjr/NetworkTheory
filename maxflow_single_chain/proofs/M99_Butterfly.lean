import Mathlib.Tactic

namespace Route1.Butterfly

theorem pair (x y a b p q : ℝ) (hp : |x-a| ≤ p) (hq : |y-b| ≤ q) :
    |x-(a+b)/2| ≤ (|x-y|+p+q)/2 := by
  have h := abs_le.mp hp
  have h' := abs_le.mp hq
  have h'' := abs_le.mp (le_refl |x-y|)
  apply abs_le.mpr
  constructor <;> linarith

theorem endpoints (x y z p q : ℝ) (hp : |x-z| ≤ p) (hq : |y-z| ≤ q) :
    |x-y| ≤ p+q := by
  rcases abs_le.mp hp with ⟨a,b⟩
  rcases abs_le.mp hq with ⟨c,d⟩
  exact abs_le.mpr ⟨by linarith,by linarith⟩

theorem one_layer (a b c : ℝ) :
    (a+b+c)/2 + (a+b+c)/2 = a+b+c := by ring

theorem cut (x w h l φ : ℝ) (hl : 0 ≤ l) (hf : 0 < φ)
    (hh : h ≤ 4*l*x) (hw : φ*x ≤ 6*w) : h ≤ (24*l/φ)*w := by
  rw [div_mul_eq_mul_div, le_div_iff₀ hf]
  nlinarith [mul_le_mul_of_nonneg_right hh hf.le,
    mul_le_mul_of_nonneg_left hw hl]

theorem residual (X w lost φ b : ℝ) (hb : 0 < b) (hφ : 4 ≤ b*φ)
    (hx : 0 ≤ X) (hcut : φ*X ≤ w+lost) (hq : b*lost ≤ X+b*w) :
    3*φ*X ≤ 8*w := by
  apply le_of_mul_le_mul_left _ hb
  nlinarith [mul_le_mul_of_nonneg_left hcut hb.le,
    mul_le_mul_of_nonneg_right hφ hx]

theorem prune (m p b t v a : ℝ) (h : 4*m+3*p ≤ 8*b*t)
    (ha : 4*a ≤ v) : 4*(m-v+a)+3*(p+v) ≤ 8*b*t := by linarith

theorem jump (b f : ℝ) (h : f ≤ b) (hj : ¬f < b) : b-f = 0 := by linarith

end Route1.Butterfly
