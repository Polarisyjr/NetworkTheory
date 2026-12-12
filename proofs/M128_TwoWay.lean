import Mathlib.Tactic

namespace Route1.TwoWay

-- b is the source per lost port, c the (larger) signed edge capacity.
theorem residual {b c φ d w a : ℝ}
    (pos : 0 ≤ b) (mass : 0 ≤ d)
    (base : φ*d ≤ w+a) (send : b*a ≤ 2*d+c*w) (scale : 4 ≤ b*φ) :
    2*d ≤ (b+c)*w := by
  linarith [mul_le_mul_of_nonneg_left base pos, mul_le_mul_of_nonneg_right scale mass]

-- A trim at height t can leak only through its height-t band.
theorem trim {b c d w a q f l : ℝ}
    (mass : d ≤ q) (state : q = b*a-f) (flow : c*w-2*c*l ≤ f)
    (band : 8*c*l ≤ d) :
    3*d + 4*c*w ≤ 4*b*a := by linarith

-- A boundary port can be lost by the opposite side only once more.
theorem lifetime {b c P W A D : ℝ}
    (pos : 0 ≤ b) (ports : A ≤ 2*D+W) (cuts : 3*P + 4*c*W ≤ 4*b*A) :
    3*P + 4*(c-b)*W ≤ 8*b*D := by
  linarith [mul_le_mul_of_nonneg_left ports pos]

theorem rare {b c P W D L : ℝ} (p : 0 ≤ P) (w : 0 ≤ W)
    (pos : 0 < b) (scale : (1+2*L)*b ≤ c)
    (bill : 3*P + 4*(c-b)*W ≤ 8*b*D) :
    L*W ≤ D := by
  apply le_of_mul_le_mul_left _ pos
  linarith [mul_le_mul_of_nonneg_right scale w]

def hot (q d : ℤ) := max 0 (2*q-3*d)

def credit (up : Bool) (q d : ℤ) := if up then hot q d else max 0 (2*q-2*d)

theorem push (x y a b : ℤ) (u v : Bool) (ha : 0 ≤ a) (src : 2*a < x) :
    credit u (x-1) a + credit v (y+1) b ≤ credit u x a + credit v y b := by
  cases u <;> cases v <;> simp [credit, hot] <;> omega

theorem pull (x y a b : ℤ) (u v : Bool) (hb : 0 ≤ b) (dst : y < b) :
    credit u (x-1) a + credit v (y+1) b ≤ credit u x a + credit v y b := by
  cases u <;> cases v <;> simp [credit, hot] <;> omega

theorem rise (x d : ℤ) (hd : 0 ≤ d) (src : 2*d < x) :
    credit true x d + d = credit false x d := by
  simp [credit, hot]
  omega

theorem fall (x d : ℤ) (hd : 0 ≤ d) (dst : x < d) :
    credit false x d = credit true x d := by
  simp [credit, hot]
  omega

theorem adjust (x d t : ℤ) (u : Bool) :
    credit u (x+t) d ≤ credit u x d + 2*|t| := by
  have := le_abs_self t
  have := abs_nonneg t
  cases u <;> simp [credit, hot] <;> omega

theorem shift (x y a b c i j : ℤ) (h : i = j+1) :
    i*(x-1+c*a) + j*(y+1+c*b) + 1 = i*(x+c*a) + j*(y+c*b) := by
  rw [h]
  ring

end Route1.TwoWay
