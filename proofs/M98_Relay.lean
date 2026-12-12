import Mathlib.Tactic

namespace Route1.Relay

theorem retiring (I S d c : ℝ) (h : I ≤ S+d) (hc : 0 ≤ c) :
    c*I ≤ c*S+c*d := by
  rw [← mul_add]
  exact mul_le_mul_of_nonneg_left h hc

theorem window (a b θ d old new served : ℝ)
    (h : a ≤ b+d*θ) (hr : new ≤ θ) (ho : 0 ≤ old)
    (he : old+b = served+new) :
    a ≤ served+(d+1)*θ := by linarith

theorem work (n t q h a c : ℝ) (ht : 0 < t) (hn : 0 ≤ n)
    (hx : q*t ≤ n*(a+c)) (hc : c ≤ h*t) :
    q ≤ n*(a/t+h) := by
  rw [← le_div_iff₀ ht] at hx
  calc
    q ≤ n*(a+c)/t := hx
    _ ≤ n*(a+h*t)/t := div_le_div_of_nonneg_right
        (mul_le_mul_of_nonneg_left (by linarith) hn) ht.le
    _ = n*(a/t+h) := by field_simp

theorem trigger (x y X Y k : ℝ) (hk : 0 ≤ k)
    (hx : X ≤ x) (hx' : x ≤ X+k) (hy : Y ≤ y) (hy' : y ≤ Y+k)
    (hchange : 4*k < |Y-X|) (hstep : |y-x| ≤ 2*k) : False := by
  rcases lt_abs.mp hchange with h1|h1 <;> rcases abs_le.mp hstep with ⟨h2,h3⟩ <;> linarith

end Route1.Relay
