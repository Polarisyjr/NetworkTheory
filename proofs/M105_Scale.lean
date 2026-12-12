import Mathlib.Tactic

namespace Route1.Scale

theorem residual (B P C : ℝ) (r : ℕ) (hp : 0 < P) (hc : 1 ≤ C)
    (hb : 4*P*C^r ≤ B) : (4*P/B)^r * (C^r)^r ≤ 1 := by
  have hz : 0 < C := by linarith
  have h : 0 < B := lt_of_lt_of_le (by positivity) hb
  rw [← mul_pow]
  apply pow_le_one₀ (by positivity)
  rwa [div_mul_eq_mul_div, div_le_iff₀ h, one_mul]

theorem edit (n j scale m w Q c t : ℕ)
    (hn : n ≤ 2*scale*j) (hm : scale*w ≤ m)
    (he : j*t ≤ Q*w*c) : n*t ≤ 2*Q*(m*c) := by
  calc
    n*t ≤ (2*scale*j)*t := Nat.mul_le_mul_right _ hn
    _ = 2*scale*(j*t) := by ring
    _ ≤ 2*scale*(Q*w*c) := Nat.mul_le_mul_left _ he
    _ = 2*Q*((scale*w)*c) := by ring
    _ ≤ 2*Q*(m*c) := Nat.mul_le_mul_left _ (Nat.mul_le_mul_right _ hm)

theorem exponent (C r : ℕ) : ((C^r)^r)^r = C^(r^3) := by
  rw [← pow_mul, ← pow_mul]
  ring_nf

end Route1.Scale
