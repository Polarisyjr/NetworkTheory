import Mathlib.Tactic

namespace Route1.Ordered

theorem quotient (x y z a b : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hxy : x ≤ a*y) (hyx : y ≤ a*x) (hyz : y ≤ b*z) (hzy : z ≤ b*y) :
    x ≤ a*b*z ∧ z ≤ a*b*x := by
  constructor
  · calc
      x ≤ a*y := hxy
      _ ≤ a*(b*z) := mul_le_mul_of_nonneg_left hyz ha
      _ = a*b*z := by ring
  · calc
      z ≤ b*y := hzy
      _ ≤ b*(a*x) := mul_le_mul_of_nonneg_left hyx hb
      _ = a*b*x := by ring

theorem stay_smaller (n k : ℕ) (s : ℕ → ℕ)
    (hs : s 0 ≤ n) (hh : ∀ i, 2*s (i+1) ≤ s i) :
    2^k*s k ≤ n := by
  induction k with
  | zero => simpa using hs
  | succ k ih =>
    rw [pow_succ, mul_assoc]
    exact le_trans (Nat.mul_le_mul_left _ (hh k)) ih

theorem charge (a c : ℕ) (u : ℕ → ℕ) (h : ∀ i, u (i+1) ≤ a * (u i + c))
    (i : ℕ) : u i + c ≤ (a+1)^i * (u 0+c) := by
  induction i with
  | zero => simp
  | succ i ih =>
    calc
      u (i+1) + c ≤ a*(u i+c) + c := Nat.add_le_add_right (h i) c
      _ ≤ (a+1)*(u i+c) := by nlinarith
      _ ≤ (a+1)*((a+1)^i*(u 0+c)) := Nat.mul_le_mul_left _ ih
      _ = (a+1)^(i+1)*(u 0+c) := by rw [pow_succ]; ring

theorem count (Q : ℝ) (hQ : 0 ≤ Q) (hQ' : Q ≤ 1/2)
    (a : ℝ) (ha : 0 ≤ a) (v : ℕ → ℝ)
    (hv : ∀ i, v (i+1) ≤ Q*v i + a) (i : ℕ) :
    v i ≤ Q^i*v 0 + 2*a := by
  induction i with
  | zero => simp; linarith
  | succ i ih =>
    rw [pow_succ]
    nlinarith [hv i, mul_le_mul_of_nonneg_left ih hQ,
      mul_le_mul_of_nonneg_right hQ' ha]

end Route1.Ordered
