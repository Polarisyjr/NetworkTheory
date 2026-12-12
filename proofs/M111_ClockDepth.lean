import Mathlib.Tactic

namespace Route1.ClockDepth

-- The two previous gates can have unequal caps. A shared upper envelope suffices.
theorem butterfly (d : ℝ) (z : ℕ → ℝ) (hz : z 0 ≤ 0)
    (step : ∀ i, z (i+1) ≤ 1 + z i + d/2) (i : ℕ) :
    z i ≤ i * (1 + d/2) := by
  induction i with
  | zero => simpa using hz
  | succ i ih =>
    push_cast
    linarith [step i]

theorem spread (z : ℕ → ℝ) (step : ∀ i, z (i+1) ≤ 1 + z i / 2) (i : ℕ) :
    (z i - 2) * 2^i ≤ z 0 - 2 := by
  induction i with
  | zero => simp
  | succ i ih =>
    rw [pow_succ]
    linarith [mul_le_mul_of_nonneg_right (step i) (show (0:ℝ) ≤ 2^i by positivity)]

-- Uniform cap for a real edge, after adding its two port contributions.
theorem ports (d : ℝ) (l t : ℕ) (hd : 0 ≤ d) (hl : (l:ℝ) ≤ 2^t)
    (y z : ℕ → ℝ) (hy : y 0 ≤ 0) (ys : ∀ i, y (i+1) ≤ 1 + y i + d/2)
    (hz : z 0 ≤ y l) (zs : ∀ i, z (i+1) ≤ 1 + z i/2) :
    1 + 2*z t ≤ d + 7 := by
  apply le_of_mul_le_mul_right _ (show (0:ℝ) < 2^t by positivity)
  linarith [spread z zs t, butterfly d y hy ys l,
    mul_le_mul_of_nonneg_right hl (show 0 ≤ 1 + d/2 by positivity)]

-- L identity transfers or packs, then at most R independent forest inputs.
theorem chain (L R : ℕ) (d : ℕ → ℝ)
    (step : ∀ i, d (i+1) ≤ d i + 8*L + 2*R + 3) (i : ℕ) :
    d i ≤ d 0 + i * (8*(L:ℝ) + 2*R + 3) := by
  induction i with
  | zero => simp
  | succ i ih =>
    push_cast
    linarith [step i]

end Route1.ClockDepth
