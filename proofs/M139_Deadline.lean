import Mathlib.Tactic

namespace Route1.Deadline

theorem trial {u t retry late : ℝ}
    (tpos : 0 < t) (budget : 4*u ≤ t)
    (cost : t*late ≤ u) (fail : retry ≤ 1/4) :
    retry+late ≤ 1/2 := by
  have : late ≤ 1/4 := by
    apply le_of_mul_le_mul_left _ tpos
    linarith
  linarith

-- q j is the unconditional mass that reaches attempt j in one budget group.
theorem batch (q : ℕ → ℝ) (start : q 0 ≤ 1)
    (next : ∀ j, 2*q (j+1) ≤ q j) (n : ℕ) :
    2^n*q n ≤ 1 := by
  induction n with
  | zero => simpa
  | succ n ih =>
    rw [pow_succ, mul_assoc]
    exact (mul_le_mul_of_nonneg_left (next n) (by positivity)).trans ih

theorem power {S : ℝ} {b r : ℕ} (hs : S = 2^b)
    (q : ℕ → ℝ) (start : q 0 ≤ 1)
    (next : ∀ j, 2*q (j+1) ≤ q j) :
    S^r*q (b*r) ≤ 1 := by
  rw [hs, ← pow_mul]
  exact batch q start next _

theorem doubling (n : ℕ) :
    ∑ i ∈ Finset.range (n+1), (2:ℝ)^i ≤ 2*2^n := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    rw [Finset.sum_range_succ, pow_succ]
    linarith

theorem tail {S q a v : ℝ} (hs : 1 ≤ S) (pos : 0 ≤ q)
    (prob : S^16*q ≤ 1) (bill : v ≤ a + S^6*q) :
    v ≤ a+1 := by
  have h : S^6 ≤ S^16 := pow_le_pow_right₀ hs (by decide)
  linarith [mul_le_mul_of_nonneg_right h pos]

end Route1.Deadline
