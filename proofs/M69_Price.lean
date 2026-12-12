import Mathlib.Tactic

namespace Route1.Price

theorem inverse_ceiling (y q p bound : ℝ) (hu : 1/y ≤ max (1/bound) (q-p)) :
    1/y ≤ q-p + max 0 (p-q+1/bound) := by
  apply hu.trans
  have h := le_max_right (0:ℝ) (p-q+1/bound)
  have h' := le_max_left (0:ℝ) (p-q+1/bound)
  apply max_le <;> linarith

theorem telescope (r cost : ℕ → ℝ)
    (h : ∀ i, r (i+1) ≤ r i + cost i) (k : ℕ) :
    r k ≤ r 0 + ∑ i ∈ Finset.range k, cost i := by
  induction k with
  | zero => simp
  | succ i ih => rw [Finset.sum_range_succ, ← add_assoc]; exact (h i).trans (by linarith)

theorem price_bound (m a L : ℝ) (hh : 0 ≤ a) (hm : m ≤ a) (hl : 0 ≤ L) :
    (m+a)*(1+3*L) ≤ 8*a*(L+1) := by
  nlinarith [mul_le_mul_of_nonneg_right hm hl]

theorem weak_flow (K A L err : ℝ) 
    (ha : K ≤ 8*(L+1)*A) (he : 40*(L+1)*err ≤ K) :
    K ≤ 16*(L+1)*(7*A/10-err) := by nlinarith

end Route1.Price
