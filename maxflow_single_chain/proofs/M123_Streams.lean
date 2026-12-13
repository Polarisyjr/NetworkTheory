import Mathlib.Tactic

namespace Route1.Streams

-- The ratio k is not multiplied into the table recurrence.
theorem tables (u : ℕ → ℕ) (P Y : ℕ)
    (start : u 0 ≤ Y) (step : ∀ i, u (i+1) ≤ P*(u i+Y)) (d : ℕ) :
    u d + Y ≤ (P+1)^d * (2*Y) := by
  induction d with
  | zero => simp; omega
  | succ d ih =>
    rw [pow_succ', mul_assoc]
    exact le_trans (by rw [add_mul, one_mul]; have := step d; omega :
      u (d+1)+Y ≤ (P+1)*(u d+Y)) (Nat.mul_le_mul_left _ ih)

-- Terminal graph pays an additional factor 2, absorbed by the same bound.
theorem terminal (U V W Z A Q : ℝ)
    (hu : 0 ≤ U) (adv : V + U ≤ 4*Q*A*Z)
    (tail : W ≤ 2*V) : W + U ≤ 8*Q*A*Z := by linarith

theorem far (J W L Z H t G : ℝ) (hw : 0 ≤ W) (hl : 0 < L)
    (hj : 2*(1+t)*L ≤ J) (pos : 0 ≤ J)
    (gap : W/2 ≤ G) (test : J*G ≤ L*Z) (budget : Z = W+H) :
    t*W ≤ H := by
  apply le_of_mul_le_mul_left _ hl
  rw [budget] at test
  linarith [mul_le_mul_of_nonneg_left gap pos, mul_le_mul_of_nonneg_right hj hw]

-- One installation is allowed to scan the full incoming table, then charge
-- every later incidence change to its own lifetime.
theorem local_bill (n a b m u p : ℕ) (initial : m ≤ n) (copies : a ≤ p*(m+u))
    (sparse : b ≤ p*a) : b ≤ p*p*(n+u) := by
  rw [mul_assoc]
  exact sparse.trans (Nat.mul_le_mul_left _ (copies.trans
    (Nat.mul_le_mul_left _ (Nat.add_le_add_right initial _))))

end Route1.Streams
