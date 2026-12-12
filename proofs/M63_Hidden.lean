import Mathlib.Tactic

namespace Route1.Hidden

theorem signed_repair (K p : ℝ) (hk : 0 < K) (hp : 0 ≤ p) (hs : 7*p ≤ K) :
    8*|(K+7*p)/8| ≤ 2*K ∧ 8*|K-p| ≤ 17*K := by
  rw [abs_of_nonneg (show 0 ≤ (K+7*p)/8 by linarith),
      abs_of_nonneg (show 0 ≤ K-p by linarith)]
  constructor <;> linarith

theorem lost_cut (K p H B : ℝ) (hk : 0 < K) (hh : 0 < H)
    (hp : p*(H+8) = 16*K) (hb : 16*B+10 < H) : (B+9/8)*p < K := by
  apply lt_of_mul_lt_mul_right _ (show 0 ≤ H+8 by linarith)
  calc
    (B+9/8)*p*(H+8) = (B+9/8)*(16*K) := by rw [mul_assoc, hp]
    _ < K*(H+8) := by nlinarith [mul_lt_mul_of_pos_right hb hk]

end Route1.Hidden
