import Mathlib.Tactic

namespace Route1.Components

-- Only non-loop identities contribute endpoint records.
theorem incident (a b : Bool) (nz : ¬ (a = true ∧ b = true)) :
    (if a then 1 else 0 : ℕ) + (if b then 1 else 0) =
    (if a = b then 0 else 1) := by
  cases a <;> cases b <;> simp_all

theorem stable {x y a b : ℝ} (same : a = b) :
    (x+a)-(y+b) = x-y := by linarith

theorem injection {old fresh u v t r : ℕ}
    (cap : old + fresh ≤ t) (hold : old ≤ r)
    (old' : u ≤ old+1) (new' : v ≤ fresh+5*(old+1)) :
    u+v ≤ t+5*r+6 ∧ u ≤ r+1 := by omega

theorem detect {r q J price : ℝ} (hr : 1 ≤ r) (hq : 0 < q)
    (d : ℝ) (threshold : d+2 < J) (hd : 0 ≤ d)
    (cost : price ≤ (r+2+r*d)*q) :
    price < J*((2*r+2)*q) := by
  have h : r+2+r*d < J*(2*r+2) := by
    nlinarith [mul_lt_mul_of_pos_right threshold (show 0 < 2*r+2 by linarith)]
  rw [← mul_assoc]
  exact cost.trans_lt (mul_lt_mul_of_pos_right h hq)

theorem heavy {r q J H price : ℝ} (hr : 1 ≤ r) (hq : 0 < q) (hj : 0 ≤ J)
    (h : 6*J ≤ H) (cost : r*H*q ≤ 2*price) :
    J*((r+2)*q) ≤ price := by
  have bound : 2*(J*(r+2)) ≤ r*H := by nlinarith
  linarith [mul_le_mul_of_nonneg_right bound hq.le]

end Route1.Components
