import Mathlib.Tactic

namespace Route1.Crossing

theorem gate_drop (B J d e : ℝ) (hj : 0 < J)
    (hd : 19*B ≤ 100*J*d) (he : 100*J*|e-d| ≤ 15*B) :
    4*B ≤ 100*J*e := by
  nlinarith [mul_le_mul_of_nonneg_left (neg_le_abs (e-d)) hj.le]

theorem endpoint (D1 D2 P R B J : ℝ)
    (hj : 1 ≤ J) (hr : 0 ≤ R)
    (h : (J-1)*(D1+R) ≤ (J+1)*B-J)
    (hd : D2 ≤ D1) (hp : J*(P-1) ≤ 1/10) :
    (J-1)*(D2+P) ≤ (J+1)*B := by
  have h1 : (J-1)*P ≤ J := by
    by_cases hh : P ≤ 1
    · nlinarith
    · nlinarith
  nlinarith [mul_nonneg (show 0 ≤ J-1 by linarith) hr]

theorem hot_and_seed (old current error : ℝ)
    (ho : old ≤ 751/1000) (hc : 274/100 ≤ current)
    (he : 223/100 ≤ error) :
    2*old < current ∧ 2*old < error := by constructor <;> linarith

end Route1.Crossing
