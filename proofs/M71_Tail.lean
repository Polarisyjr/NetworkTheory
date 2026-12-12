import Mathlib.Tactic

namespace Route1.Tail

theorem first_crossing (K base old loss : ℝ)
    (h : K/8 ≤ base-old/2) (hl : loss < K/8) :
    old/2 < base-loss := by linarith

theorem interaction_floor (m gap score : ℝ)
    (hl : 4*m ≤ gap) (hc : gap ≤ m/4+score) :
    15*m/4 ≤ score := by linarith

theorem excess_required (m L P E load B : ℝ)
    (hm : 0 < m) (hl : 1 ≤ L) (hp : P = 64*L)
    (hc : 15*m/4 ≤ B) (hb : 16*P*B ≤ load)
    (hw : load ≤ m+2048*L*m+E) : 1700*L*m < E := by
  have hpos : 0 < P := by linarith
  nlinarith [mul_le_mul_of_nonneg_left hc hpos.le, mul_le_mul_of_nonneg_right hl hm.le]

end Route1.Tail
