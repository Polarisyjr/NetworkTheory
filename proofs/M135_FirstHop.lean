import Mathlib.Tactic

namespace Route1.FirstHop

-- The MWU family ends before an edge with low load can double.
theorem budget {h B T P k : ℕ} (hp : 0 < P)
    (hb : 4*h*(B+1) ≤ P) (hk : k*P ≤ 2*T*h) :
    k*(2*B+2) ≤ T := by
  apply Nat.le_of_mul_le_mul_right _ hp
  nlinarith [Nat.mul_le_mul_left T hb, Nat.mul_le_mul_right (B+1) hk]

theorem round {T B w i z : ℕ}
    (bound : w ≤ T+i*(2*B+2)) (room : i*(2*B+2) ≤ T)
    (ceil : z*T ≤ w*B+T) (ht : 0 < T) :
    w+z ≤ T+(i+1)*(2*B+2) := by
  have hw : w ≤ 2*T := by omega
  have hh : z ≤ 2*B+1 := by
    apply Nat.le_of_mul_le_mul_right _ ht
    nlinarith
  nlinarith

theorem skip {M low high : ℝ} (hm : 0 < M) (lo : M ≤ low) (hi : high ≤ 2*M) :
    high < 4*low := by linarith

-- d >= 8 and r >= 8 suffice. A detour to a helper adds at most 1/32.
theorem detour {u v w : ℝ} (hu : u ≤ 1/7) (hv : v ≤ 1/7) (hw : w ≤ 1/32) :
    2*(u+v+w) < 1 := by linarith

theorem lift {l d r : ℝ} (same : d = r) (strict : r < l) : d < l :=
  same.trans_lt strict

theorem price {q r a b u J : ℝ} (hq : 0 < q) (hr : 0 < r)
    (ha : 2*q ≤ a) (hb : b ≤ J*q) (hj : 0 < J) (hu : u ≤ r*b) :
    2*u < J*(2*r*a) := by
  have h : b < J*a := by nlinarith
  nlinarith [mul_lt_mul_of_pos_left h hr]

end Route1.FirstHop
