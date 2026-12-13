import Mathlib.Tactic

namespace Route1.Dense

theorem early_gap (q y H : ℝ)
    (hh : 0 ≤ H) (h1 : 99*H ≤ 100*q) (h2 : y ≤ q + 2*(H-q)) :
    9*H ≤ 10*(2*q-y) := by linarith

theorem row_range (x y z H J : ℝ)
    (hj : 0 < J)
    (hx : x ≤ H*(1-3/J)) (hy : H*(1-5/J) ≤ y)
    (hz : z ≤ H/(100*J)) :
    x+z-y ≤ 201*H/(100*J) := by
  have hr : H*(1-3/J)+H/(100*J)-H*(1-5/J) = 201*H/(100*J) := by
    field_simp
    ring
  linarith

theorem three_layers (I M O E : ℝ)
    (hi : I ≤ 1.01*M)
    (hl : 0.99*M ≤ O) (he : E ≤ (I+2*M+O)/1000)
    (ht : O-E ≤ 1/4000) : M ≤ 1/1000 := by linarith

theorem forced_support (M lost K : ℝ)
    (hm : 99/100 ≤ M) (hl : lost ≤ 2/100)
    (hk : M-lost ≤ 2*K) : 48/100 ≤ K := by linarith

end Route1.Dense
