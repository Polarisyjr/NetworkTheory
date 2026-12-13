import Mathlib.Tactic

namespace Route1.Pairs

theorem coupled_violation (err delta : ℝ)
    (he : 236/100 ≤ err) (hd : |delta| ≤ 126/1000) :
    2004/1000 < err+delta := by
  linarith [(abs_le.mp hd).1]

theorem single_pass (err dx delta : ℝ)
    (he : err ≤ 239/100) (hx : dx ≤ 15/100)
    (hd : delta ≤ 126/1000) :
    err+1005/1000*dx+delta < 267/100 := by linarith

theorem control (u effect : ℝ)
    (he : 995/1000*u-1005/1000*(4/10)/512 ≤ effect)
    (hu : effect < 126/1000) :
    u < 13/100 := by linarith

theorem repeated_cost (r scans size : ℕ)
    (hn : r ≤ 1024*scans) (hs : r ≤ size) :
    r^2 ≤ 1024*(scans*size) := by
  nlinarith [Nat.mul_le_mul hn hs]

end Route1.Pairs
