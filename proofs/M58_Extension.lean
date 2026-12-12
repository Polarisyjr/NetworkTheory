import Mathlib.Tactic

namespace Route1.Extension

theorem inactive_forward (x f u z : ℝ) (hx : x ≤ u) (hf : f = u)
    (hz : 0 ≤ z) : z*(x-f) ≤ 0 := by
  exact mul_nonpos_of_nonneg_of_nonpos hz (by linarith)

theorem inactive_reverse (x f z : ℝ) (hx : 0 ≤ x) (hf : f = 0)
    (hz : z ≤ 0) : z*(x-f) ≤ 0 := by
  exact mul_nonpos_of_nonpos_of_nonneg hz (by linarith)

theorem extend_budget (total active inactive cap : ℝ)
    (he : total = active + inactive) (hi : inactive ≤ 0) (ha : active ≤ cap) :
    total ≤ cap := by linarith

theorem excess_implies_cut (initial final motion cost G height : ℝ)
    (hf : 0 ≤ final) (he : motion + 2*(cost-G*height) ≤ initial-final)
    (hm : initial < motion) : cost < G*height := by linarith

end Route1.Extension
