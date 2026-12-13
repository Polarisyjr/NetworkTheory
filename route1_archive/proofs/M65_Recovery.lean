import Mathlib.Tactic

namespace Route1.Recovery

theorem scaled_repair (r w a : ℝ) (hr : a*|r| ≤ w/32) :
    a*|2*r| ≤ w/16 := by
  rw [abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 2)]
  linarith

theorem envelope (c x y d z p : ℝ) (hprev : x ≤ c+2*y+d)
    (hz : z ≤ 2*p) :
    x+z ≤ c+2*(y+p)+d := by linarith

theorem weak_budget (K m B E : ℝ) (hk : 8*m ≤ K) (hm : 0 ≤ m)
    (hb : B ≤ K/16) (he : E ≤ (2*K+m)/10) :
    K/5+4*B/5+E ≤ K/2 := by linarith

end Route1.Recovery
