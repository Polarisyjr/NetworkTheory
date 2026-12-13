import Mathlib.Tactic

namespace Route1.Interpolation

/-- Scores against the same separator. Rounding the midpoint costs
at most m. A close predictor must lie strictly on the indicated side. -/
theorem separator_margin (K R m actual rounded middle predictor : ℝ)
    (hs : (R+1)*K ≤ actual-rounded)
    (hfit : actual-predictor ≤ R*K) (hr : middle-rounded ≤ m)
    (hm : 2*m < K) :
    K/2 < predictor-middle := by linarith

theorem retain_side (K slope θ mid : ℝ) (hk : 0 < K)
    (hm : K/2 ≤ (θ-mid)*slope) :
    (0 < slope ∧ mid < θ) ∨ (slope < 0 ∧ θ < mid) := by
  have hp : 0 < (θ-mid)*slope := by linarith
  rcases mul_pos_iff.mp hp with h | h
  · exact Or.inl ⟨h.2, sub_pos.mp h.1⟩
  · exact Or.inr ⟨h.2, sub_neg.mp h.1⟩

theorem narrow_interval (K width slope delta : ℝ)
    (bound : |slope| ≤ width) (hn : |delta| * width ≤ K/2)
    (margin : K/2 < delta*slope) : False := by
  have h := mul_le_mul_of_nonneg_left bound (abs_nonneg delta)
  rw [← abs_mul] at h
  linarith [le_abs_self (delta*slope)]

end Route1.Interpolation
