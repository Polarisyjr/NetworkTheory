import Mathlib.Tactic

namespace Route1.Distance

/-- The distance ratio allows both end-to-end denominators. -/
theorem ratio_step (a b c d l : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hc : 0 ≤ c) (hd : 0 ≤ d) (hu : 0 < a+b) (hv : 0 < c+d)
    (hs : c ≤ a+l) (ht : b ≤ d+l) :
    c/(c+d)-a/(a+b) ≤ l/(a+b) ∧ c/(c+d)-a/(a+b) ≤ l/(c+d) := by
  constructor
  · rw [sub_le_iff_le_add, ← add_div, div_le_div_iff₀ hv hu]
    nlinarith [mul_le_mul_of_nonneg_left hs hd, mul_le_mul_of_nonneg_left ht hc]
  · rw [sub_le_comm, ← sub_div, div_le_div_iff₀ hv hu]
    nlinarith [mul_le_mul_of_nonneg_left hs hb, mul_le_mul_of_nonneg_left ht ha]

/-- Bound the total impact of paid mass and integer rounding. -/
theorem smooth_margin (K F W L d m loss : ℝ) (hk : 0 < K)
    (hf : 2*F ≤ K) (hd : 1 ≤ d) (hl : 8*d ≤ L)
    (hw : W ≤ d*F) (hm : 8*m ≤ K)
    (he : loss ≤ (W+m)*(L/d+1)) :
    K*L/2 ≤ L*(2*K-F)-loss := by
  have hd0 : 0 < d := by linarith
  have hl0 : 0 < L := by linarith
  have h1 : W+m ≤ d*K*5/8 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hf) hd0.le,
      mul_nonneg (sub_nonneg.mpr hd) hk.le]
  have h2 : loss ≤ (d*K*5/8)*(L/d+1) :=
    he.trans (mul_le_mul_of_nonneg_right h1 (by positivity))
  have heq : (d*K*5/8)*(L/d+1) = 5/8*K*(L+d) := by field_simp; ring
  rw [heq] at h2
  nlinarith [mul_nonneg (sub_nonneg.mpr hf) hl0.le,
    mul_nonneg (sub_nonneg.mpr hl) hk.le]

end Route1.Distance
