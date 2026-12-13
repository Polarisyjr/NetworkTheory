import Mathlib.Tactic

namespace Route1.Segments

/-- Volume counts flow on light arcs and total outstanding segment weights. -/
theorem volume_update (C C' F q d D : ℝ) (hF : 0 ≤ F) (hD : d ≤ D)
    (hC : C ≤ (2 * d + 1) * F) (hstep : C' ≤ C + (2 * D + 1) * q) :
    C' ≤ (2 * D + 1) * (F + q) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hD) hF]

/-- A witness of value 2K has light volume at most 2KL.
The current flow has value at most K/2. -/
theorem distance_bound (K F C L d : ℝ) (hK : 0 < K) (hd : 0 ≤ d)
    (hf : 2 * F ≤ K) (hc : C ≤ (2 * d + 1) * F)
    (hr : d * (2 * K - F) ≤ 2 * K * L + C) :
    d ≤ 4 * L + 1 := by
  apply le_of_mul_le_mul_left _ hK
  nlinarith [mul_nonneg hd (sub_nonneg.mpr hf)]

/-- A new unit arc reversing a zero-length segment cannot be tight. -/
theorem reverse_slack (level₁ level₂ : ℤ) (h : level₁ = level₂) :
    level₁ < level₂ + 1 := by omega

end Route1.Segments
