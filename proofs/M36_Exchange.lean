import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic

namespace Route1.Exchange

theorem star_shift_delta_and_ratio_arithmetic
    {W : ℝ} (hW : 3 ≤ W) :
    let k : ℝ := 2 * W ^ 2
    let w_c : ℝ := (3 / 2 : ℝ) * W
    let d1 : ℝ := 2 / W - 2 * W - (2 * W - 2) / w_c + (k - 2) * (2 / w_c)
    let d4a : ℝ := w_c / W + (w_c - 2 * W) + (w_c - 2 * W) / w_c + (k - 2)
    let phi_loc : ℝ := k + 1 + (k - 1) * (2 * W + 1) + (k * (k - 1) / 2) * (2 * W / w_c)
    let phi_opt : ℝ := k + 1 + (k - 1) * ((W + 2) / W) + (k * (k - 1) / 2) * (2 / w_c)
    0 < d1 ∧ 0 < d4a ∧ (W / 2) * phi_opt ≤ phi_loc := by
  dsimp only
  have hW_pos : 0 < W := by linarith
  have hW_ne : W ≠ 0 := ne_of_gt hW_pos
  have hwc_ne : (3 / 2 : ℝ) * W ≠ 0 := by positivity
  refine ⟨?_, ?_, ?_⟩
  · have h_eq :
        2 / W - 2 * W - (2 * W - 2) / ((3 / 2 : ℝ) * W) + (2 * W ^ 2 - 2) * (2 / ((3 / 2 : ℝ) * W))
        = (2 * W ^ 2 - 4 * W + 2) / (3 * W) := by
      field_simp [hW_ne, hwc_ne]
      ring
    rw [h_eq]
    have hnum : 0 < 2 * W ^ 2 - 4 * W + 2 := by nlinarith
    have hden : 0 < 3 * W := by positivity
    exact div_pos hnum hden
  · have h_eq :
        (3 / 2 : ℝ) * W / W + ((3 / 2 : ℝ) * W - 2 * W) +
          ((3 / 2 : ℝ) * W - 2 * W) / ((3 / 2 : ℝ) * W) + (2 * W ^ 2 - 2)
        = (12 * W ^ 2 - 3 * W - 5) / 6 := by
      field_simp [hW_ne, hwc_ne]
      ring
    rw [h_eq]
    nlinarith
  · have h_diff :
        (2 * W ^ 2 + 1 + (2 * W ^ 2 - 1) * (2 * W + 1) +
          (2 * W ^ 2 * (2 * W ^ 2 - 1) / 2) * (2 * W / ((3 / 2 : ℝ) * W)))
        - (W / 2) *
          (2 * W ^ 2 + 1 + (2 * W ^ 2 - 1) * ((W + 2) / W) +
            (2 * W ^ 2 * (2 * W ^ 2 - 1) / 2) * (2 / ((3 / 2 : ℝ) * W)))
        = (8 * W ^ 4 + 12 * W ^ 3 + 8 * W ^ 2 - 12 * W + 6) / 6 := by
      field_simp [hW_ne, hwc_ne]
      ring
    have hpos : 0 ≤ (8 * W ^ 4 + 12 * W ^ 3 + 8 * W ^ 2 - 12 * W + 6) / 6 := by
      have h1 : 0 ≤ 8 * W ^ 4 + 12 * W ^ 3 + 4 * W * (2 * W - 3) + 6 := by nlinarith
      linarith
    linarith

theorem max_of_two_recursion_costs
    {n beta L : ℝ} (hn : 1 < n) (hbeta : 1 < beta) (hL : 0 < L) :
    Real.exp (Real.sqrt (Real.log n * Real.log beta)) ≤ max (beta ^ L) (n ^ (1 / L)) := by
  have hln_pos : 0 < Real.log n := Real.log_pos hn
  have hlb_pos : 0 < Real.log beta := Real.log_pos hbeta
  have hA_pos : 0 < L * Real.log beta := mul_pos hL hlb_pos
  have hB_pos : 0 < Real.log n / L := div_pos hln_pos hL
  have hAB : (L * Real.log beta) * (Real.log n / L) = Real.log n * Real.log beta := by
    field_simp [ne_of_gt hL]
    ring
  have hmax_sq : Real.log n * Real.log beta ≤ (max (L * Real.log beta) (Real.log n / L)) ^ 2 := by
    have h1 : L * Real.log beta ≤ max (L * Real.log beta) (Real.log n / L) := le_max_left _ _
    have h2 : Real.log n / L ≤ max (L * Real.log beta) (Real.log n / L) := le_max_right _ _
    have hmul : (L * Real.log beta) * (Real.log n / L) ≤
        max (L * Real.log beta) (Real.log n / L) * max (L * Real.log beta) (Real.log n / L) :=
      mul_le_mul h1 h2 (le_of_lt hB_pos) (le_trans (le_of_lt hA_pos) h1)
    rw [hAB] at hmul
    simpa [sq] using hmul
  have hmax_nonneg : 0 ≤ max (L * Real.log beta) (Real.log n / L) :=
    le_trans (le_of_lt hA_pos) (le_max_left _ _)
  have hsqrt : Real.sqrt (Real.log n * Real.log beta) ≤ max (L * Real.log beta) (Real.log n / L) := by
    calc Real.sqrt (Real.log n * Real.log beta)
        ≤ Real.sqrt ((max (L * Real.log beta) (Real.log n / L)) ^ 2) := Real.sqrt_le_sqrt hmax_sq
      _ = max (L * Real.log beta) (Real.log n / L) := Real.sqrt_sq hmax_nonneg
  have hexp_le :
      Real.exp (Real.sqrt (Real.log n * Real.log beta)) ≤
      Real.exp (max (L * Real.log beta) (Real.log n / L)) :=
    Real.exp_le_exp.mpr hsqrt
  have hbeta_eq : beta ^ L = Real.exp (L * Real.log beta) := by
    rw [Real.rpow_def_of_pos (lt_trans zero_lt_one hbeta)]
    ring_nf
  have hn_eq : n ^ (1 / L) = Real.exp (Real.log n / L) := by
    rw [Real.rpow_def_of_pos (lt_trans zero_lt_one hn)]
    ring_nf
  have hmax_exp :
      Real.exp (max (L * Real.log beta) (Real.log n / L)) =
      max (Real.exp (L * Real.log beta)) (Real.exp (Real.log n / L)) := by
    rcases le_total (L * Real.log beta) (Real.log n / L) with hle | hle
    · rw [max_eq_right hle, max_eq_right (Real.exp_le_exp.mpr hle)]
    · rw [max_eq_left hle, max_eq_left (Real.exp_le_exp.mpr hle)]
  rw [hbeta_eq, hn_eq, ← hmax_exp]
  exact hexp_le

end Route1.Exchange
