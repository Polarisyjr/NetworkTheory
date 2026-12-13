import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace Route1.Recursion

theorem subcritical_beta_threshold_for_polylog
    {ln_n LL c L ln_beta : ℝ}
    (hln : 0 < ln_n) (hLL : 0 < LL) (hc : 0 < c)
    (hrec : L * ln_beta ≤ c * LL)
    (hcon : ln_n ≤ L * (c * LL)) :
    ln_beta ≤ c ^ 2 * LL ^ 2 / ln_n ∧
    (∀ ln_beta0 : ℝ, c ^ 2 * LL ^ 2 / ln_n < ln_beta0 → ln_beta < ln_beta0) := by
  have hcLL_pos : 0 < c * LL := mul_pos hc hLL
  have h1 : ln_n * ln_beta ≤ c ^ 2 * LL ^ 2 := by
    rcases le_or_gt 0 ln_beta with hnn | hneg
    · have hmul1 : ln_n * ln_beta ≤ (L * (c * LL)) * ln_beta :=
        mul_le_mul_of_nonneg_right hcon hnn
      have hmul2 : (L * (c * LL)) * ln_beta = (c * LL) * (L * ln_beta) := by ring
      have hmul3 : (c * LL) * (L * ln_beta) ≤ (c * LL) * (c * LL) :=
        mul_le_mul_of_nonneg_left hrec (le_of_lt hcLL_pos)
      have hsq : (c * LL) * (c * LL) = c ^ 2 * LL ^ 2 := by ring
      linarith
    · have hlnb : ln_n * ln_beta < 0 := mul_neg_of_pos_of_neg hln hneg
      have hrhs : 0 < c ^ 2 * LL ^ 2 := by positivity
      linarith
  have hbound : ln_beta ≤ c ^ 2 * LL ^ 2 / ln_n := by
    rw [le_div_iff₀ hln]
    linarith
  refine ⟨hbound, ?_⟩
  intro ln_beta0 hlt
  linarith

theorem pruning_upper_bound
    {phi t c L_log volP ext cutP redec : ℝ}
    (hphi : 0 < phi) (hc : 0 ≤ c) (hL : 0 ≤ L_log)
    (hvol : volP ≤ 8 * t / phi)
    (hext : ext ≤ phi * volP)
    (hcut : cutP ≤ phi * volP)
    (hredec : redec ≤ c * phi * L_log * volP) :
    ext ≤ 8 * t ∧
    cutP ≤ 8 * t ∧
    redec ≤ 8 * c * L_log * t ∧
    ext + cutP + redec ≤ (16 + 8 * c * L_log) * t ∧
    16 ≤ 16 + 8 * c * L_log := by
  have hphi_vol : phi * volP ≤ 8 * t := by
    have h1 := mul_le_mul_of_nonneg_left hvol (le_of_lt hphi)
    have h2 : phi * (8 * t / phi) = 8 * t := by
      have hne : phi ≠ 0 := ne_of_gt hphi
      field_simp
    linarith
  have hredec_bd : redec ≤ 8 * c * L_log * t := by
    have hnonneg : 0 ≤ c * L_log := mul_nonneg hc hL
    have h1 : (c * L_log) * (phi * volP) ≤ (c * L_log) * (8 * t) :=
      mul_le_mul_of_nonneg_left hphi_vol hnonneg
    have heq1 : c * phi * L_log * volP = (c * L_log) * (phi * volP) := by ring
    have heq2 : (c * L_log) * (8 * t) = 8 * c * L_log * t := by ring
    linarith
  have h16 : 16 ≤ 16 + 8 * c * L_log := by
    have hnonneg : 0 ≤ c * L_log := mul_nonneg hc hL
    linarith
  refine ⟨by linarith, by linarith, hredec_bd, ?_, h16⟩
  linarith

end Route1.Recursion
