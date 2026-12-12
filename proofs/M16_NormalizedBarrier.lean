import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators
open Real

namespace Route1.NormalizedBarrier

theorem weighted_barrier_grad_bounded
    {sp sm α : ℝ} (hsp : 0 < sp) (hsm : 0 < sm) (hα : 0 < α) :
    |α * (sp ^ (-1 - α) - sm ^ (-1 - α)) / (sp ^ (-1 - α) + sm ^ (-1 - α))| ≤ α := by
  set A : ℝ := sp ^ (-1 - α)
  set B : ℝ := sm ^ (-1 - α)
  have hA : 0 < A := rpow_pos_of_pos hsp _
  have hB : 0 < B := rpow_pos_of_pos hsm _
  have hden : 0 < A + B := add_pos hA hB
  rw [abs_div, abs_mul, abs_of_pos hα, abs_of_pos hden, div_le_iff₀ hden]
  have habs : |A - B| ≤ A + B := by
    rw [abs_le]
    constructor <;> linarith
  nlinarith

lemma barrier_deriv_ordered {a b α : ℝ}
    (ha : 0 < a) (hb : 0 < b) (hab : a ≤ b) (hsum : a + b = 1)
    (hα0 : 0 < α) (hα1 : α ≤ 1) :
    a ^ (-2 - α) * b ^ (-2 - α) / (a ^ (-1 - α) + b ^ (-1 - α)) ^ 3
      ≤ 8 * a ^ (1 + 2 * α) := by
  have hb_half : (1 / 2 : ℝ) ≤ b := by linarith
  have ha_p : 0 < a ^ (-1 - α) := rpow_pos_of_pos ha _
  have hb_p : 0 < b ^ (-1 - α) := rpow_pos_of_pos hb _
  have hℓ_ge : a ^ (-1 - α) ≤ a ^ (-1 - α) + b ^ (-1 - α) := by linarith
  have hℓ3_ge : (a ^ (-1 - α)) ^ 3 ≤ (a ^ (-1 - α) + b ^ (-1 - α)) ^ 3 :=
    pow_le_pow_left₀ (le_of_lt ha_p) hℓ_ge 3
  have ha3_pos : 0 < (a ^ (-1 - α)) ^ 3 := pow_pos ha_p 3
  have hℓ3_pos : 0 < (a ^ (-1 - α) + b ^ (-1 - α)) ^ 3 := pow_pos (add_pos ha_p hb_p) 3
  have hb_pow_le : b ^ (-2 - α) ≤ 8 := by
    have h1 : b ^ (-2 - α) ≤ (1 / 2 : ℝ) ^ (-2 - α) := by
      have hneg : -2 - α ≤ 0 := by linarith
      exact rpow_le_rpow_of_nonpos (by norm_num) hb_half hneg
    have h2 : (1 / 2 : ℝ) ^ (-2 - α) = (2 : ℝ) ^ (2 + α) := by
      rw [one_div, inv_rpow (by norm_num : (0 : ℝ) ≤ 2), ← rpow_neg (by norm_num : (0 : ℝ) ≤ 2)]
      congr 1; ring
    have h3 : (2 : ℝ) ^ (2 + α) ≤ (2 : ℝ) ^ (3 : ℝ) :=
      rpow_le_rpow_of_exponent_le (by norm_num) (by linarith)
    have h4 : (2 : ℝ) ^ (3 : ℝ) = 8 := by norm_num
    linarith
  have ha_alg : a ^ (-2 - α) / (a ^ (-1 - α)) ^ 3 = a ^ (1 + 2 * α) := by
    have hcube : (a ^ (-1 - α)) ^ 3 = a ^ (3 * (-1 - α)) := by
      rw [← rpow_natCast (a ^ (-1 - α)) 3, ← rpow_mul (le_of_lt ha)]
      congr 1; push_cast; ring
    rw [hcube, ← rpow_sub ha]
    congr 1; ring
  have hnum_nonneg : 0 ≤ a ^ (-2 - α) * b ^ (-2 - α) :=
    mul_nonneg (le_of_lt (rpow_pos_of_pos ha _)) (le_of_lt (rpow_pos_of_pos hb _))
  calc a ^ (-2 - α) * b ^ (-2 - α) / (a ^ (-1 - α) + b ^ (-1 - α)) ^ 3
      ≤ a ^ (-2 - α) * b ^ (-2 - α) / (a ^ (-1 - α)) ^ 3 :=
        div_le_div_of_nonneg_left hnum_nonneg ha3_pos hℓ3_ge
    _ = (a ^ (-2 - α) / (a ^ (-1 - α)) ^ 3) * b ^ (-2 - α) := by ring
    _ = a ^ (1 + 2 * α) * b ^ (-2 - α) := by rw [ha_alg]
    _ ≤ a ^ (1 + 2 * α) * 8 :=
        mul_le_mul_of_nonneg_left hb_pow_le (le_of_lt (rpow_pos_of_pos ha _))
    _ = 8 * a ^ (1 + 2 * α) := mul_comm _ _

theorem weighted_barrier_derivative_freezes
    {sp sm α : ℝ} (hsp : 0 < sp) (hsm : 0 < sm) (hsum : sp + sm = 1)
    (hα0 : 0 < α) (hα1 : α ≤ 1) :
    let ℓ := sp ^ (-1 - α) + sm ^ (-1 - α)
    let s := min sp sm
    2 * α * (1 + α) * sp ^ (-2 - α) * sm ^ (-2 - α) / ℓ ^ 3
      ≤ 16 * α * (1 + α) * s ^ (1 + 2 * α) := by
  intro ℓ s
  have hfac : 0 < 2 * α * (1 + α) := by positivity
  have hcore : sp ^ (-2 - α) * sm ^ (-2 - α) / ℓ ^ 3 ≤ 8 * s ^ (1 + 2 * α) := by
    by_cases hle : sp ≤ sm
    · have hs : s = sp := min_eq_left hle
      rw [hs]
      exact barrier_deriv_ordered hsp hsm hle hsum hα0 hα1
    · push_neg at hle
      have hs : s = sm := min_eq_right (le_of_lt hle)
      rw [hs]
      have hcomm1 : sp ^ (-2 - α) * sm ^ (-2 - α) = sm ^ (-2 - α) * sp ^ (-2 - α) := mul_comm _ _
      have hcomm2 : ℓ = sm ^ (-1 - α) + sp ^ (-1 - α) := add_comm _ _
      rw [hcomm1, hcomm2]
      exact barrier_deriv_ordered hsm hsp (le_of_lt hle) (by linarith) hα0 hα1
  have hrew : 2 * α * (1 + α) * sp ^ (-2 - α) * sm ^ (-2 - α) / ℓ ^ 3
      = (2 * α * (1 + α)) * (sp ^ (-2 - α) * sm ^ (-2 - α) / ℓ ^ 3) := by ring
  rw [hrew]
  calc (2 * α * (1 + α)) * (sp ^ (-2 - α) * sm ^ (-2 - α) / ℓ ^ 3)
      ≤ (2 * α * (1 + α)) * (8 * s ^ (1 + 2 * α)) :=
        mul_le_mul_of_nonneg_left hcore (le_of_lt hfac)
    _ = 16 * α * (1 + α) * s ^ (1 + 2 * α) := by ring

end Route1.NormalizedBarrier
