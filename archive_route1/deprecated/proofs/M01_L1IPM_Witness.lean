import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Fin.Basic
import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Tactic

/-!
# Module 1: Exact L1-IPM Witness Inequality and Step Progress (Phase 2 Sec 1)

Formally verifies the exact edgewise barrier identity, the global L1-IPM witness
ratio bound `<g, Delta*> / ||L Delta*||_1 <= -alpha`, and the quadratic step
progress bound `-alpha / (8 * kappa^2)`.
-/

open scoped BigOperators
open Real

namespace TCSNetwork.L1IPM

/-- Edgewise barrier identity (Phase 2 Sec 1):
For positive slacks `sp, sm > 0`, exponent `alpha > 0`, and any feasible step
`d` satisfying `-sm <= d <= sp`, letting `ell = sp^(-1-alpha) + sm^(-1-alpha)`:
`((sp^(-1-alpha) - sm^(-1-alpha)) * d) <= 2 * (sp^(-alpha) + sm^(-alpha)) - ell * |d|`.
-/
theorem edge_barrier_identity
    {sp sm α d : ℝ} (hsp : 0 < sp) (hsm : 0 < sm)
    (hd_lo : -sm ≤ d) (hd_hi : d ≤ sp) :
    (sp ^ (-1 - α) - sm ^ (-1 - α)) * d
      ≤ 2 * (sp ^ (-α) + sm ^ (-α)) - (sp ^ (-1 - α) + sm ^ (-1 - α)) * |d| := by
  have hsp_pow : sp ^ (-1 - α) * sp = sp ^ (-α) := by
    rw [← rpow_add_one (ne_of_gt hsp)]
    congr 1; ring
  have hsm_pow : sm ^ (-1 - α) * sm = sm ^ (-α) := by
    rw [← rpow_add_one (ne_of_gt hsm)]
    congr 1; ring
  have hsp_nonneg : 0 ≤ sp ^ (-1 - α) := le_of_lt (rpow_pos_of_pos hsp _)
  have hsm_nonneg : 0 ≤ sm ^ (-1 - α) := le_of_lt (rpow_pos_of_pos hsm _)
  have hsp_a_nonneg : 0 ≤ sp ^ (-α) := le_of_lt (rpow_pos_of_pos hsp _)
  have hsm_a_nonneg : 0 ≤ sm ^ (-α) := le_of_lt (rpow_pos_of_pos hsm _)
  by_cases hd : 0 ≤ d
  · rw [abs_of_nonneg hd]
    have h1 : sp ^ (-1 - α) * d ≤ sp ^ (-1 - α) * sp :=
      mul_le_mul_of_nonneg_left hd_hi hsp_nonneg
    rw [hsp_pow] at h1
    linarith
  · push_neg at hd
    rw [abs_of_neg hd]
    have h2 : sm ^ (-1 - α) * (-d) ≤ sm ^ (-1 - α) * sm :=
      mul_le_mul_of_nonneg_left (by linarith) hsm_nonneg
    rw [hsm_pow] at h2
    linarith

/-- Global L1-IPM witness inequality (Phase 2 Sec 1):
Summing the edgewise barrier identity over all edges `e : Fin m` together with
the objective term `cost_term = -20 * m` and potential bound
`2 * α * ∑ (sp_e^(-α) + sm_e^(-α)) ≤ 19 * m` yields
`⟨g, Δ⟩ ≤ -m - α * ‖L Δ‖₁`, and hence `⟨g, Δ⟩ / ‖L Δ‖₁ ≤ -α`.
-/
theorem l1_ipm_witness_ratio {m : ℕ}
    (sp sm c Δ : Fin m → ℝ) (α gap : ℝ)
    (hα : 0 < α) (hgap : 0 < gap)
    (hsp : ∀ e, 0 < sp e) (hsm : ∀ e, 0 < sm e)
    (hΔ_lo : ∀ e, -sm e ≤ Δ e) (hΔ_hi : ∀ e, Δ e ≤ sp e)
    (hcost : ∑ e : Fin m, c e * Δ e = -gap)
    (hpot : 2 * α * (∑ e : Fin m, (sp e ^ (-α) + sm e ^ (-α))) ≤ 19 * (m : ℝ))
    (hnorm_pos : 0 < ∑ e : Fin m, (sp e ^ (-1 - α) + sm e ^ (-1 - α)) * |Δ e|) :
    let g := fun e => (20 * (m : ℝ) / gap) * c e + α * (sp e ^ (-1 - α) - sm e ^ (-1 - α))
    let ell := fun e => sp e ^ (-1 - α) + sm e ^ (-1 - α)
    (∑ e : Fin m, g e * Δ e) / (∑ e : Fin m, ell e * |Δ e|) ≤ -α := by
  intro g ell
  have hsum_edge :
      ∑ e : Fin m, (sp e ^ (-1 - α) - sm e ^ (-1 - α)) * Δ e
        ≤ ∑ e : Fin m, (2 * (sp e ^ (-α) + sm e ^ (-α)) - ell e * |Δ e|) := by
    apply Finset.sum_le_sum
    intro e _
    exact edge_barrier_identity (hsp e) (hsm e) (hΔ_lo e) (hΔ_hi e)
  have hsplit :
      ∑ e : Fin m, g e * Δ e
        = (20 * (m : ℝ) / gap) * (∑ e : Fin m, c e * Δ e)
          + α * (∑ e : Fin m, (sp e ^ (-1 - α) - sm e ^ (-1 - α)) * Δ e) := by
    simp only [g, add_mul, Finset.sum_add_distrib, Finset.mul_sum]
    congr 1 <;> (apply Finset.sum_congr rfl; intro e _; ring)
  have hcost_val : (20 * (m : ℝ) / gap) * (∑ e : Fin m, c e * Δ e) = -20 * (m : ℝ) := by
    rw [hcost]
    field_simp [ne_of_gt hgap]
  have hbar_bound :
      α * (∑ e : Fin m, (sp e ^ (-1 - α) - sm e ^ (-1 - α)) * Δ e)
        ≤ 2 * α * (∑ e : Fin m, (sp e ^ (-α) + sm e ^ (-α)))
          - α * (∑ e : Fin m, ell e * |Δ e|) := by
    have hmul := mul_le_mul_of_nonneg_left hsum_edge (le_of_lt hα)
    calc α * ∑ e : Fin m, (sp e ^ (-1 - α) - sm e ^ (-1 - α)) * Δ e
        ≤ α * ∑ e : Fin m, (2 * (sp e ^ (-α) + sm e ^ (-α)) - ell e * |Δ e|) := hmul
      _ = 2 * α * (∑ e : Fin m, (sp e ^ (-α) + sm e ^ (-α)))
          - α * (∑ e : Fin m, ell e * |Δ e|) := by
          rw [Finset.sum_sub_distrib, ← Finset.mul_sum, mul_sub]
          ring
  have hnumer : ∑ e : Fin m, g e * Δ e ≤ -(m : ℝ) - α * (∑ e : Fin m, ell e * |Δ e|) := by
    linarith
  have hm_nonneg : (0 : ℝ) ≤ (m : ℝ) := Nat.cast_nonneg m
  rw [div_le_iff₀ hnorm_pos]
  linarith

/-- Step progress bound (Phase 2 Sec 1):
If `⟨g, Δ⟩ ≤ -(α / κ) * η` and `η = 1 / (4 * κ)` with `α > 0, κ > 0`,
then the first-plus-second-order potential bound satisfies
`⟨g, Δ⟩ + 2 * α * η^2 ≤ -α / (8 * κ^2)`.
-/
theorem l1_ipm_step_progress
    {α κ gΔ : ℝ} (hκ : 0 < κ)
    (hqual : gΔ ≤ -(α / κ) * (1 / (4 * κ))) :
    gΔ + 2 * α * (1 / (4 * κ)) ^ 2 ≤ -α / (8 * κ ^ 2) := by
  have h1 : -(α / κ) * (1 / (4 * κ)) + 2 * α * (1 / (4 * κ)) ^ 2 = -α / (8 * κ ^ 2) := by
    field_simp [ne_of_gt hκ]
    ring
  linarith

end TCSNetwork.L1IPM
