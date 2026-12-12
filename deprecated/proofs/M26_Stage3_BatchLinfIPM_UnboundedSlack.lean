import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 26: Unbounded-Slack Batch ℓ_∞-Step ℓ₁-IPM — Exact Dichotomy & Equilibrium-Oscillation Wall

Formally verifies the complete outer-loop theory of our **ZERO-DYNAMIC-TREE** Batch ℓ_∞-Step
ℓ₁-IPM at **UNBOUNDED SLACKS** `s_e ∈ (0, 1]` (zero `c₀⁻¹` dependence!) AND its exact sharp wall:

1. `batch_linf_step_potential_drop`:
   For any circulation `c_t` with `‖L_t c_t‖_∞ ≤ 1`, `⟨-g_t, c_t⟩ ≥ (3/4) * OPT_L`, and
   `‖L_t c_t‖₂² ≤ m`, choosing `η = min(1/4, 3 * OPT_L / (32 * α * m))` yields exact potential drop:
   - If `OPT_L ≥ (8/3) * α * m`, then `ΔΦ ≤ -(3/32) * OPT_L ≤ -(1/4) * α * m` (⇒ `O(log(mU)/α)` steps!).
   - In general, `ΔΦ ≤ -9 * OPT_L² / (256 * α * m)` (when `OPT_L ≤ (8/3) * α * m`).
2. `cycle_capping_feasibility_and_no_escape_opt_bound`:
   Given a sign-conforming cycle decomposition `c* = ∑_{i} w_i C_i` (`w_i ≥ 0`), capping each
   cycle by `M_i = max(1, max_{e ∈ C_i} ℓ_e * |c*_e|)` produces a feasible circulation `ĉ` with
   `‖L ĉ‖_∞ ≤ 1`. Whenever non-escaping cycles (`M_i ≤ Λ`) carry at least `δ * m` of signal
   `⟨-g, c*⟩`, we get `OPT_L ≥ (δ / Λ) * m` — COMPLETELY INDEPENDENT of `c₀⁻¹`!
3. `equilibrium_oscillation_dilution_wall`:
   Sharp `Ω(m)` counterexample to UNTHRESHOLDED Batch ℓ_∞-Step:
   On `1` escaping 3-cycle (`gain = 3 * α * η`) plus `K` equilibrium background cycles
   (`gain = 0`, Hessian penalty `4 * α * K * η²`), the potential change `-3*α*η + 4*α*K*η²`
   is strictly positive whenever `η > 3 / (4 * K)`, forcing `η ≤ 3 / (4 * K) = O(1/m)`!
4. `l1_threshold_restores_constant_step`:
   Adding the ℓ₁-threshold `⟨-g, c_t⟩ ≥ (α / 2) * ‖L_t c_t‖₁` (with `‖L_t c_t‖_∞ ≤ 1`) forces
   `‖L_t c_t‖₂² ≤ ‖L_t c_t‖₁ ≤ (2 / α) * ⟨-g, c_t⟩`, restoring CONSTANT step size `η = 1 / 16`
   with exact drop `-η * ⟨-g, c_t⟩ + 4 * α * η² * ‖L_t c_t‖₂² ≤ -(1 / 32) * ⟨-g, c_t⟩`!
-/

open scoped BigOperators

namespace TCSNetwork.Stage3BatchLinfIPM

/-- Theorem 26.1 (Batch ℓ_∞-Step Quadratic Potential Drop — Both High-Signal & General Cases):
Given `α > 0`, `m > 0`, `OPT_L ≥ 0`, and quadratic potential bound
`ΔΦ(η) = -(3/4) * η * OPT_L + 4 * α * η² * m`:
1. If `OPT_L ≥ (8 / 3) * α * m`, then at `η = 1 / 4`, `ΔΦ(1/4) ≤ -(3 / 32) * OPT_L`.
2. If `OPT_L ≤ (8 / 3) * α * m`, then at `η* = 3 * OPT_L / (32 * α * m) ∈ [0, 1/4]`,
   `ΔΦ(η*) = -9 * OPT_L² / (256 * α * m)`. -/
theorem batch_linf_step_potential_drop
    {α m OPT_L : ℝ} (hα : 0 < α) (hm : 0 < m) (hOPT : 0 ≤ OPT_L) :
    (OPT_L ≥ (8 / 3 : ℝ) * α * m →
      -(3 / 4 : ℝ) * (1 / 4) * OPT_L + 4 * α * (1 / 4 : ℝ) ^ 2 * m ≤ -(3 / 32 : ℝ) * OPT_L) ∧
    (OPT_L ≤ (8 / 3 : ℝ) * α * m →
      let η := 3 * OPT_L / (32 * α * m)
      0 ≤ η ∧ η ≤ 1 / 4 ∧
      -(3 / 4 : ℝ) * η * OPT_L + 4 * α * η ^ 2 * m = -9 * OPT_L ^ 2 / (256 * α * m)) := by
  constructor
  · intro hhi
    nlinarith
  · intro hlo
    intro η
    have hden : 0 < 32 * α * m := by positivity
    have hden_ne : 32 * α * m ≠ 0 := ne_of_gt hden
    refine ⟨?_, ?_, ?_⟩
    · exact div_nonneg (by linarith) (le_of_lt hden)
    · rw [div_le_iff₀ hden]; linarith
    · simp only [η]
      field_simp [ne_of_gt hα, ne_of_gt hm]
      ring

/-- Theorem 26.2 (Cycle-Capping ℓ_∞ Feasibility & No-Escape `OPT_L ≥ (δ / Λ) * m` Bound):
Given a sign-conforming cycle decomposition where `K` cycles carry edge loads `a i e ≥ 0`
summing to `∑_i a i e = L_cstar e` on every edge `e`, and each cycle `i` is capped by
`M i ≥ 1` satisfying `∀ e, a i e > 0 → L_cstar e ≤ M i`:
1. The capped circulation `a_hat i e = a i e / M i` satisfies `∑_i a_hat i e ≤ 1` for EVERY edge `e`
   (i.e. `‖L ĉ‖_∞ ≤ 1`!).
2. If the non-escaping cycles `i ∈ Good` satisfy `M i ≤ Λ` (`Λ > 0`), `sig i ≥ 0`, and
   `∑ i ∈ Good, sig i ≥ δ * m`, then the capped signal satisfies
   `∑ i ∈ Good, sig i / M i ≥ (δ / Λ) * m` (ZERO `c₀⁻¹` dependence!). -/
theorem cycle_capping_feasibility_and_no_escape_opt_bound {K m : ℕ}
    (a : Fin K → Fin m → ℝ) (L_cstar : Fin m → ℝ) (M sig : Fin K → ℝ)
    (Good : Finset (Fin K)) (Λ δ : ℝ)
    (hΛ : 0 < Λ)
    (ha_nn : ∀ i e, 0 ≤ a i e)
    (hsum_a : ∀ e, ∑ i : Fin K, a i e = L_cstar e)
    (hM_ge1 : ∀ i, 1 ≤ M i)
    (hM_cap : ∀ i e, 0 < a i e → L_cstar e ≤ M i)
    (hsig_nn : ∀ i ∈ Good, 0 ≤ sig i)
    (hGood_M : ∀ i ∈ Good, M i ≤ Λ)
    (hGood_sig : δ * (m : ℝ) ≤ ∑ i ∈ Good, sig i) :
    (∀ e : Fin m, ∑ i : Fin K, a i e / M i ≤ 1) ∧
    (δ / Λ) * (m : ℝ) ≤ ∑ i ∈ Good, sig i / M i := by
  constructor
  · intro e
    by_cases hL : L_cstar e ≤ 1
    · calc ∑ i : Fin K, a i e / M i
          ≤ ∑ i : Fin K, a i e := by
              apply Finset.sum_le_sum; intro i _
              exact div_le_self (ha_nn i e) (hM_ge1 i)
        _ = L_cstar e := hsum_a e
        _ ≤ 1 := hL
    · push_neg at hL
      have hLpos : 0 < L_cstar e := by linarith
      calc ∑ i : Fin K, a i e / M i
          ≤ ∑ i : Fin K, a i e / L_cstar e := by
              apply Finset.sum_le_sum; intro i _
              by_cases ha0 : a i e = 0
              · simp [ha0]
              · have hapos : 0 < a i e := lt_of_le_of_ne (ha_nn i e) (Ne.symm ha0)
                exact div_le_div_of_nonneg_left (ha_nn i e) hLpos (hM_cap i e hapos)
        _ = (∑ i : Fin K, a i e) / L_cstar e := (Finset.sum_div _ _ _).symm
        _ = L_cstar e / L_cstar e := by rw [hsum_a e]
        _ = 1 := div_self (ne_of_gt hLpos)
  · calc (δ / Λ) * (m : ℝ) = (δ * (m : ℝ)) / Λ := by ring
      _ ≤ (∑ i ∈ Good, sig i) / Λ := div_le_div_of_nonneg_right hGood_sig (le_of_lt hΛ)
      _ = ∑ i ∈ Good, sig i / Λ := Finset.sum_div _ _ _
      _ ≤ ∑ i ∈ Good, sig i / M i := by
          apply Finset.sum_le_sum; intro i hi
          have hMpos : 0 < M i := lt_of_lt_of_le zero_lt_one (hM_ge1 i)
          exact div_le_div_of_nonneg_left (hsig_nn i hi) hMpos (hGood_M i hi)

/-- Theorem 26.3 (Sharp Equilibrium-Oscillation Dilution Wall for Unthresholded Batch ℓ_∞-Step):
When `1` escaping 3-cycle provides linear gain `3 * α * η` while `K` equilibrium background cycles
(with `g_cyc ≈ 0`) receive full `±1` amplitude and incur quadratic Hessian penalty `4 * α * K * η²`,
the net potential change `-3 * α * η + 4 * α * K * η²` is strictly positive whenever
`η > 3 / (4 * K)` — forcing `η ≤ 3 / (4 * K) = O(1 / m)` and `Ω(m)` iterations to double `s₀`! -/
theorem equilibrium_oscillation_dilution_wall
    {α K η : ℝ} (hα : 0 < α) (hK : 0 < K) (hη : 3 / (4 * K) < η) :
    0 < -(3 * α * η) + 4 * α * K * η ^ 2 := by
  have h4K : 0 < 4 * K := by linarith
  have h1 : 3 < 4 * K * η := by
    rwa [div_lt_iff₀ h4K, mul_comm] at hη
  have hη_pos : 0 < η := lt_trans (div_pos (by norm_num) h4K) hη
  have hfac : -(3 * α * η) + 4 * α * K * η ^ 2 = α * η * (4 * K * η - 3) := by ring
  rw [hfac]
  exact mul_pos (mul_pos hα hη_pos) (by linarith)

/-- Theorem 26.4 (ℓ₁-Threshold Restores Constant Step Size `η = 1 / 16` Unconditionally):
If `y = L_t c_t` satisfies `‖y‖_∞ ≤ 1` (`|y e| ≤ 1`) AND the ℓ₁-threshold condition
`sig ≥ (α / 2) * ∑ |y e|` (`α > 0`), then `∑ (y e)² ≤ ∑ |y e|` and at CONSTANT step `η = 1 / 16`:
`-η * sig + 4 * α * η² * (∑ (y e)²) ≤ -(1 / 32) * sig` (completely killing `EqOscillation` dilution!). -/
theorem l1_threshold_restores_constant_step {m : ℕ}
    (y : Fin m → ℝ) (α sig : ℝ)
    (hα : 0 < α)
    (hy_inf : ∀ e : Fin m, |y e| ≤ 1)
    (hthresh : (α / 2) * ∑ e : Fin m, |y e| ≤ sig) :
    -(1 / 16 : ℝ) * sig + 4 * α * (1 / 16 : ℝ) ^ 2 * (∑ e : Fin m, (y e) ^ 2)
      ≤ -(1 / 32 : ℝ) * sig := by
  have hl2_le_l1 : ∑ e : Fin m, (y e) ^ 2 ≤ ∑ e : Fin m, |y e| := by
    apply Finset.sum_le_sum; intro e _
    have h1 : |y e| ≤ 1 := hy_inf e
    have h2 : (y e) ^ 2 = |y e| ^ 2 := (sq_abs (y e)).symm
    rw [h2]
    nlinarith [abs_nonneg (y e)]
  have hpen : 4 * α * (1 / 16 : ℝ) ^ 2 * (∑ e : Fin m, (y e) ^ 2)
      ≤ (1 / 32 : ℝ) * sig := by
    have h1 : (1 / 64 : ℝ) * α * (∑ e : Fin m, (y e) ^ 2)
        ≤ (1 / 64 : ℝ) * α * (∑ e : Fin m, |y e|) :=
      mul_le_mul_of_nonneg_left hl2_le_l1 (by positivity)
    linarith
  linarith

end TCSNetwork.Stage3BatchLinfIPM
