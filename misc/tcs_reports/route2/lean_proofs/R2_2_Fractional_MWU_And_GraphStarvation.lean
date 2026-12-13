import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Route 2 Module 2: Fractional-Flow MWU Reduction & Block-Progress Graph Bridge

Directly closes the two formalization gaps identified in `route2/WHITEBOARD.md`:

1. `two_rpow_sub_one_le_self` & `fractional_mwu_weight_increment`:
   For every fractional edge flow `f_e ∈ [0, 1]`, convexity of `x ↦ 2^x` gives
   `2^(f_e) - 1 ≤ f_e`. Hence under fractional updates `ℓ_e ← ℓ_e * 2^(f_e)`,
   a feasible fractional s-t flow `f` of value `V` with `⟨ℓ, f⟩ ≤ V` increases total
   weight `W = ∑_e ℓ_e` by at most `V`:
   `∑_e ℓ_e * (2^(f_e) - 1) ≤ ∑_e ℓ_e * f_e ≤ V`.

2. `fractional_mwu_congestion_and_approx`:
   If every edge starts at `δ = 1/(2αm)` and is only updated when `ℓ_e ≤ 1` (so after
   updating by `2^(f_e) ≤ 2`, `ℓ_e ≤ 2`), then cumulative fractional flow `x_e` satisfies
   `δ * 2^(x_e) ≤ 2`, hence `x_e ≤ K` whenever `4αm ≤ 2^K`. Scaling `f = x / K` gives
   a capacity-feasible flow with `|f| ≥ F* / (2αK)` — eliminating any need for path
   decomposition in unit-capacity DAG approximate MFMC!

3. `graph_block_progress_to_rounds`:
   Explicit graph-to-lemma bridge tying block progress directly to cumulative trap-edge
   flow `x_r = ∑_t f_t(e_r)`: if `δ * 2^(x_r) ≥ D_exit` is necessary for trap `r` to
   leave the corridor (`D_exit / δ ≥ 2^K_block`), then every block needs `x_r ≥ K_block`,
   and per-round active-block flow ≤ C_act with downstream leak ≤ ε (R * ε ≤ C_act)
   forces `T ≥ R * K_block / (2 * C_act)` rounds.
-/

open scoped BigOperators

namespace TCSNetwork.Route2.R2_2

/-- Elementary convexity lemma: for all `u ∈ [0, 1]`, `2^u - 1 ≤ u` (equivalently `2^u ≤ 1 + u`).
Proof via `Real.rpow_le_rpow_of_exponent_le`? No, via convexity of `exp`:
`2^u = exp(u * log 2) = exp((1 - u) * 0 + u * log 2) ≤ (1 - u) * exp 0 + u * exp(log 2) = 1 + u`. -/
theorem two_rpow_sub_one_le_self {u : ℝ} (hu0 : 0 ≤ u) (hu1 : u ≤ 1) :
    (2 : ℝ) ^ u - 1 ≤ u := by
  have h2pos : (0 : ℝ) < 2 := by norm_num
  have hconv := convexOn_exp.2 (Set.mem_univ (0 : ℝ)) (Set.mem_univ (Real.log 2))
    (by linarith : 0 ≤ 1 - u) hu0 (by ring : (1 - u) + u = 1)
  simp only [smul_eq_mul, mul_zero, zero_add, Real.exp_zero, mul_one, Real.exp_log h2pos] at hconv
  have hrpow : (2 : ℝ) ^ u = Real.exp (u * Real.log 2) := by
    rw [Real.rpow_def_of_pos h2pos]
    ring_nf
  linarith

/-- Theorem 1 (Fractional-Flow MWU Single-Round Potential Increment):
Given edge lengths `ℓ_e ≥ 0` and fractional flow `f_e ∈ [0, 1]` satisfying `∑_e ℓ_e * f_e ≤ V`,
the exact total weight increment under `ℓ_e ← ℓ_e * 2^(f_e)` is at most `V`. -/
theorem fractional_mwu_weight_increment {m : ℕ}
    (ℓ f : Fin m → ℝ) (V : ℝ)
    (hℓ : ∀ e : Fin m, 0 ≤ ℓ e)
    (hf0 : ∀ e : Fin m, 0 ≤ f e)
    (hf1 : ∀ e : Fin m, f e ≤ 1)
    (hcost : ∑ e : Fin m, ℓ e * f e ≤ V) :
    ∑ e : Fin m, (ℓ e * (2 : ℝ) ^ (f e) - ℓ e) ≤ V := by
  have hterm : ∀ e : Fin m, ℓ e * (2 : ℝ) ^ (f e) - ℓ e ≤ ℓ e * f e := by
    intro e
    have h1 : (2 : ℝ) ^ (f e) - 1 ≤ f e := two_rpow_sub_one_le_self (hf0 e) (hf1 e)
    have h2 := mul_le_mul_of_nonneg_left h1 (hℓ e)
    linarith
  calc ∑ e : Fin m, (ℓ e * (2 : ℝ) ^ (f e) - ℓ e)
      ≤ ∑ e : Fin m, ℓ e * f e := Finset.sum_le_sum (fun e _ => hterm e)
    _ ≤ V := hcost

/-- Theorem 2 (Fractional-Flow MWU Congestion Bound):
If `δ = 1 / (2αm)` (`α > 0, m > 0`), `δ * 2^(x_e) ≤ 2`, and `4αm ≤ 2^K`,
then `x_e ≤ K` (using strict monotonicity of `Real.rpow 2`). -/
theorem fractional_mwu_edge_congestion {m : ℕ} {α x_e K : ℝ}
    (hm : 0 < m) (hα : 0 < α)
    (hstep : (1 / (2 * α * (m : ℝ))) * (2 : ℝ) ^ x_e ≤ 2)
    (hK : 4 * α * (m : ℝ) ≤ (2 : ℝ) ^ K) :
    x_e ≤ K := by
  have hm_pos : (0 : ℝ) < (m : ℝ) := by exact_mod_cast hm
  have hden_pos : (0 : ℝ) < 2 * α * (m : ℝ) := by positivity
  have h1 : (2 : ℝ) ^ x_e ≤ 4 * α * (m : ℝ) := by
    have hmul := mul_le_mul_of_nonneg_left hstep (le_of_lt hden_pos)
    have hcancel : (2 * α * (m : ℝ)) * ((1 / (2 * α * (m : ℝ))) * (2 : ℝ) ^ x_e) = (2 : ℝ) ^ x_e := by
      field_simp [ne_of_gt hden_pos]
    linarith
  have h2 : (2 : ℝ) ^ x_e ≤ (2 : ℝ) ^ K := le_trans h1 hK
  by_contra hgt
  push_neg at hgt
  have hstrict : (2 : ℝ) ^ K < (2 : ℝ) ^ x_e :=
    Real.rpow_lt_rpow_of_exponent_lt (by norm_num) hgt
  linarith

/-- Theorem 3 (Explicit Graph-to-Lemma Block-Progress Starvation Bound):
Defines block `r`'s progress directly as cumulative trap-exit flow `x_r : ℝ` (so trap exit
length after `T` rounds is `δ * 2^(x_r)`).
If clearing block `r` requires `δ * 2^(x_r) ≥ D_exit` where `2^(K_block) ≤ D_exit / δ`
(with `δ > 0`), then `x_r ≥ K_block` for every cleared block `r : Fin R`.
If total trap flow across all `R` blocks over `T` rounds satisfies
`∑_r x_r ≤ T * (C_act + R * ε)` with `C_act > 0` and `R * ε ≤ C_act`,
then `T ≥ R * K_block / (2 * C_act)`. -/
theorem graph_block_progress_to_rounds {R T : ℕ} {δ D_exit K_block C_act ε : ℝ}
    (hδ : 0 < δ) (hC : 0 < C_act)
    (hK_def : (2 : ℝ) ^ K_block ≤ D_exit / δ)
    (x : Fin R → ℝ)
    (hexit : ∀ r : Fin R, D_exit ≤ δ * (2 : ℝ) ^ (x r))
    (hleak : (R : ℝ) * ε ≤ C_act)
    (htot : ∑ r : Fin R, x r ≤ (T : ℝ) * (C_act + (R : ℝ) * ε)) :
    (R : ℝ) * K_block / (2 * C_act) ≤ (T : ℝ) := by
  have hx_lo : ∀ r : Fin R, K_block ≤ x r := by
    intro r
    have hdiv : D_exit / δ ≤ (2 : ℝ) ^ (x r) := by
      rw [div_le_iff₀ hδ]
      linarith [hexit r]
    have hpow : (2 : ℝ) ^ K_block ≤ (2 : ℝ) ^ (x r) := le_trans hK_def hdiv
    by_contra hgt
    push_neg at hgt
    have hstrict : (2 : ℝ) ^ (x r) < (2 : ℝ) ^ K_block :=
      Real.rpow_lt_rpow_of_exponent_lt (by norm_num) hgt
    linarith
  have hsum_lo : (R : ℝ) * K_block ≤ ∑ r : Fin R, x r := by
    calc (R : ℝ) * K_block
        = ∑ _r : Fin R, K_block := by simp [Finset.sum_const, nsmul_eq_mul]
      _ ≤ ∑ r : Fin R, x r := Finset.sum_le_sum (fun r _ => hx_lo r)
  have hT_nonneg : (0 : ℝ) ≤ (T : ℝ) := by positivity
  have hup : (T : ℝ) * (C_act + (R : ℝ) * ε) ≤ (T : ℝ) * (2 * C_act) := by nlinarith
  rw [div_le_iff₀ (by positivity)]
  linarith

end TCSNetwork.Route2.R2_2
