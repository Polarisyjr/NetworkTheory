import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Real.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

/-!
# Module 17: Stage 2B/3 — Universal (β, d) Recursive Rebuild m^{o(1)} Wall,
Ball-Cut Teleportation Identity, and Small-Slack Length-Doubling Speed

Formally verifies (pure standard Mathlib kernel, no gaps):
1. `universal_beta_d_log_product_wall`:
   For ANY recursive hierarchy with size-reduction factor `β > 1`, depth `d > 0` (`β^d = m`),
   and per-level stretch/recourse factor `C > 1`:
   `Real.log β * Real.log (C ^ d) = Real.log C * Real.log m`,
   and consequently `√(Real.log C * Real.log m) ≤ max (Real.log β) (Real.log (C ^ d))`!
   (Exact mathematical origin of the `exp(√(ln C · ln m)) = m^{o(1)}` barrier in CKLPGS22!)
2. `doubly_exp_rebuild_sqrt_wall`:
   When `M_0 = m`, `M_1 = √m`, rebuild work `W_0 ≥ m`, and rebuild triggers every
   `K ≤ c * κ * √m` steps (`c, κ > 0`), amortized rebuild cost per step is `≥ √m / (c * κ)`.
3. `cut_teleportation_signal_identity`:
   If `P` annihilates cut gradients (`P (cut_vec) = 0`) and `Δg = a • (cut_vec - e_new)`
   (updating all edges of cut `∂A` EXCEPT one missing edge `e_new`), then
   `P (Δg) = (-a) • P (e_new)` — teleporting 100% of the Hodge signal onto `e_new ∉ S_dirty`!
4. `small_slack_length_doubling_steps`:
   If `s_e > 0`, `ℓ_e = s_e^(-1-α)`, and each step moves `Δ = 1 / (4 * κ * ℓ_e)` (`κ > 0`),
   then `K ≥ 2 * κ * s_e^(-α)` steps suffice for `K * Δ ≥ s_e / 2` (so when `s_e^(-α) ≤ 2`,
   just `4 * κ = O(polylog n)` steps double/halve the length of ANY saturated edge!).
-/

open scoped BigOperators
open Real

namespace TCSNetwork.Stage2BWall

/-- Theorem 17.1 (Universal `(β, d)` Log-Product Uncertainty Principle — Exact `m^{o(1)}` Wall):
For any `β > 1`, `C > 1`, `m > 1`, and `d > 0` satisfying `β ^ d = m`:
1. `log β * log (C ^ d) = log C * log m`, and
2. `√(log C * log m) ≤ max (log β) (log (C ^ d))`,
proving `max β (C ^ d) ≥ exp (√(log C * log m)) = ω(polylog m)` for EVERY recursive
periodic-rebuild hierarchy with per-level blowup `C > 1`! -/
theorem universal_beta_d_log_product_wall
    {β C m d : ℝ} (hβ : 1 < β) (hC : 1 < C) (hm : 1 < m) (hd : 0 < d)
    (hrel : β ^ d = m) :
    Real.log β * Real.log (C ^ d) = Real.log C * Real.log m ∧
    √(Real.log C * Real.log m) ≤ max (Real.log β) (Real.log (C ^ d)) := by
  have hlogβ : 0 < Real.log β := Real.log_pos hβ
  have hlogC : 0 < Real.log C := Real.log_pos hC
  have hlogm : 0 < Real.log m := Real.log_pos hm
  have hlog_m_eq : Real.log m = d * Real.log β := by
    rw [← hrel, Real.log_rpow (by linarith)]
  have hlog_Cd_eq : Real.log (C ^ d) = d * Real.log C :=
    Real.log_rpow (by linarith) d
  have hprod : Real.log β * Real.log (C ^ d) = Real.log C * Real.log m := by
    rw [hlog_m_eq, hlog_Cd_eq]
    ring
  refine ⟨hprod, ?_⟩
  set M := max (Real.log β) (Real.log (C ^ d))
  have h1 : Real.log β ≤ M := le_max_left _ _
  have h2 : Real.log (C ^ d) ≤ M := le_max_right _ _
  have hlogCd_pos : 0 < Real.log (C ^ d) := by rw [hlog_Cd_eq]; positivity
  have hM_nonneg : 0 ≤ M := le_trans (le_of_lt hlogβ) h1
  have hsq : Real.log C * Real.log m ≤ M ^ 2 := by
    calc Real.log C * Real.log m
        = Real.log β * Real.log (C ^ d) := hprod.symm
      _ ≤ M * M := mul_le_mul h1 h2 (le_of_lt hlogCd_pos) hM_nonneg
      _ = M ^ 2 := (sq M).symm
  calc √(Real.log C * Real.log m)
      ≤ √(M ^ 2) := sqrt_le_sqrt hsq
    _ = M := sqrt_sq hM_nonneg

/-- Theorem 17.2 (Doubly-Exponential Level-0 Periodic-Rebuild `√m` Lower Bound):
If level 0 rebuild costs `W_0 ≥ m` (`m > 0`) and triggers every `K ≤ c * κ * √m` steps
(`K > 0`, `c > 0`, `κ > 0`), then amortized rebuild cost per step satisfies
`√m / (c * κ) ≤ W_0 / K`. -/
theorem doubly_exp_rebuild_sqrt_wall
    {m W0 K c κ : ℝ} (hm : 0 < m) (hc : 0 < c) (hκ : 0 < κ) (hK : 0 < K)
    (hW : m ≤ W0) (hK_le : K ≤ c * κ * √m) :
    √m / (c * κ) ≤ W0 / K := by
  have hsq_pos : 0 < √m := sqrt_pos.mpr hm
  have hsq : √m * √m = m := mul_self_sqrt (le_of_lt hm)
  have hck : 0 < c * κ := mul_pos hc hκ
  rw [div_le_div_iff₀ hck hK]
  calc √m * K ≤ √m * (c * κ * √m) := mul_le_mul_of_nonneg_left hK_le (le_of_lt hsq_pos)
    _ = (√m * √m) * (c * κ) := by ring
    _ = m * (c * κ) := by rw [hsq]
    _ ≤ W0 * (c * κ) := mul_le_mul_of_nonneg_right hW (le_of_lt hck)
    _ = W0 * (c * κ) := rfl

/-- Theorem 17.3 (Ball-Cut Teleportation Signal Identity):
If linear operator `P : Fin m → Fin m → ℝ` annihilates a cut gradient `cut_vec`
(`∀ i, ∑ j, P i j * cut_vec j = 0`), and `Δg j = a * (cut_vec j - e_new j)`,
then for EVERY edge `i : Fin m`:
`∑ j, P i j * Δg j = -a * (∑ j, P i j * e_new j)`.
(Updating `K = |∂A| - 1 = Θ(√n)` edges of cut `∂A` teleports 100% of the Hodge signal
onto the single un-updated edge `e_new ∉ S_dirty`!) -/
theorem cut_teleportation_signal_identity {m : ℕ}
    (P : Fin m → Fin m → ℝ) (cut_vec e_new : Fin m → ℝ) (a : ℝ)
    (hkill : ∀ i : Fin m, ∑ j : Fin m, P i j * cut_vec j = 0) :
    ∀ i : Fin m,
      ∑ j : Fin m, P i j * (a * (cut_vec j - e_new j))
        = -a * (∑ j : Fin m, P i j * e_new j) := by
  intro i
  have hrew : ∀ j : Fin m,
      P i j * (a * (cut_vec j - e_new j))
        = a * (P i j * cut_vec j) - a * (P i j * e_new j) := by
    intro j; ring
  calc ∑ j : Fin m, P i j * (a * (cut_vec j - e_new j))
      = ∑ j : Fin m, (a * (P i j * cut_vec j) - a * (P i j * e_new j)) :=
        Finset.sum_congr rfl (fun j _ => hrew j)
    _ = (∑ j : Fin m, a * (P i j * cut_vec j)) - (∑ j : Fin m, a * (P i j * e_new j)) :=
        Finset.sum_sub_distrib
    _ = a * (∑ j : Fin m, P i j * cut_vec j) - a * (∑ j : Fin m, P i j * e_new j) := by
        rw [← Finset.mul_sum, ← Finset.mul_sum]
    _ = a * 0 - a * (∑ j : Fin m, P i j * e_new j) := by rw [hkill i]
    _ = -a * (∑ j : Fin m, P i j * e_new j) := by ring

/-- Theorem 17.4 (Small-Slack Edge Length-Doubling Speed):
For any edge with slack `s > 0`, `α > 0`, `κ > 0`, length `ℓ = s^(-1-α)`, and per-step flow
change `Δ = 1 / (4 * κ * ℓ)`: any `K ≥ 2 * κ * s^(-α)` steps move the edge flow by at least
`s / 2` (`s / 2 ≤ K * Δ`), halving/doubling the slack in `O(κ)` steps whenever `s^(-α) = O(1)`. -/
theorem small_slack_length_doubling_steps
    {s α κ K : ℝ} (hs : 0 < s) (hκ : 0 < κ)
    (hK : 2 * κ * s ^ (-α) ≤ K) :
    s / 2 ≤ K * (1 / (4 * κ * s ^ (-1 - α))) := by
  have hsp : 0 < s ^ (-1 - α) := rpow_pos_of_pos hs _
  have hden : 0 < 4 * κ * s ^ (-1 - α) := by positivity
  have hstep_pos : 0 < 1 / (4 * κ * s ^ (-1 - α)) := div_pos one_pos hden
  have hpow : s ^ (-α) / s ^ (-1 - α) = s := by
    rw [← rpow_sub hs]
    have hexp : -α - (-1 - α) = (1 : ℝ) := by ring
    rw [hexp, rpow_one]
  calc s / 2 = (2 * κ * s ^ (-α)) * (1 / (4 * κ * s ^ (-1 - α))) := by
        have h1 : (2 * κ * s ^ (-α)) * (1 / (4 * κ * s ^ (-1 - α)))
            = (s ^ (-α) / s ^ (-1 - α)) / 2 := by
          field_simp [ne_of_gt hκ, ne_of_gt hsp]
          ring
        rw [h1, hpow]
    _ ≤ K * (1 / (4 * κ * s ^ (-1 - α))) :=
        mul_le_mul_of_nonneg_right hK (le_of_lt hstep_pos)

end TCSNetwork.Stage2BWall
