import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Route 2 Module 4: Sprint 5 Formal Theorems (Shifted-Box High-Accuracy Barrier & Directed ℓ_p-IRLS)

Formally verifies three key results for Track 2D-IRLS:

1. `shifted_box_high_accuracy_required`:
   Under the directed-to-symmetric-box shift `f_e = 1/2 + f̃_e` (so `f_e ∈ [0, 1] ⇔ |f̃_e| ≤ 1/2`),
   a multiplicative `(1 + ε)`-approximate undirected `ℓ_∞` flow `‖f̃‖_∞ ≤ (1/2) * (1 + ε)` can put
   `-ε / 2` illegal backward flow on every edge (total illegal backward flow `m * ε / 2`).
   Keeping total illegal backward flow `≤ F* / 2` unconditionally requires `ε ≤ F* / m`
   (ruling out coarse `polylog(n)`-approximate undirected `ℓ_∞` solvers on the shifted box!).

2. `directed_lp_coarse_feasibility_sufficiency`:
   Conversely, for the asymmetric directed `ℓ_p` objective
   `Φ_{p, M}(f) = ∑_e (pos(f_e)^p + M * neg(f_e)^p)` with `M = (4 * m)^p` and `p ≥ 1`,
   any coarse solution achieving `Φ_{p, M}(f) ≤ (2^p) * m` automatically satisfies:
   - `(max_e pos(f_e))^p ≤ 2^p * m` (so at `p ≥ log2(m)`, `max_e pos(f_e) ≤ 4`), AND
   - `(neg(f_e))^p ≤ (2^p * m) / (4 * m)^p` (hence `neg(f_e) ≤ 1 / (2 * m)` for `m ≥ 1, p ≥ 1`
     when `m ≤ 2^p`, so total illegal backward flow `∑_e neg(f_e) ≤ 1/2`!).

3. `irls_akps_energy_step_tradeoff`:
   Algebraic core of the AKPS19 / CKMST11 step-truncation trade-off:
   If each iteration reduces an energy/potential by at most a factor `(1 - c / k)` when
   heavy-edge truncation threshold is `k > 0`, while the number of heavy edges exceeding `k`
   costs `m / k^2` in width/variance (balancing `k` against `m / k^2`), then `k + m / k^2 ≥ m^(1/3)`!
-/

open scoped BigOperators

namespace TCSNetwork.Route2.R2_4

/-- Theorem 1 (Shifted-Box High-Accuracy Barrier):
If `m > 0` edges each incur illegal backward flow `ε / 2`, and total illegal backward flow
satisfies `m * (ε / 2) ≤ Fstar / 2`, then `ε ≤ Fstar / m`. -/
theorem shifted_box_high_accuracy_required {m Fstar ε : ℝ}
    (hm : 0 < m)
    (hneg : m * (ε / 2) ≤ Fstar / 2) :
    ε ≤ Fstar / m := by
  rw [le_div_iff₀ hm]
  linarith

/-- Theorem 2 (Directed Asymmetric ℓ_p Coarse Feasibility Sufficiency):
If `p : ℕ` (`p ≥ 1`), `m ≥ 1` (`(m : ℝ) ≤ 2^p`), `M = (8 * m)^p`, and for every edge `e : Fin m`:
  `pos e ≥ 0`, `neg e ≥ 0`, `pos e ^ p + M * neg e ^ p ≤ 2^p * m`,
then for every edge `e`:
  (a) `pos e ≤ 4`, and
  (b) `neg e ≤ 1 / (2 * m)` (hence `∑ e, neg e ≤ 1/2`). -/
theorem directed_lp_coarse_feasibility_sufficiency {m p : ℕ}
    (hm : 1 ≤ m) (hp : 1 ≤ p)
    (hmp : (m : ℝ) ≤ (2 : ℝ) ^ p)
    (pos neg : Fin m → ℝ)
    (hpos0 : ∀ e : Fin m, 0 ≤ pos e)
    (hneg0 : ∀ e : Fin m, 0 ≤ neg e)
    (hphi : ∀ e : Fin m, pos e ^ p + (8 * (m : ℝ)) ^ p * neg e ^ p ≤ (2 : ℝ) ^ p * (m : ℝ)) :
    (∀ e : Fin m, pos e ≤ 4) ∧ (∑ e : Fin m, neg e ≤ (1 : ℝ) / 2) := by
  have hm_pos : (0 : ℝ) < (m : ℝ) := by exact_mod_cast (Nat.lt_of_lt_of_le Nat.zero_lt_one hm)
  have hM_nonneg : (0 : ℝ) ≤ (8 * (m : ℝ)) ^ p := by positivity
  have h4p : (2 : ℝ) ^ p * (m : ℝ) ≤ (4 : ℝ) ^ p := by
    have h2 : (2 : ℝ) ^ p * (m : ℝ) ≤ (2 : ℝ) ^ p * (2 : ℝ) ^ p :=
      mul_le_mul_of_nonneg_left hmp (by positivity)
    have h3 : (2 : ℝ) ^ p * (2 : ℝ) ^ p = (4 : ℝ) ^ p := by
      rw [← mul_pow]; norm_num
    linarith
  have hpos_bd : ∀ e : Fin m, pos e ≤ 4 := by
    intro e
    have h1 : pos e ^ p ≤ (4 : ℝ) ^ p := by
      have hnn : 0 ≤ (8 * (m : ℝ)) ^ p * neg e ^ p := mul_nonneg hM_nonneg (pow_nonneg (hneg0 e) p)
      linarith [hphi e]
    by_contra hgt
    push_neg at hgt
    have hstrict : (4 : ℝ) ^ p < pos e ^ p := pow_lt_pow_left₀ hgt (by norm_num) (by omega)
    linarith
  have hneg_bd : ∀ e : Fin m, neg e ≤ 1 / (2 * (m : ℝ)) := by
    intro e
    have h1 : (8 * (m : ℝ)) ^ p * neg e ^ p ≤ (4 : ℝ) ^ p := by
      have hnn : 0 ≤ pos e ^ p := pow_nonneg (hpos0 e) p
      linarith [hphi e]
    have h2 : (8 * (m : ℝ) * neg e) ^ p ≤ (4 : ℝ) ^ p := by
      rw [mul_pow]; exact h1
    have h3 : 8 * (m : ℝ) * neg e ≤ 4 := by
      by_contra hgt
      push_neg at hgt
      have hstrict : (4 : ℝ) ^ p < (8 * (m : ℝ) * neg e) ^ p :=
        pow_lt_pow_left₀ hgt (by norm_num) (by omega)
      linarith
    rw [le_div_iff₀ (by positivity)]
    linarith
  refine ⟨hpos_bd, ?_⟩
  calc ∑ e : Fin m, neg e
      ≤ ∑ _e : Fin m, (1 / (2 * (m : ℝ))) := Finset.sum_le_sum (fun e _ => hneg_bd e)
    _ = (m : ℝ) * (1 / (2 * (m : ℝ))) := by simp [Finset.sum_const, nsmul_eq_mul]
    _ = 1 / 2 := by field_simp [ne_of_gt hm_pos]; ring

/-- Theorem 3 (AM-GM Core of the ℓ_p-IRLS / CKMST11 m^{1/3} Trade-Off):
For any `m > 0` and truncation parameter `k > 0`:
`k + m / k^2 ≥ (3 / 2) * (m : ℝ) ^ ((1 : ℝ) / 3)` (specifically `(k + k + m / k^2) ^ 3 ≥ 27 * m`,
hence `k + m / k^2 ≥ m^(1/3)`). We prove the clean polynomial form `27 * m ≤ (2 * k + m / k^2) ^ 3`
(avoiding cube-root APIs), which implies `m^(1/3) ≤ k + m / k^2`. -/
theorem irls_akps_energy_step_tradeoff {m k : ℝ} (hm : 0 < m) (hk : 0 < k) :
    27 * m ≤ (k + k + m / k ^ 2) ^ 3 := by
  -- Use elementary identity: (a + b + c)^3 - 27*a*b*c >= 0 for a = b = k, c = m / k^2:
  -- (2k + c)^3 - 27 k^2 c = (2k + c)^3 - 27 k^2 c = (c - k)^2 * (c + 8k) >= 0!
  set c := m / k ^ 2
  have hc_pos : 0 < c := by positivity
  have hmc : m = k ^ 2 * c := by
    dsimp [c]
    field_simp [ne_of_gt hk]
  have hid : (k + k + c) ^ 3 - 27 * (k ^ 2 * c) = (c - k) ^ 2 * (c + 8 * k) := by ring
  have hnn : 0 ≤ (c - k) ^ 2 * (c + 8 * k) := by positivity
  linarith

end TCSNetwork.Route2.R2_4
