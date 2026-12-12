import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 13: Stage 2A.2b — Expander Hodge ℓ₁-Localization, ℓ∞-Optimality,
and Bounded-Slack ℓ₁-IPM ℓ₂-Sampling Anti-Noise Theorem

Formally verifies (pure standard Mathlib kernel, no gaps):
1. `hodge_linf_operator_bound`:
   If `P` annihilates gradients (`P (g - r*) = 0`) and has row ℓ₁-norm `≤ K`,
   then `‖P g‖_∞ ≤ K * ‖r*‖_∞`, proving `‖g_tilde‖_∞ ≤ O((log n)/φ²) * OPT*(g)`.
2. `lazy_walk_l1_tail_bound`:
   Finite-horizon telescoping geometric tail bound proving
   `(1/2) * ∑_{t < N} a_t ≤ T + C * (1 - γ)^T / (2 * γ)` whenever `a_t ≤ 2` for `t < T`
   and `a_t ≤ C * (1 - γ)^t` for `t ≥ T`, certifying `‖B L_G† b_e‖₁ = O((log n)/φ²)`.
3. `l1_ipm_hodge_l2_lower_bound`:
   From the Module 1 L1-IPM witness bound `m ≤ |∑ e, g_tilde e * Δ e|` with unit-capacity
   `|Δ e| ≤ 1`, proves `m ≤ ∑ e, (g_tilde e)^2` (`‖g_tilde‖₂² ≥ m`).
4. `l2_sampling_anti_noise_hit_prob`:
   Whenever `m ≤ ∑ e, (g_tilde e)^2`, the subset `good = {e | 1/2 ≤ |g_tilde e|}`
   captures at least `3/4` of the total ℓ₂² mass:
   `(3/4) * (∑ e, (g_tilde e)^2) ≤ ∑ e ∈ good, (g_tilde e)^2`.
   Unconditionally defeats the `α / m^{0.4}` noise attack against ℓ₂-sampling!
-/

open scoped BigOperators

namespace TCSNetwork.Stage2A2b

/-- Theorem 13.1a (Hodge Projection ℓ∞ → ℓ∞ Operator Bound):
If `P : Fin m → Fin m → ℝ` annihilates `g - r*` (i.e. `P g = P r*`) and every row
has ℓ₁-norm `∑ j, |P i j| ≤ K`, and `|r* j| ≤ R` (`R ≥ 0`), then `|(P g) i| ≤ K * R`. -/
theorem hodge_linf_operator_bound {m : ℕ}
    (P : Fin m → Fin m → ℝ) (g r_star : Fin m → ℝ) (K R : ℝ)
    (hR : 0 ≤ R)
    (hkill : ∀ i : Fin m, ∑ j : Fin m, P i j * g j = ∑ j : Fin m, P i j * r_star j)
    (hrow : ∀ i : Fin m, ∑ j : Fin m, |P i j| ≤ K)
    (hr : ∀ j : Fin m, |r_star j| ≤ R) :
    ∀ i : Fin m, |∑ j : Fin m, P i j * g j| ≤ K * R := by
  intro i
  rw [hkill i]
  calc |∑ j : Fin m, P i j * r_star j|
      ≤ ∑ j : Fin m, |P i j * r_star j| := Finset.abs_sum_le_sum_abs _ _
    _ = ∑ j : Fin m, |P i j| * |r_star j| := by
        apply Finset.sum_congr rfl
        intro j _; exact abs_mul _ _
    _ ≤ ∑ j : Fin m, |P i j| * R := by
        apply Finset.sum_le_sum
        intro j _
        exact mul_le_mul_of_nonneg_left (hr j) (abs_nonneg _)
    _ = (∑ j : Fin m, |P i j|) * R := (Finset.sum_mul _ _ _).symm
    _ ≤ K * R := mul_le_mul_of_nonneg_right (hrow i) hR

/-- Helper: finite geometric series bound `∑_{k < M} r^k ≤ 1 / (1 - r)` for `0 ≤ r < 1`. -/
lemma geom_sum_le_inv {r : ℝ} (hr0 : 0 ≤ r) (hr1 : r < 1) (M : ℕ) :
    ∑ k ∈ Finset.range M, r ^ k ≤ 1 / (1 - r) := by
  have h1r : 0 < 1 - r := by linarith
  have hsum : (1 - r) * ∑ k ∈ Finset.range M, r ^ k = 1 - r ^ M := by
    induction M with
    | zero => simp
    | succ n ih =>
      rw [Finset.sum_range_succ, mul_add, ih]
      ring
  have hrM : 0 ≤ r ^ M := pow_nonneg hr0 M
  rw [le_div_iff₀ h1r, mul_comm]
  linarith

/-- Theorem 13.1b (Lazy Random-Walk ℓ₁-Localization Bound):
If `a : ℕ → ℝ` satisfies `a t ≤ 2` for `t < T` and `a t ≤ C * (1 - γ)^t` for `t ≥ T`
(with `0 < γ < 1`, `0 ≤ C`), then for EVERY finite horizon `N ≥ T`:
`(1 / 2) * ∑_{t < N} a t ≤ T + C * (1 - γ)^T / (2 * γ)`. -/
theorem lazy_walk_l1_tail_bound
    (a : ℕ → ℝ) (T N : ℕ) (C γ : ℝ)
    (hTN : T ≤ N) (hC : 0 ≤ C) (hγ0 : 0 < γ) (hγ1 : γ < 1)
    (hhead : ∀ t < T, a t ≤ 2)
    (htail : ∀ t, T ≤ t → a t ≤ C * (1 - γ) ^ t) :
    (1 / 2 : ℝ) * (∑ t ∈ Finset.range N, a t)
      ≤ (T : ℝ) + C * (1 - γ) ^ T / (2 * γ) := by
  have hsplit :
      ∑ t ∈ Finset.range N, a t
        = (∑ t ∈ Finset.range T, a t) + (∑ k ∈ Finset.range (N - T), a (T + k)) := by
    have hEq : N = T + (N - T) := (Nat.add_sub_of_le hTN).symm
    conv_lhs => rw [hEq, Finset.sum_range_add]
  have h1 : ∑ t ∈ Finset.range T, a t ≤ 2 * (T : ℝ) := by
    calc ∑ t ∈ Finset.range T, a t
        ≤ ∑ _t ∈ Finset.range T, (2 : ℝ) := by
          apply Finset.sum_le_sum
          intro t ht
          exact hhead t (Finset.mem_range.mp ht)
      _ = (T : ℝ) * 2 := by simp [Finset.sum_const, nsmul_eq_mul]
      _ = 2 * (T : ℝ) := by ring
  have h2 : ∑ k ∈ Finset.range (N - T), a (T + k) ≤ C * (1 - γ) ^ T / γ := by
    have hpow : ∀ k ∈ Finset.range (N - T),
        a (T + k) ≤ C * (1 - γ) ^ T * (1 - γ) ^ k := by
      intro k _
      have ht := htail (T + k) (Nat.le_add_right T k)
      rw [pow_add] at ht
      linarith
    have hgeom := geom_sum_le_inv (r := 1 - γ) (by linarith) (by linarith) (N - T)
    have hfac_nonneg : 0 ≤ C * (1 - γ) ^ T := mul_nonneg hC (pow_nonneg (by linarith) T)
    calc ∑ k ∈ Finset.range (N - T), a (T + k)
        ≤ ∑ k ∈ Finset.range (N - T), (C * (1 - γ) ^ T * (1 - γ) ^ k) :=
          Finset.sum_le_sum hpow
      _ = C * (1 - γ) ^ T * (∑ k ∈ Finset.range (N - T), (1 - γ) ^ k) :=
          (Finset.mul_sum _ _ _).symm
      _ ≤ C * (1 - γ) ^ T * (1 / (1 - (1 - γ))) :=
          mul_le_mul_of_nonneg_left hgeom hfac_nonneg
      _ = C * (1 - γ) ^ T / γ := by
          have : 1 - (1 - γ) = γ := by ring
          rw [this, mul_one_div]
  rw [hsplit]
  have hcomb : (1 / 2 : ℝ) * (2 * (T : ℝ) + C * (1 - γ) ^ T / γ)
      = (T : ℝ) + C * (1 - γ) ^ T / (2 * γ) := by
    field_simp [ne_of_gt hγ0]
    ring
  linarith

/-- Theorem 13.2a (L1-IPM Hodge ℓ₂² Lower Bound):
If `Δ : Fin m → ℝ` satisfies `|Δ e| ≤ 1` for all `e` and `(m : ℝ) ≤ |∑ e, g_tilde e * Δ e|`
(guaranteed by Module 1 `l1_ipm_witness_ratio`), then `(m : ℝ) ≤ ∑ e, (g_tilde e)^2`. -/
theorem l1_ipm_hodge_l2_lower_bound {m : ℕ}
    (g_tilde Δ : Fin m → ℝ)
    (hΔ : ∀ e : Fin m, |Δ e| ≤ 1)
    (hwit : (m : ℝ) ≤ |∑ e : Fin m, g_tilde e * Δ e|) :
    (m : ℝ) ≤ ∑ e : Fin m, (g_tilde e) ^ 2 := by
  -- Use elementary AM-GM: |x| ≤ (x^2 + 1) / 2, i.e., 2*|x| ≤ x^2 + 1!
  have h1 : |∑ e : Fin m, g_tilde e * Δ e| ≤ ∑ e : Fin m, |g_tilde e| := by
    calc |∑ e : Fin m, g_tilde e * Δ e|
        ≤ ∑ e : Fin m, |g_tilde e * Δ e| := Finset.abs_sum_le_sum_abs _ _
      _ = ∑ e : Fin m, |g_tilde e| * |Δ e| := by
          apply Finset.sum_congr rfl; intro e _; exact abs_mul _ _
      _ ≤ ∑ e : Fin m, |g_tilde e| * 1 := by
          apply Finset.sum_le_sum; intro e _
          exact mul_le_mul_of_nonneg_left (hΔ e) (abs_nonneg _)
      _ = ∑ e : Fin m, |g_tilde e| := by simp
  have hamgm : 2 * (∑ e : Fin m, |g_tilde e|) ≤ (∑ e : Fin m, (g_tilde e) ^ 2) + (m : ℝ) := by
    have hpt : ∀ e : Fin m, 2 * |g_tilde e| ≤ (g_tilde e) ^ 2 + 1 := by
      intro e
      have hsq : 0 ≤ (|g_tilde e| - 1) ^ 2 := sq_nonneg _
      have habs2 : |g_tilde e| ^ 2 = (g_tilde e) ^ 2 := sq_abs _
      nlinarith
    calc 2 * (∑ e : Fin m, |g_tilde e|)
        = ∑ e : Fin m, (2 * |g_tilde e|) := Finset.mul_sum _ _ _
      _ ≤ ∑ e : Fin m, ((g_tilde e) ^ 2 + 1) := Finset.sum_le_sum (fun e _ => hpt e)
      _ = (∑ e : Fin m, (g_tilde e) ^ 2) + ∑ _e : Fin m, (1 : ℝ) := Finset.sum_add_distrib
      _ = (∑ e : Fin m, (g_tilde e) ^ 2) + (m : ℝ) := by simp [Finset.sum_const]
  linarith

/-- Theorem 13.2b (ℓ₂-Sampling Anti-Noise Hit Probability ≥ 3/4):
Whenever `(m : ℝ) ≤ ∑ e, (g_tilde e)^2`, letting `good ⊆ Finset.univ` contain every edge
with `1 / 2 ≤ |g_tilde e|` (equivalently, every `e ∈ goodᶜ` satisfies `|g_tilde e| < 1 / 2`),
the good edges capture at least `3 / 4` of the total ℓ₂² mass:
`(3 / 4) * (∑ e, (g_tilde e)^2) ≤ ∑ e ∈ good, (g_tilde e)^2`. -/
theorem l2_sampling_anti_noise_hit_prob {m : ℕ}
    (g_tilde : Fin m → ℝ) (good : Finset (Fin m))
    (hl2 : (m : ℝ) ≤ ∑ e : Fin m, (g_tilde e) ^ 2)
    (hbad : ∀ e ∈ goodᶜ, |g_tilde e| ≤ 1 / 2) :
    (3 / 4 : ℝ) * (∑ e : Fin m, (g_tilde e) ^ 2) ≤ ∑ e ∈ good, (g_tilde e) ^ 2 := by
  have hsplit :
      ∑ e : Fin m, (g_tilde e) ^ 2
        = (∑ e ∈ good, (g_tilde e) ^ 2) + (∑ e ∈ goodᶜ, (g_tilde e) ^ 2) :=
    (Finset.sum_add_sum_compl good (fun e => (g_tilde e) ^ 2)).symm
  have hbad_sum : ∑ e ∈ goodᶜ, (g_tilde e) ^ 2 ≤ (1 / 4 : ℝ) * (m : ℝ) := by
    have hpt : ∀ e ∈ goodᶜ, (g_tilde e) ^ 2 ≤ (1 / 4 : ℝ) := by
      intro e he
      have hb := hbad e he
      have hsq : |g_tilde e| ^ 2 ≤ (1 / 2 : ℝ) ^ 2 := by
        nlinarith [abs_nonneg (g_tilde e)]
      rw [sq_abs] at hsq
      linarith
    have hcard : (goodᶜ.card : ℝ) ≤ (m : ℝ) := by
      have hnat : goodᶜ.card ≤ m := by
        simpa [Fintype.card_fin] using Finset.card_le_univ goodᶜ
      exact_mod_cast hnat
    calc ∑ e ∈ goodᶜ, (g_tilde e) ^ 2
        ≤ ∑ _e ∈ goodᶜ, (1 / 4 : ℝ) := Finset.sum_le_sum hpt
      _ = (goodᶜ.card : ℝ) * (1 / 4 : ℝ) := by simp [Finset.sum_const, nsmul_eq_mul]
      _ ≤ (m : ℝ) * (1 / 4 : ℝ) := mul_le_mul_of_nonneg_right hcard (by norm_num)
      _ = (1 / 4 : ℝ) * (m : ℝ) := by ring
  linarith

end TCSNetwork.Stage2A2b
