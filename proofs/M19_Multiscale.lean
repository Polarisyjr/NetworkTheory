import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.Multiscale

theorem lifted_circulation_exact_ratio
    {g_lifted g_contract L_lifted L_contract θ : ℝ}
    (hLpos : 0 < L_lifted)
    (hLle : L_lifted ≤ L_contract)
    (hg : g_lifted = g_contract)
    (hrat : θ ≤ |g_contract| / L_contract) :
    θ ≤ |g_lifted| / L_lifted := by
  rw [hg]
  exact le_trans hrat (div_le_div_of_nonneg_left (abs_nonneg _) hLpos hLle)

theorem multiscale_unfolded_diameter_bound
    (D_hat : ℕ → ℝ) (D B : ℝ)
    (hD : 0 ≤ D) (hB : 4 * D + 2 ≤ B)
    (h0 : D_hat 0 ≤ 2 * D * B)
    (hrec : ∀ s : ℕ, D_hat (s + 1) ≤ 2 * D * B ^ (s + 2) + (2 * D + 1) * D_hat s) :
    ∀ s : ℕ, D_hat s ≤ 4 * D * B ^ (s + 1) := by
  have hB_pos : 0 < B := by linarith
  have h2D1_nonneg : 0 ≤ 2 * D + 1 := by linarith
  intro s
  induction s with
  | zero =>
    simp only [zero_add, pow_one]
    have hDB_nonneg : 0 ≤ D * B := mul_nonneg hD (le_of_lt hB_pos)
    linarith
  | succ k ih =>
    have hpow_nonneg : 0 ≤ B ^ (k + 1) := pow_nonneg (le_of_lt hB_pos) (k + 1)
    have hbranch : (2 * D + 1) * (4 * D * B ^ (k + 1)) ≤ 2 * D * B ^ (k + 2) := by
      have hpow_eq : B ^ (k + 2) = B * B ^ (k + 1) := by
        rw [pow_succ']
      rw [hpow_eq]
      have hcoef : (2 * D + 1) * (4 * D) ≤ (2 * D) * B := by nlinarith
      calc (2 * D + 1) * (4 * D * B ^ (k + 1))
          = ((2 * D + 1) * (4 * D)) * B ^ (k + 1) := by ring
        _ ≤ ((2 * D) * B) * B ^ (k + 1) := mul_le_mul_of_nonneg_right hcoef hpow_nonneg
        _ = 2 * D * (B * B ^ (k + 1)) := by ring
    have hstep := hrec k
    have hmul := mul_le_mul_of_nonneg_left ih h2D1_nonneg
    calc D_hat (k + 1)
        ≤ 2 * D * B ^ (k + 2) + (2 * D + 1) * D_hat k := hstep
      _ ≤ 2 * D * B ^ (k + 2) + (2 * D + 1) * (4 * D * B ^ (k + 1)) := by linarith
      _ ≤ 2 * D * B ^ (k + 2) + 2 * D * B ^ (k + 2) := by linarith
      _ = 4 * D * B ^ (k + 2) := by ring

theorem multiscale_union_tree_witness_load {m : ℕ}
    (c ℓ L_C : Fin m → ℝ) (sc : Fin m → ℕ) (D_hat : ℕ → ℝ) (D B : ℝ)
    (hD : 0 ≤ D) (hB : 0 ≤ B)
    (hDhat : ∀ s : ℕ, D_hat s ≤ 4 * D * B ^ (s + 1))
    (hscale : ∀ e : Fin m, B ^ (sc e) ≤ ℓ e)
    (hLC : ∀ e : Fin m, L_C e ≤ ℓ e + D_hat (sc e)) :
    ∑ e : Fin m, |c e| * L_C e ≤ (1 + 4 * D * B) * ∑ e : Fin m, ℓ e * |c e| := by
  have h4DB_nonneg : 0 ≤ 4 * D * B := by positivity
  have hpt : ∀ e : Fin m, |c e| * L_C e ≤ (1 + 4 * D * B) * (ℓ e * |c e|) := by
    intro e
    have hd : D_hat (sc e) ≤ (4 * D * B) * ℓ e := by
      calc D_hat (sc e)
          ≤ 4 * D * B ^ (sc e + 1) := hDhat (sc e)
        _ = (4 * D * B) * B ^ (sc e) := by rw [pow_succ']; ring
        _ ≤ (4 * D * B) * ℓ e := mul_le_mul_of_nonneg_left (hscale e) h4DB_nonneg
    have hlen : L_C e ≤ (1 + 4 * D * B) * ℓ e := by linarith [hLC e]
    calc |c e| * L_C e
        ≤ |c e| * ((1 + 4 * D * B) * ℓ e) := mul_le_mul_of_nonneg_left hlen (abs_nonneg _)
      _ = (1 + 4 * D * B) * (ℓ e * |c e|) := by ring
  calc ∑ e : Fin m, |c e| * L_C e
      ≤ ∑ e : Fin m, (1 + 4 * D * B) * (ℓ e * |c e|) := Finset.sum_le_sum (fun e _ => hpt e)
    _ = (1 + 4 * D * B) * ∑ e : Fin m, ℓ e * |c e| := (Finset.mul_sum _ _ _).symm

end Route1.Multiscale
