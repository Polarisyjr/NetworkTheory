import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.Truncation

theorem capped_mass_and_signal {K m : ℕ}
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

theorem threshold_quadratic_estimate {m : ℕ}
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

end Route1.Truncation
