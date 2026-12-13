import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.Correction

theorem l1_bound_from_adjoint_estimate {m : ℕ}
    (r_norm p_adj w_tilde : Fin m → ℝ) (κ_R : ℝ)
    (hrel : ∀ e : Fin m, w_tilde e = -r_norm e + p_adj e)
    (hop : ∑ e : Fin m, |p_adj e| ≤ κ_R * ∑ e : Fin m, |r_norm e|) :
    ∑ e : Fin m, |w_tilde e| ≤ (1 + κ_R) * ∑ e : Fin m, |r_norm e| := by
  have htri : ∑ e : Fin m, |w_tilde e|
      ≤ ∑ e : Fin m, (|r_norm e| + |p_adj e|) := by
    apply Finset.sum_le_sum
    intro e _
    rw [hrel e]
    calc |-r_norm e + p_adj e| ≤ |-r_norm e| + |p_adj e| := abs_add_le _ _
      _ = |r_norm e| + |p_adj e| := by rw [abs_neg]
  rw [Finset.sum_add_distrib] at htri
  linarith

theorem laminar_cut_matrix_unit_row_sum {m : ℕ}
    (S : Finset (Fin m)) (ℓ : Fin m → ℝ)
    (hS : S.Nonempty) (hℓ : ∀ e ∈ S, 0 < ℓ e) :
    let cap := ∑ e ∈ S, (1 / ℓ e)
    ∑ e ∈ S, |(1 / cap) * (1 / ℓ e)| = 1 := by
  intro cap
  have hcap_pos : 0 < cap :=
    Finset.sum_pos (fun e he => one_div_pos.mpr (hℓ e he)) hS
  have hne : cap ≠ 0 := ne_of_gt hcap_pos
  calc ∑ e ∈ S, |(1 / cap) * (1 / ℓ e)|
      = ∑ e ∈ S, (1 / cap) * (1 / ℓ e) := by
          apply Finset.sum_congr rfl
          intro e he
          exact abs_of_pos (mul_pos (one_div_pos.mpr hcap_pos) (one_div_pos.mpr (hℓ e he)))
    _ = (1 / cap) * ∑ e ∈ S, (1 / ℓ e) := (Finset.mul_sum _ _ _).symm
    _ = (1 / cap) * cap := rfl
    _ = 1 := by field_simp [hne]

theorem box_and_score_after_correction {m : ℕ}
    (w_tilde y_hat f_fix : Fin m → ℝ) (OPT_L ρ : ℝ)
    (hρ : 0 ≤ ρ) (hOPT_nn : 0 ≤ OPT_L)
    (hOPT_le : OPT_L ≤ ∑ e : Fin m, |w_tilde e|)
    (hy_inf : ∀ e : Fin m, |y_hat e| ≤ 1)
    (hf_inf : ∀ e : Fin m, |f_fix e| ≤ ρ)
    (hpen : (3 / 4 : ℝ) * OPT_L ≤ (∑ e : Fin m, w_tilde e * y_hat e)
              - 2 * (∑ e : Fin m, |w_tilde e|) * ρ) :
    let y_exact := fun e => (y_hat e - f_fix e) / (1 + ρ)
    (∀ e : Fin m, |y_exact e| ≤ 1) ∧
    (3 / 4 : ℝ) * OPT_L ≤ ∑ e : Fin m, w_tilde e * y_exact e := by
  intro y_exact
  have h1p : 0 < 1 + ρ := by linarith
  constructor
  · intro e
    simp only [y_exact]
    rw [abs_div, abs_of_pos h1p, div_le_one h1p]
    calc |y_hat e - f_fix e| ≤ |y_hat e| + |f_fix e| := abs_sub _ _
      _ ≤ 1 + ρ := add_le_add (hy_inf e) (hf_inf e)
  ·
    have hfix_dot : ∑ e : Fin m, w_tilde e * f_fix e ≤ (∑ e : Fin m, |w_tilde e|) * ρ := by
      calc ∑ e : Fin m, w_tilde e * f_fix e
          ≤ ∑ e : Fin m, |w_tilde e * f_fix e| := Finset.sum_le_sum (fun e _ => le_abs_self _)
        _ = ∑ e : Fin m, |w_tilde e| * |f_fix e| :=
              Finset.sum_congr rfl (fun e _ => abs_mul _ _)
        _ ≤ ∑ e : Fin m, |w_tilde e| * ρ := by
              apply Finset.sum_le_sum; intro e _
              exact mul_le_mul_of_nonneg_left (hf_inf e) (abs_nonneg _)
        _ = (∑ e : Fin m, |w_tilde e|) * ρ := (Finset.sum_mul _ _ _).symm

    have hnum : (3 / 4 : ℝ) * OPT_L * (1 + ρ)
        ≤ ∑ e : Fin m, w_tilde e * (y_hat e - f_fix e) := by
      have hsplit : ∑ e : Fin m, w_tilde e * (y_hat e - f_fix e)
          = (∑ e : Fin m, w_tilde e * y_hat e) - (∑ e : Fin m, w_tilde e * f_fix e) := by
        rw [← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl; intro e _; ring
      rw [hsplit]
      have hW_rho : (3 / 4 : ℝ) * OPT_L * ρ ≤ (∑ e : Fin m, |w_tilde e|) * ρ := by
        have h1 : (3 / 4 : ℝ) * OPT_L ≤ ∑ e : Fin m, |w_tilde e| := by linarith
        exact mul_le_mul_of_nonneg_right h1 hρ
      linarith
    have hrew : ∑ e : Fin m, w_tilde e * y_exact e
        = (∑ e : Fin m, w_tilde e * (y_hat e - f_fix e)) / (1 + ρ) := by
      simp only [y_exact, Finset.sum_div]
      apply Finset.sum_congr rfl; intro e _; ring
    rw [hrew, le_div_iff₀ h1p]
    exact hnum

end Route1.Correction
