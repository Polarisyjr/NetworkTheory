import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.Ray

theorem energy_from_ray_optimality {m : ℕ}
    (v y : Fin m → ℝ) (α : ℝ)
    (hα : 0 < α)
    (hopt : ∀ lam : ℝ, 0 ≤ lam → lam ≤ 1 →
      lam * (∑ e : Fin m, v e * y e) - 2 * α * lam ^ 2 * (∑ e : Fin m, (y e) ^ 2) ≤
      (∑ e : Fin m, v e * y e) - 2 * α * (∑ e : Fin m, (y e) ^ 2)) :
    let S := ∑ e : Fin m, v e * y e
    let E := ∑ e : Fin m, (y e) ^ 2
    let A := Finset.univ.filter (fun e : Fin m => (1 / 4 : ℝ) ≤ |y e|)
    4 * α * E ≤ S ∧ 2 * α * E ≤ S - 2 * α * E ∧ (α / 8) * (A.card : ℝ) ≤ S - 2 * α * E := by
  intro S E A
  have hE_nn : 0 ≤ E := Finset.sum_nonneg (fun e _ => sq_nonneg (y e))
  have h4aE_le_S : 4 * α * E ≤ S := by
    by_contra hlt
    push_neg at hlt

    have hE_pos : 0 < E := by
      by_contra hE0
      push_neg at hE0
      have hEeq : E = 0 := le_antisymm hE0 hE_nn

      have hy0 : ∀ e : Fin m, y e = 0 := by
        intro e
        have hsq0 : (y e) ^ 2 ≤ 0 := by
          have hle : (y e) ^ 2 ≤ ∑ i : Fin m, (y i) ^ 2 :=
            Finset.single_le_sum (fun i _ => sq_nonneg (y i)) (Finset.mem_univ e)
          linarith
        exact sq_eq_zero_iff.mp (le_antisymm hsq0 (sq_nonneg _))
      have hS0 : S = 0 := Finset.sum_eq_zero (fun e _ => by rw [hy0 e, mul_zero])
      rw [hS0, hEeq] at hlt
      linarith

    let ε := min (1 / 2 : ℝ) ((4 * α * E - S) / (4 * α * E))
    have h4aE_pos : 0 < 4 * α * E := by positivity
    have hε_pos : 0 < ε := lt_min (by norm_num) (div_pos (by linarith) h4aE_pos)
    have hε_le1 : ε ≤ 1 / 2 := min_le_left _ _
    have hε_le2 : ε ≤ (4 * α * E - S) / (4 * α * E) := min_le_right _ _
    have hlam_lo : 0 ≤ 1 - ε := by linarith
    have hlam_hi : 1 - ε ≤ 1 := by linarith
    have hbound := hopt (1 - ε) hlam_lo hlam_hi

    have hmul : 4 * α * E * ε ≤ 4 * α * E - S := by
      have := (le_div_iff₀ h4aE_pos).mp hε_le2
      linarith
    have hdiff : ((1 - ε) * S - 2 * α * (1 - ε) ^ 2 * E) - (S - 2 * α * E) =
        ε * (4 * α * E - S - 2 * α * E * ε) := by ring
    have hpos_rhs : 0 < ε * (4 * α * E - S - 2 * α * E * ε) := by
      apply mul_pos hε_pos
      linarith
    linarith
  have h2aE : 2 * α * E ≤ S - 2 * α * E := by linarith
  have hA_le_E : (1 / 16 : ℝ) * (A.card : ℝ) ≤ E := by
    have hsumA : ∑ _e ∈ A, (1 / 16 : ℝ) ≤ ∑ e ∈ A, (y e) ^ 2 := by
      apply Finset.sum_le_sum
      intro e he
      have hge : (1 / 4 : ℝ) ≤ |y e| := (Finset.mem_filter.mp he).2
      have hsq : (1 / 4 : ℝ) ^ 2 ≤ |y e| ^ 2 := by nlinarith
      rw [sq_abs] at hsq
      linarith
    have hsub : ∑ e ∈ A, (y e) ^ 2 ≤ ∑ e : Fin m, (y e) ^ 2 :=
      Finset.sum_le_univ_sum_of_nonneg (fun e => sq_nonneg (y e))
    have hcard : ∑ _e ∈ A, (1 / 16 : ℝ) = (1 / 16 : ℝ) * (A.card : ℝ) := by
      rw [Finset.sum_const, nsmul_eq_mul]; ring
    linarith
  refine ⟨h4aE_le_S, h2aE, ?_⟩
  nlinarith

theorem quadratic_score_after_correction {m : ℕ}
    (v_tilde y_hat r : Fin m → ℝ) (α ρ : ℝ)
    (hα : 0 < α) (hρ : 0 < ρ)
    (hy : ∀ e : Fin m, |y_hat e| ≤ 1 / 4)
    (hr : ∀ e : Fin m, |r e| ≤ ρ / 4) :
    let y_ex : Fin m → ℝ := fun e => (y_hat e - r e) / (1 + ρ)
    (∀ e : Fin m, |y_ex e| ≤ 1 / 4) ∧
    ((1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * y_hat e - 2 * α * ∑ e : Fin m, (y_hat e) ^ 2)
      - (ρ / (4 * (1 + ρ))) * (∑ e : Fin m, |v_tilde e|)
      - (2 * α / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2)
      ≤ ∑ e : Fin m, v_tilde e * y_ex e - 2 * α * ∑ e : Fin m, (y_ex e) ^ 2) := by
  intro y_ex
  have h1ρ : 0 < 1 + ρ := by linarith
  constructor
  · intro e
    simp only [y_ex]
    rw [abs_div, abs_of_pos h1ρ, div_le_iff₀ h1ρ]
    calc |y_hat e - r e|
        ≤ |y_hat e| + |r e| := abs_sub _ _
      _ ≤ 1 / 4 + ρ / 4 := add_le_add (hy e) (hr e)
      _ = (1 / 4) * (1 + ρ) := by ring
  ·
    have hlin : (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * y_hat e)
        - (ρ / (4 * (1 + ρ))) * (∑ e : Fin m, |v_tilde e|)
        ≤ ∑ e : Fin m, v_tilde e * y_ex e := by
      have hrew_ex : ∑ e : Fin m, v_tilde e * y_ex e =
          (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * y_hat e) -
          (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * r e) := by
        rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl; intro e _
        simp only [y_ex]; field_simp [ne_of_gt h1ρ]; ring
      have herr : ∑ e : Fin m, v_tilde e * r e ≤ (ρ / 4) * ∑ e : Fin m, |v_tilde e| := by
        calc ∑ e : Fin m, v_tilde e * r e
            ≤ ∑ e : Fin m, |v_tilde e * r e| := Finset.sum_le_sum (fun e _ => le_abs_self _)
          _ = ∑ e : Fin m, |v_tilde e| * |r e| := Finset.sum_congr rfl (fun e _ => abs_mul _ _)
          _ ≤ ∑ e : Fin m, |v_tilde e| * (ρ / 4) := by
                apply Finset.sum_le_sum; intro e _
                exact mul_le_mul_of_nonneg_left (hr e) (abs_nonneg _)
          _ = (ρ / 4) * ∑ e : Fin m, |v_tilde e| := by
                rw [Finset.mul_sum]; exact Finset.sum_congr rfl (fun e _ => mul_comm _ _)
      have hscaled : (1 / (1 + ρ)) * (∑ e : Fin m, v_tilde e * r e) ≤
          (ρ / (4 * (1 + ρ))) * (∑ e : Fin m, |v_tilde e|) := by
        have h1 : (1 / (1 + ρ)) * (ρ / 4) = ρ / (4 * (1 + ρ)) := by
          rw [div_mul_div_comm]; ring
        have h2 : (1 / (1 + ρ)) * ((ρ / 4) * ∑ e : Fin m, |v_tilde e|) =
            (ρ / (4 * (1 + ρ))) * ∑ e : Fin m, |v_tilde e| := by rw [← mul_assoc, h1]
        rw [← h2]
        exact mul_le_mul_of_nonneg_left herr (by positivity)
      linarith

    have hquad_pt : ∀ e : Fin m,
        (y_ex e) ^ 2 ≤ (1 / (1 + ρ)) * (y_hat e) ^ 2 + (1 / (ρ * (1 + ρ))) * (r e) ^ 2 := by
      intro e
      simp only [y_ex]
      have hsq_nn : 0 ≤ (ρ * y_hat e + r e) ^ 2 := sq_nonneg _
      have hkey : ρ * (y_hat e - r e) ^ 2 ≤ ρ * (1 + ρ) * (y_hat e) ^ 2 + (1 + ρ) * (r e) ^ 2 := by
        nlinarith
      have hden_pos : 0 < ρ * (1 + ρ) ^ 2 := by positivity
      have hdiv : ((y_hat e - r e) / (1 + ρ)) ^ 2 = (ρ * (y_hat e - r e) ^ 2) / (ρ * (1 + ρ) ^ 2) := by
        field_simp [ne_of_gt hρ, ne_of_gt h1ρ]; ring
      have hrhs : (1 / (1 + ρ)) * (y_hat e) ^ 2 + (1 / (ρ * (1 + ρ))) * (r e) ^ 2 =
          (ρ * (1 + ρ) * (y_hat e) ^ 2 + (1 + ρ) * (r e) ^ 2) / (ρ * (1 + ρ) ^ 2) := by
        field_simp [ne_of_gt hρ, ne_of_gt h1ρ]; ring
      rw [hdiv, hrhs]
      exact div_le_div_of_nonneg_right hkey (le_of_lt hden_pos)
    have hquad_sum : ∑ e : Fin m, (y_ex e) ^ 2 ≤
        (1 / (1 + ρ)) * (∑ e : Fin m, (y_hat e) ^ 2) +
        (1 / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2) := by
      calc ∑ e : Fin m, (y_ex e) ^ 2
          ≤ ∑ e : Fin m, ((1 / (1 + ρ)) * (y_hat e) ^ 2 + (1 / (ρ * (1 + ρ))) * (r e) ^ 2) :=
            Finset.sum_le_sum (fun e _ => hquad_pt e)
        _ = (1 / (1 + ρ)) * (∑ e : Fin m, (y_hat e) ^ 2) +
            (1 / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2) := by
            rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    have h2a_quad : 2 * α * ∑ e : Fin m, (y_ex e) ^ 2 ≤
        (1 / (1 + ρ)) * (2 * α * ∑ e : Fin m, (y_hat e) ^ 2) +
        (2 * α / (ρ * (1 + ρ))) * ∑ e : Fin m, (r e) ^ 2 := by
      have hmul := mul_le_mul_of_nonneg_left hquad_sum (by positivity : (0 : ℝ) ≤ 2 * α)
      have hrew : 2 * α * ((1 / (1 + ρ)) * (∑ e : Fin m, (y_hat e) ^ 2) +
          (1 / (ρ * (1 + ρ))) * (∑ e : Fin m, (r e) ^ 2)) =
          (1 / (1 + ρ)) * (2 * α * ∑ e : Fin m, (y_hat e) ^ 2) +
          (2 * α / (ρ * (1 + ρ))) * ∑ e : Fin m, (r e) ^ 2 := by ring
      linarith
    linarith

end Route1.Ray
