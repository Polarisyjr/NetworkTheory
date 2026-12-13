import Mathlib.LinearAlgebra.StdBasis
import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.Routing

noncomputable def stdEdge {m : ℕ} (e : Fin m) : Fin m → ℝ :=
  Pi.single e 1

noncomputable def fundCirc {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (e : Fin m) : Fin m → ℝ :=
  stdEdge e - R (Bt (stdEdge e))

lemma expand_stdEdge {m : ℕ} (x : Fin m → ℝ) :
    ∑ e : Fin m, x e • stdEdge e = x := by
  ext j
  simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, stdEdge]
  rw [Finset.sum_eq_single j]
  · simp [Pi.single_eq_same]
  · intro b _ hb
    simp [Pi.single_eq_of_ne (Ne.symm hb)]
  · intro hj; exact absurd (Finset.mem_univ j) hj

theorem fundamental_circulation_conservation {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (hR : ∀ x, Bt (R (Bt x)) = Bt x)
    (e : Fin m) :
    Bt (fundCirc Bt R e) = 0 := by
  simp only [fundCirc, map_sub, hR, sub_self]

lemma sum_fundCirc_eq {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (x : Fin m → ℝ) :
    ∑ e : Fin m, x e • fundCirc Bt R e = x - R (Bt x) := by
  have h1 :
      ∑ e : Fin m, x e • fundCirc Bt R e
        = (∑ e : Fin m, x e • stdEdge e) - ∑ e : Fin m, x e • R (Bt (stdEdge e)) := by
    simp only [fundCirc, smul_sub, Finset.sum_sub_distrib]
  rw [h1, expand_stdEdge]
  congr 1
  have hlin :
      ∑ e : Fin m, x e • R (Bt (stdEdge e))
        = R (Bt (∑ e : Fin m, x e • stdEdge e)) := by
    rw [map_sum, map_sum]
    apply Finset.sum_congr rfl
    intro e _
    rw [map_smul, map_smul]
  rw [hlin, expand_stdEdge]

theorem exact_linear_circulation_decomp {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (Δ : Fin m → ℝ) (hΔ : Bt Δ = 0) :
    ∑ e : Fin m, Δ e • fundCirc Bt R e = Δ := by
  rw [sum_fundCirc_eq, hΔ, map_zero, sub_zero]

def dot {m : ℕ} (u v : Fin m → ℝ) : ℝ :=
  ∑ i : Fin m, u i * v i

def wL1 {m : ℕ} (ell x : Fin m → ℝ) : ℝ :=
  ∑ i : Fin m, ell i * |x i|

theorem exact_gradient_linearity {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (g Δ : Fin m → ℝ) (hΔ : Bt Δ = 0) :
    ∑ e : Fin m, Δ e * dot g (fundCirc Bt R e) = dot g Δ := by
  have hdec := exact_linear_circulation_decomp Bt R Δ hΔ
  calc ∑ e : Fin m, Δ e * dot g (fundCirc Bt R e)
      = ∑ e : Fin m, ∑ i : Fin m, g i * (Δ e * fundCirc Bt R e i) := by
        apply Finset.sum_congr rfl
        intro e _
        simp only [dot, Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro i _; ring
    _ = ∑ i : Fin m, g i * (∑ e : Fin m, Δ e * fundCirc Bt R e i) := by
        rw [Finset.sum_comm]
        apply Finset.sum_congr rfl
        intro i _
        rw [Finset.mul_sum]
    _ = dot g Δ := by
        simp only [dot]
        apply Finset.sum_congr rfl
        intro i _
        have hi := congr_fun hdec i
        simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul] at hi
        rw [hi]

theorem mediant_min_ratio_existence {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (g ell Δ : Fin m → ℝ) (α κ : ℝ)
    (hα : 0 < α) (hκ : 0 ≤ κ)
    (hΔ : Bt Δ = 0)
    (hnorm_pos : 0 < wL1 ell Δ)
    (hqual : dot g Δ ≤ -α * wL1 ell Δ)
    (hstr_pos : ∀ e, 0 < wL1 ell (fundCirc Bt R e))
    (hstr_ub : ∀ e, wL1 ell (fundCirc Bt R e) ≤ (1 + κ) * ell e) :
    ∃ e : Fin m, α / (1 + κ) ≤ |dot g (fundCirc Bt R e)| / wL1 ell (fundCirc Bt R e) := by
  by_contra hnone
  push_neg at hnone
  have h1k_pos : 0 < 1 + κ := by linarith

  have hedge_lt : ∀ e : Fin m,
      |Δ e| * |dot g (fundCirc Bt R e)| ≤ (α / (1 + κ)) * (|Δ e| * wL1 ell (fundCirc Bt R e)) := by
    intro e
    have hlt := hnone e
    rw [div_lt_iff₀ (hstr_pos e)] at hlt
    have hmul := mul_le_mul_of_nonneg_left (le_of_lt hlt) (abs_nonneg (Δ e))
    linarith

  have hex_nz : ∃ e : Fin m, Δ e ≠ 0 := by
    by_contra hall
    push_neg at hall
    have hz : wL1 ell Δ = 0 := by
      simp only [wL1]
      apply Finset.sum_eq_zero
      intro e _
      simp [hall e]
    linarith
  obtain ⟨e0, he0⟩ := hex_nz
  have hstrict_e0 :
      |Δ e0| * |dot g (fundCirc Bt R e0)| < (α / (1 + κ)) * (|Δ e0| * wL1 ell (fundCirc Bt R e0)) := by
    have hlt := hnone e0
    rw [div_lt_iff₀ (hstr_pos e0)] at hlt
    have hpos_d0 : 0 < |Δ e0| := abs_pos.mpr he0
    nlinarith
  have hsum_strict :
      ∑ e : Fin m, |Δ e| * |dot g (fundCirc Bt R e)|
        < ∑ e : Fin m, (α / (1 + κ)) * (|Δ e| * wL1 ell (fundCirc Bt R e)) := by
    exact Finset.sum_lt_sum (fun e _ => hedge_lt e) ⟨e0, Finset.mem_univ e0, hstrict_e0⟩

  have hrhs_le :
      ∑ e : Fin m, (α / (1 + κ)) * (|Δ e| * wL1 ell (fundCirc Bt R e))
        ≤ α * wL1 ell Δ := by
    have hstep1 :
        ∑ e : Fin m, (α / (1 + κ)) * (|Δ e| * wL1 ell (fundCirc Bt R e))
          ≤ ∑ e : Fin m, (α / (1 + κ)) * (|Δ e| * ((1 + κ) * ell e)) := by
      apply Finset.sum_le_sum
      intro e _
      have hcoef : 0 ≤ α / (1 + κ) := le_of_lt (div_pos hα h1k_pos)
      exact mul_le_mul_of_nonneg_left
        (mul_le_mul_of_nonneg_left (hstr_ub e) (abs_nonneg (Δ e))) hcoef
    have hstep2 :
        ∑ e : Fin m, (α / (1 + κ)) * (|Δ e| * ((1 + κ) * ell e))
          = α * wL1 ell Δ := by
      simp only [wL1, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro e _
      field_simp [ne_of_gt h1k_pos]
      ring
    linarith

  have hlhs_ge : α * wL1 ell Δ ≤ ∑ e : Fin m, |Δ e| * |dot g (fundCirc Bt R e)| := by
    have hlin := exact_gradient_linearity Bt R g Δ hΔ
    have habs : |dot g Δ| ≤ ∑ e : Fin m, |Δ e| * |dot g (fundCirc Bt R e)| := by
      rw [← hlin]
      calc |∑ e : Fin m, Δ e * dot g (fundCirc Bt R e)|
          ≤ ∑ e : Fin m, |Δ e * dot g (fundCirc Bt R e)| := Finset.abs_sum_le_sum_abs _ _
        _ = ∑ e : Fin m, |Δ e| * |dot g (fundCirc Bt R e)| := by
            apply Finset.sum_congr rfl
            intro e _; exact abs_mul _ _
    have hneg : α * wL1 ell Δ ≤ |dot g Δ| := by
      have h1 : α * wL1 ell Δ ≤ -dot g Δ := by linarith
      exact le_trans h1 (neg_le_abs (dot g Δ))
    exact le_trans hneg habs
  linarith

theorem split_routing_residual {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R₁ R₂ : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (Δ₁ Δ₂ : Fin m → ℝ) (hcirc : Bt (Δ₁ + Δ₂) = 0) :
    (∑ e : Fin m, Δ₁ e • fundCirc Bt R₁ e) + (∑ e : Fin m, Δ₂ e • fundCirc Bt R₂ e)
      = (Δ₁ + Δ₂) - (R₁ - R₂) (Bt Δ₁) := by
  rw [sum_fundCirc_eq, sum_fundCirc_eq]
  have hneg : Bt Δ₂ = -Bt Δ₁ := by
    rw [map_add] at hcirc
    exact eq_neg_of_add_eq_zero_right hcirc
  rw [hneg, map_neg, LinearMap.sub_apply]
  abel

end Route1.Routing
