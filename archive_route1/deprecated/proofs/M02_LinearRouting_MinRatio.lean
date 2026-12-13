import Mathlib.LinearAlgebra.StdBasis
import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
# Module 2: Linear-Routing Min-Ratio Cycle Abstraction & Non-Splittability (Phase 2 Sec 2, Route A Sec 1)

Formally verifies:
1. For any linear operator `R` satisfying `Bt (R (Bt x)) = Bt x` (a valid linear routing),
   every fundamental circulation `C_R(e) = e_i - R(Bt e_i)` satisfies `Bt(C_R(e)) = 0`.
2. Exact linear decomposition: every circulation `Δ` (`Bt Δ = 0`) equals `∑ e, Δ e • C_R(e)`.
3. Exact gradient linearity: `⟨g, Δ⟩ = ∑ e, Δ e * ⟨g, C_R(e)⟩`.
4. Mediant existence theorem: if every edge has `‖L C_R(e)‖₁ ≤ (1 + κ) * ell e` and
   `⟨g, Δ⟩ ≤ -α * ‖L Δ‖₁`, then there exists a single edge `e` with
   `|⟨g, C_R(e)⟩| / ‖L C_R(e)‖₁ ≥ α / (1 + κ)`.
5. Obstruction A2 (Non-Splittability of `G_dec ∪ G_inc`): for `Δ = Δ₁ + Δ₂` with `Bt Δ = 0`
   and two distinct linear routings `R₁, R₂`,
   `∑ e, Δ₁ e • C_{R₁}(e) + ∑ e, Δ₂ e • C_{R₂}(e) = Δ - (R₁ - R₂)(Bt Δ₁)`.
-/

open scoped BigOperators

namespace TCSNetwork.LinearRouting

/-- Standard basis vector `1_e` in `Fin m → ℝ`. -/
noncomputable def stdEdge {m : ℕ} (e : Fin m) : Fin m → ℝ :=
  Pi.single e 1

/-- Fundamental circulation associated with edge `e` and linear routing `R`:
`C_R(e) = 1_e - R(Bt(1_e))`. -/
noncomputable def fundCirc {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (e : Fin m) : Fin m → ℝ :=
  stdEdge e - R (Bt (stdEdge e))

/-- Any vector `x : Fin m → ℝ` expands in the standard basis `stdEdge`. -/
lemma expand_stdEdge {m : ℕ} (x : Fin m → ℝ) :
    ∑ e : Fin m, x e • stdEdge e = x := by
  ext j
  simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul, stdEdge]
  rw [Finset.sum_eq_single j]
  · simp [Pi.single_eq_same]
  · intro b _ hb
    simp [Pi.single_eq_of_ne (Ne.symm hb)]
  · intro hj; exact absurd (Finset.mem_univ j) hj

/-- Theorem 2.1: Every fundamental circulation `C_R(e)` satisfies flow conservation
`Bt (C_R(e)) = 0` whenever `R` is a right-inverse of `Bt` on `Im(Bt)`. -/
theorem fundamental_circulation_conservation {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (hR : ∀ x, Bt (R (Bt x)) = Bt x)
    (e : Fin m) :
    Bt (fundCirc Bt R e) = 0 := by
  simp only [fundCirc, map_sub, hR, sub_self]

/-- General expansion of `∑ e, x e • C_R(e) = x - R (Bt x)` for ANY vector `x`. -/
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

/-- Theorem 2.2: Exact linear circulation decomposition (Phase 2 Sec 2).
For every circulation `Δ` (`Bt Δ = 0`) and ANY linear operator `R`:
`∑ e, Δ e • C_R(e) = Δ`. -/
theorem exact_linear_circulation_decomp {n m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (Fin n → ℝ))
    (R : (Fin n → ℝ) →ₗ[ℝ] (Fin m → ℝ))
    (Δ : Fin m → ℝ) (hΔ : Bt Δ = 0) :
    ∑ e : Fin m, Δ e • fundCirc Bt R e = Δ := by
  rw [sum_fundCirc_eq, hΔ, map_zero, sub_zero]

/-- Inner product on `Fin m → ℝ`. -/
def dot {m : ℕ} (u v : Fin m → ℝ) : ℝ :=
  ∑ i : Fin m, u i * v i

/-- Weighted L1 norm `‖L x‖₁ = ∑ i, ell i * |x i|`. -/
def wL1 {m : ℕ} (ell x : Fin m → ℝ) : ℝ :=
  ∑ i : Fin m, ell i * |x i|

/-- Corollary: Exact gradient linearity `⟨g, Δ⟩ = ∑ e, Δ e * ⟨g, C_R(e)⟩`. -/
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

/-- Theorem 2.3 (Mediant Existence of a Single Good Edge, Phase 2 Sec 2):
If `Δ` is a circulation (`Bt Δ = 0`) with `dot g Δ ≤ -α * wL1 ell Δ`, `wL1 ell Δ > 0`,
and every fundamental circulation has stretch bound `0 < wL1 ell (C_R e) ≤ (1 + κ) * ell e`,
then there exists a SINGLE edge `e : Fin m` achieving
`|dot g (C_R e)| / wL1 ell (C_R e) ≥ α / (1 + κ)`. -/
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
  -- Every edge strictly fails the ratio bound:
  have hedge_lt : ∀ e : Fin m,
      |Δ e| * |dot g (fundCirc Bt R e)| ≤ (α / (1 + κ)) * (|Δ e| * wL1 ell (fundCirc Bt R e)) := by
    intro e
    have hlt := hnone e
    rw [div_lt_iff₀ (hstr_pos e)] at hlt
    have hmul := mul_le_mul_of_nonneg_left (le_of_lt hlt) (abs_nonneg (Δ e))
    linarith
  -- Moreover, at least one edge has Δ e ≠ 0 (since wL1 ell Δ > 0), giving strict inequality!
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
  -- Upper bound the RHS via stretch bound:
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
  -- Lower bound the LHS via triangle inequality and exact gradient linearity:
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

/-- Theorem 2.4 (Obstruction A2: Non-Splittability of `G_dec ∪ G_inc`, Route A Sec 1):
If a circulation `Δ = Δ₁ + Δ₂` (`Bt (Δ₁ + Δ₂) = 0`) is routed via two distinct
linear routings `R₁` (for `Δ₁`) and `R₂` (for `Δ₂`), the combined fundamental
circulations incur the nonzero residual error `-(R₁ - R₂)(Bt Δ₁)`. -/
theorem non_splittability_identity {n m : ℕ}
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

end TCSNetwork.LinearRouting
