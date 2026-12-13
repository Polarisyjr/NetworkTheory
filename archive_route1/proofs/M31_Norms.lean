import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.Norms

private lemma sum_card_sq_le_sum_mul_sum_inv {ι : Type*} (s : Finset ι) (a : ι → ℝ)
    (ha : ∀ i ∈ s, 0 < a i) :
    (s.card : ℝ) ^ 2 ≤ (∑ i ∈ s, a i) * (∑ i ∈ s, (a i)⁻¹) := by
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq s (fun i => Real.sqrt (a i)) (fun i => (Real.sqrt (a i))⁻¹)
  have hlhs : ∑ i ∈ s, Real.sqrt (a i) * (Real.sqrt (a i))⁻¹ = (s.card : ℝ) := by
    calc ∑ i ∈ s, Real.sqrt (a i) * (Real.sqrt (a i))⁻¹
        = ∑ _i ∈ s, (1 : ℝ) := by
            apply Finset.sum_congr rfl; intro i hi
            have hpos : 0 < Real.sqrt (a i) := Real.sqrt_pos.mpr (ha i hi)
            exact mul_inv_cancel₀ (ne_of_gt hpos)
      _ = (s.card : ℝ) := by simp
  have hrhs1 : ∑ i ∈ s, (Real.sqrt (a i)) ^ 2 = ∑ i ∈ s, a i :=
    Finset.sum_congr rfl (fun i hi => Real.sq_sqrt (le_of_lt (ha i hi)))
  have hrhs2 : ∑ i ∈ s, ((Real.sqrt (a i))⁻¹) ^ 2 = ∑ i ∈ s, (a i)⁻¹ := by
    apply Finset.sum_congr rfl; intro i hi
    rw [inv_pow, Real.sq_sqrt (le_of_lt (ha i hi))]
  rw [hlhs, hrhs1, hrhs2] at hcs
  exact hcs

theorem ye_primal_dual_norm_floor_three_quarters {m : ℕ}
    (hm : 2 ≤ m) (u : Fin m → ℝ) (e₀ : Fin m) (q : ℝ)
    (hu_pos : ∀ e : Fin m, 0 < u e)
    (hmin : ∀ e : Fin m, u e₀ ≤ u e)
    (hq : q ^ 2 = (m : ℝ)) :
    let U₂ : ℝ := ∑ e : Fin m, (u e) ^ 2
    let g : Fin m → ℝ := fun e => ((m : ℝ) + q) / U₂ * u e - 1 / u e
    (3 / 4 : ℝ) ≤ (u e₀) ^ 2 * ∑ e : Fin m, (g e) ^ 2 := by
  intro U₂ g
  have hm_ge2 : (2 : ℝ) ≤ (m : ℝ) := by exact_mod_cast hm
  have hm_pos : (0 : ℝ) < (m : ℝ) := by linarith
  have hm1_pos : (0 : ℝ) < (m : ℝ) - 1 := by linarith
  have hu0_pos : 0 < u e₀ := hu_pos e₀
  have hU₂_ge_m : (m : ℝ) * (u e₀) ^ 2 ≤ U₂ := by
    calc (m : ℝ) * (u e₀) ^ 2
        = ∑ _e : Fin m, (u e₀) ^ 2 := by
            rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      _ ≤ ∑ e : Fin m, (u e) ^ 2 := by
            apply Finset.sum_le_sum; intro e _
            have hle := hmin e
            nlinarith [hu_pos e]
  have hU₂_pos : 0 < U₂ := by nlinarith [sq_pos_of_pos hu0_pos]
  let R₂ : ℝ := ∑ e : Fin m, ((u e) ^ 2)⁻¹

  have hexpand : ∑ e : Fin m, (g e) ^ 2 = ((m : ℝ) - (m : ℝ) ^ 2) / U₂ + R₂ := by
    have hterm : ∀ e : Fin m, (g e) ^ 2 =
        (((m : ℝ) + q) / U₂) ^ 2 * (u e) ^ 2 - 2 * (((m : ℝ) + q) / U₂) + ((u e) ^ 2)⁻¹ := by
      intro e
      have hne : u e ≠ 0 := ne_of_gt (hu_pos e)
      simp only [g]
      field_simp [hne, ne_of_gt hU₂_pos]
      ring
    calc ∑ e : Fin m, (g e) ^ 2
        = ∑ e : Fin m, ((((m : ℝ) + q) / U₂) ^ 2 * (u e) ^ 2 - 2 * (((m : ℝ) + q) / U₂) + ((u e) ^ 2)⁻¹) :=
            Finset.sum_congr rfl (fun e _ => hterm e)
      _ = (((m : ℝ) + q) / U₂) ^ 2 * U₂ - (m : ℝ) * (2 * (((m : ℝ) + q) / U₂)) + R₂ := by
            rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum,
                Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
      _ = (q ^ 2 - (m : ℝ) ^ 2) / U₂ + R₂ := by
            field_simp [ne_of_gt hU₂_pos]; ring
      _ = ((m : ℝ) - (m : ℝ) ^ 2) / U₂ + R₂ := by rw [hq]

  let s' : Finset (Fin m) := Finset.univ.erase e₀
  have hcard_s' : (s'.card : ℝ) = (m : ℝ) - 1 := by
    have h1 : s'.card = m - 1 := by
      simp [s', Finset.card_erase_of_mem (Finset.mem_univ e₀)]
    rw [h1, Nat.cast_sub (by omega : 1 ≤ m), Nat.cast_one]
  have hS'_eq : ∑ e ∈ s', (u e) ^ 2 = U₂ - (u e₀) ^ 2 := by
    have hadd := Finset.add_sum_erase Finset.univ (fun e => (u e) ^ 2) (Finset.mem_univ e₀)
    change (u e₀) ^ 2 + ∑ e ∈ s', (u e) ^ 2 = U₂ at hadd
    linarith
  have hR'_eq : ∑ e ∈ s', ((u e) ^ 2)⁻¹ = R₂ - ((u e₀) ^ 2)⁻¹ := by
    have hadd := Finset.add_sum_erase Finset.univ (fun e => ((u e) ^ 2)⁻¹) (Finset.mem_univ e₀)
    change ((u e₀) ^ 2)⁻¹ + ∑ e ∈ s', ((u e) ^ 2)⁻¹ = R₂ at hadd
    linarith
  have hS'_pos : 0 < U₂ - (u e₀) ^ 2 := by
    have h2u : 2 * (u e₀) ^ 2 ≤ U₂ := le_trans (mul_le_mul_of_nonneg_right hm_ge2 (sq_nonneg _)) hU₂_ge_m
    linarith [sq_pos_of_pos hu0_pos]
  have hcs := sum_card_sq_le_sum_mul_sum_inv s' (fun e => (u e) ^ 2)
    (fun e _ => sq_pos_of_pos (hu_pos e))
  rw [hcard_s', hS'_eq, hR'_eq] at hcs
  have hR₂_lb : ((u e₀) ^ 2)⁻¹ + ((m : ℝ) - 1) ^ 2 / (U₂ - (u e₀) ^ 2) ≤ R₂ := by
    have hdiv : ((m : ℝ) - 1) ^ 2 / (U₂ - (u e₀) ^ 2) ≤ R₂ - ((u e₀) ^ 2)⁻¹ :=
      (div_le_iff₀ hS'_pos).mpr (by linarith)
    linarith

  let x : ℝ := (u e₀) ^ 2 / U₂
  have hmx_le1 : (m : ℝ) * x ≤ 1 := by
    simp only [x]
    have hrew : (m : ℝ) * ((u e₀) ^ 2 / U₂) = ((m : ℝ) * (u e₀) ^ 2) / U₂ := by ring
    rw [hrew, div_le_one hU₂_pos]
    exact hU₂_ge_m
  have hx_le_half : x ≤ 1 / 2 := by
    have h2x : 2 * x ≤ (m : ℝ) * x := mul_le_mul_of_nonneg_right hm_ge2 (div_nonneg (sq_nonneg _) (le_of_lt hU₂_pos))
    linarith
  have h1mx_pos : 0 < 1 - x := by linarith
  have hmain_lb : 1 - ((m : ℝ) - 1) * x * (1 - (m : ℝ) * x) / (1 - x) ≤
      (u e₀) ^ 2 * ∑ e : Fin m, (g e) ^ 2 := by
    rw [hexpand]
    have hmul := mul_le_mul_of_nonneg_left hR₂_lb (sq_nonneg (u e₀))
    have hcomb : (u e₀) ^ 2 * (((m : ℝ) - (m : ℝ) ^ 2) / U₂ +
        (((u e₀) ^ 2)⁻¹ + ((m : ℝ) - 1) ^ 2 / (U₂ - (u e₀) ^ 2))) =
        1 - ((m : ℝ) - 1) * x * (1 - (m : ℝ) * x) / (1 - x) := by
      simp only [x]
      have hne_u0 : (u e₀) ^ 2 ≠ 0 := ne_of_gt (sq_pos_of_pos hu0_pos)
      have hne_U : U₂ ≠ 0 := ne_of_gt hU₂_pos
      have hne_diff : U₂ - (u e₀) ^ 2 ≠ 0 := ne_of_gt hS'_pos
      have hne_1mx : 1 - (u e₀) ^ 2 / U₂ ≠ 0 := ne_of_gt h1mx_pos
      field_simp [hne_u0, hne_U, hne_diff, hne_1mx]
      ring
    linarith

  have hfrac_le : ((m : ℝ) - 1) * x * (1 - (m : ℝ) * x) / (1 - x) ≤ 1 / 4 := by
    rw [div_le_iff₀ h1mx_pos]
    have h4mx : 4 * (m : ℝ) * x * (1 - (m : ℝ) * x) ≤ 1 := by
      have hsq : 0 ≤ (2 * (m : ℝ) * x - 1) ^ 2 := sq_nonneg _
      have hid : 1 - 4 * (m : ℝ) * x * (1 - (m : ℝ) * x) = (2 * (m : ℝ) * x - 1) ^ 2 := by ring
      linarith
    have h1mx_ge : (m : ℝ) - 1 ≤ (m : ℝ) * (1 - x) := by
      have hid : (m : ℝ) * (1 - x) = (m : ℝ) - (m : ℝ) * x := by ring
      linarith
    have hmul_m : (m : ℝ) * (4 * (((m : ℝ) - 1) * x * (1 - (m : ℝ) * x))) ≤ (m : ℝ) * (1 - x) := by
      have hstep1 : (m : ℝ) * (4 * (((m : ℝ) - 1) * x * (1 - (m : ℝ) * x))) =
          ((m : ℝ) - 1) * (4 * (m : ℝ) * x * (1 - (m : ℝ) * x)) := by ring
      rw [hstep1]
      calc ((m : ℝ) - 1) * (4 * (m : ℝ) * x * (1 - (m : ℝ) * x))
          ≤ ((m : ℝ) - 1) * 1 := mul_le_mul_of_nonneg_left h4mx (le_of_lt hm1_pos)
        _ = (m : ℝ) - 1 := mul_one _
        _ ≤ (m : ℝ) * (1 - x) := h1mx_ge
    have hdiv4 := le_of_mul_le_mul_left hmul_m hm_pos
    linarith
  linarith

theorem boxquad_contains_l2_ball_dominance {m : ℕ} (y : Fin m → ℝ)
    (hl2 : ∑ e : Fin m, (y e) ^ 2 ≤ (1 / 4 : ℝ) ^ 2) :
    ∀ e : Fin m, |y e| ≤ 1 / 4 := by
  intro e
  have hle : (y e) ^ 2 ≤ (1 / 4 : ℝ) ^ 2 :=
    le_trans (Finset.single_le_sum (fun i _ => sq_nonneg (y i)) (Finset.mem_univ e)) hl2
  rw [← sq_abs] at hle
  nlinarith [abs_nonneg (y e)]

noncomputable def softThresh (α x : ℝ) : ℝ :=
  if 0 ≤ x then max 0 (x - α / 2) else -max 0 (-x - α / 2)

theorem hodge_soft_threshold_exact_properties {m : ℕ}
    (y₂ : Fin m → ℝ) (α : ℝ) (hα : 0 < α) :
    (∀ e : Fin m, |y₂ e| ≤ α / 2 → softThresh α (y₂ e) = 0) ∧
    (∀ e : Fin m, α / 2 ≤ y₂ e →
      y₂ e * (1 / 4 : ℝ) - 2 * α * (1 / 4 : ℝ) ^ 2 = (1 / 4 : ℝ) * |softThresh α (y₂ e)|) ∧
    (∀ e : Fin m, y₂ e ≤ -(α / 2) →
      y₂ e * (-1 / 4 : ℝ) - 2 * α * (-1 / 4 : ℝ) ^ 2 = (1 / 4 : ℝ) * |softThresh α (y₂ e)|) ∧
    (∀ e : Fin m, |softThresh α (y₂ e)| ≤ (y₂ e) ^ 2 / (2 * α)) ∧
    (∑ e : Fin m, |softThresh α (y₂ e)| ≤ (1 / (2 * α)) * ∑ e : Fin m, (y₂ e) ^ 2) := by
  have h2α : 0 < 2 * α := by positivity
  have hpt : ∀ e : Fin m, |softThresh α (y₂ e)| ≤ (y₂ e) ^ 2 / (2 * α) := by
    intro e
    simp only [softThresh]
    split_ifs with hnn
    · rw [abs_of_nonneg (le_max_left _ _)]
      apply max_le (by positivity)
      rw [le_div_iff₀ h2α]
      have hsq : 0 ≤ (y₂ e - α) ^ 2 := sq_nonneg _
      nlinarith
    · push_neg at hnn
      rw [abs_neg, abs_of_nonneg (le_max_left _ _)]
      apply max_le (by positivity)
      rw [le_div_iff₀ h2α]
      have hsq : 0 ≤ (y₂ e + α) ^ 2 := sq_nonneg _
      nlinarith
  refine ⟨?_, ?_, ?_, hpt, ?_⟩
  · intro e habs
    have hbd := abs_le.mp habs
    simp only [softThresh]
    split_ifs with hnn
    · apply max_eq_left; linarith
    · have : max (0 : ℝ) (-y₂ e - α / 2) = 0 := max_eq_left (by linarith)
      rw [this, neg_zero]
  · intro e hge
    have hnn : 0 ≤ y₂ e := by linarith
    simp only [softThresh, if_pos hnn]
    rw [max_eq_right (by linarith), abs_of_nonneg (by linarith)]
    ring
  · intro e hle
    have hneg : ¬ (0 ≤ y₂ e) := by linarith
    simp only [softThresh, if_neg hneg]
    rw [abs_neg, max_eq_right (by linarith), abs_of_nonneg (by linarith)]
    ring
  · calc ∑ e : Fin m, |softThresh α (y₂ e)|
        ≤ ∑ e : Fin m, (y₂ e) ^ 2 / (2 * α) := Finset.sum_le_sum (fun e _ => hpt e)
      _ = (1 / (2 * α)) * ∑ e : Fin m, (y₂ e) ^ 2 := by
            rw [Finset.mul_sum]; apply Finset.sum_congr rfl; intro e _; ring

end Route1.Norms
