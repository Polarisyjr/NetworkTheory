import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.Quadratic

theorem bounded_ray_quadratic_gain
    {α M E S m : ℝ}
    (hα : 0 < α) (hM : 0 < M) (hE : 0 < E) (hS : 0 < S) :
    let η := min (1 / (4 * M)) (S / (4 * α * E))
    (0 < η ∧ η * M ≤ 1 / 4) ∧
    ((1 / 2 : ℝ) * min (S / (4 * M)) (S ^ 2 / (4 * α * E)) ≤ η * S - 2 * α * η ^ 2 * E) ∧
    (E ≤ m → α * m ≤ S → (1 / 8 : ℝ) * α * m ≤ (1 / 4 : ℝ) * S - 2 * α * (1 / 4 : ℝ) ^ 2 * E) := by
  intro η
  have hη_pos : 0 < η := lt_min (by positivity) (by positivity)
  have hη_le1 : η ≤ 1 / (4 * M) := min_le_left _ _
  have hη_le2 : η ≤ S / (4 * α * E) := min_le_right _ _
  refine ⟨⟨hη_pos, ?_⟩, ?_, ?_⟩
  · calc η * M ≤ (1 / (4 * M)) * M := mul_le_mul_of_nonneg_right hη_le1 (le_of_lt hM)
      _ = 1 / 4 := by field_simp [ne_of_gt hM]; ring
  · have hquad_le : 2 * α * η ^ 2 * E ≤ (1 / 2 : ℝ) * η * S := by
      have h4aE : 0 < 4 * α * E := by positivity
      have hmul : 4 * α * E * η ≤ S := by
        have := (le_div_iff₀ h4aE).mp hη_le2
        linarith
      nlinarith
    have hmin_eq : η * S = min (S / (4 * M)) (S ^ 2 / (4 * α * E)) := by
      have h1 : (1 / (4 * M)) * S = S / (4 * M) := by ring
      have h2 : (S / (4 * α * E)) * S = S ^ 2 / (4 * α * E) := by ring
      rw [← h1, ← h2]
      exact min_mul_of_nonneg _ _ (le_of_lt hS)
    linarith
  · intro hEm hSam
    nlinarith

theorem clamped_quadratic_maximizer
    {α z : ℝ} (hα : 0 < α) :
    let ystar := max (-1 / 4 : ℝ) (min (1 / 4 : ℝ) (z / (4 * α)))
    ((-1 / 4 : ℝ) ≤ ystar ∧ ystar ≤ 1 / 4) ∧
    (∀ y : ℝ, -1 / 4 ≤ y → y ≤ 1 / 4 → z * y - 2 * α * y ^ 2 ≤ z * ystar - 2 * α * ystar ^ 2) ∧
    (∀ δ : ℝ, 0 ≤ δ → |z| ≤ δ → |ystar| ≤ δ / (4 * α)) ∧
    (ystar * max (4 * α) (4 * |z|) = z) := by
  intro ystar
  have h4α : 0 < 4 * α := by positivity
  have hfeas : (-1 / 4 : ℝ) ≤ ystar ∧ ystar ≤ 1 / 4 := by
    constructor
    · exact le_max_left _ _
    · exact max_le (by norm_num) (min_le_left _ _)

  refine ⟨hfeas, ?_, ?_, ?_⟩
  · intro y hy_lo hy_hi
    by_cases hhi : α ≤ z
    · have hge : (1 / 4 : ℝ) ≤ z / (4 * α) := by
        rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 4) h4α]; linarith
      have hystar : ystar = 1 / 4 := by
        simp only [ystar, min_eq_left hge]
        norm_num
      rw [hystar]

      have hfac : (z * (1 / 4) - 2 * α * (1 / 4) ^ 2) - (z * y - 2 * α * y ^ 2) =
          (1 / 4 - y) * (z - 2 * α * (1 / 4 + y)) := by ring
      have hpos : 0 ≤ (1 / 4 - y) * (z - 2 * α * (1 / 4 + y)) := by
        apply mul_nonneg <;> nlinarith
      linarith
    · push_neg at hhi
      by_cases hlo : z ≤ -α
      · have hle : z / (4 * α) ≤ -1 / 4 := by
          rw [div_le_div_iff₀ h4α (by norm_num : (0 : ℝ) < 4)]; linarith
        have hle1 : z / (4 * α) ≤ 1 / 4 := by linarith
        have hystar : ystar = -1 / 4 := by
          simp only [ystar, min_eq_right hle1, max_eq_left hle]
        rw [hystar]
        have hfac : (z * (-1 / 4) - 2 * α * (-1 / 4) ^ 2) - (z * y - 2 * α * y ^ 2) =
            (y + 1 / 4) * (-z + 2 * α * (y - 1 / 4)) := by ring
        have hpos : 0 ≤ (y + 1 / 4) * (-z + 2 * α * (y - 1 / 4)) := by
          apply mul_nonneg <;> nlinarith
        linarith
      · push_neg at hlo
        have hle1 : z / (4 * α) ≤ 1 / 4 := by
          rw [div_le_div_iff₀ h4α (by norm_num : (0 : ℝ) < 4)]; linarith
        have hge1 : -1 / 4 ≤ z / (4 * α) := by
          rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 4) h4α]; linarith
        have hystar : ystar = z / (4 * α) := by
          simp only [ystar, min_eq_right hle1, max_eq_right hge1]
        rw [hystar]
        have hsq : 0 ≤ 2 * α * (y - z / (4 * α)) ^ 2 := by positivity
        have hident : (z * (z / (4 * α)) - 2 * α * (z / (4 * α)) ^ 2) - (z * y - 2 * α * y ^ 2) =
            2 * α * (y - z / (4 * α)) ^ 2 := by
          field_simp [ne_of_gt hα]; ring
        linarith
  · intro δ hδ hz
    have hbounds := abs_le.mp hz
    have hz_div_hi : z / (4 * α) ≤ δ / (4 * α) :=
      div_le_div_of_nonneg_right hbounds.2 (le_of_lt h4α)
    have hz_div_lo : -(δ / (4 * α)) ≤ z / (4 * α) := by
      have : -δ / (4 * α) = -(δ / (4 * α)) := by ring
      rw [← this]
      exact div_le_div_of_nonneg_right hbounds.1 (le_of_lt h4α)
    rw [abs_le]
    constructor
    ·
      by_cases hcase : -1 / 4 ≤ z / (4 * α)
      · have hmin : min (1 / 4 : ℝ) (z / (4 * α)) ≤ ystar := le_max_right _ _
        have hlo_m : -(δ / (4 * α)) ≤ min (1 / 4 : ℝ) (z / (4 * α)) := by
          apply le_min
          · have : (0 : ℝ) ≤ δ / (4 * α) := by positivity
            linarith
          · exact hz_div_lo
        linarith
      · push_neg at hcase
        have : ystar = -1 / 4 := by
          have h1 : z / (4 * α) ≤ 1 / 4 := by linarith
          simp only [ystar, min_eq_right h1, max_eq_left (le_of_lt hcase)]
        rw [this]; linarith
    ·
      apply max_le
      · have : (0 : ℝ) ≤ δ / (4 * α) := by positivity
        linarith
      · exact le_trans (min_le_right _ _) hz_div_hi
  ·
    by_cases hhi : α ≤ z
    · have hge : (1 / 4 : ℝ) ≤ z / (4 * α) := by
        rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 4) h4α]; linarith
      have hystar : ystar = 1 / 4 := by
        simp only [ystar, min_eq_left hge]; norm_num
      have habs : |z| = z := abs_of_nonneg (by linarith)
      have hmax : max (4 * α) (4 * |z|) = 4 * z := by
        rw [habs]; apply max_eq_right; linarith
      rw [hystar, hmax]; ring
    · push_neg at hhi
      by_cases hlo : z ≤ -α
      · have hle : z / (4 * α) ≤ -1 / 4 := by
          rw [div_le_div_iff₀ h4α (by norm_num : (0 : ℝ) < 4)]; linarith
        have hle1 : z / (4 * α) ≤ 1 / 4 := by linarith
        have hystar : ystar = -1 / 4 := by
          simp only [ystar, min_eq_right hle1, max_eq_left hle]
        have habs : |z| = -z := abs_of_nonpos (by linarith)
        have hmax : max (4 * α) (4 * |z|) = -4 * z := by
          rw [habs]
          have : 4 * -z = -4 * z := by ring
          rw [this]; apply max_eq_right; linarith
        rw [hystar, hmax]; ring
      · push_neg at hlo
        have hle1 : z / (4 * α) ≤ 1 / 4 := by
          rw [div_le_div_iff₀ h4α (by norm_num : (0 : ℝ) < 4)]; linarith
        have hge1 : -1 / 4 ≤ z / (4 * α) := by
          rw [div_le_div_iff₀ (by norm_num : (0 : ℝ) < 4) h4α]; linarith
        have hystar : ystar = z / (4 * α) := by
          simp only [ystar, min_eq_right hle1, max_eq_right hge1]
        have habs : |z| ≤ α := abs_le.mpr ⟨by linarith, by linarith⟩
        have hmax : max (4 * α) (4 * |z|) = 4 * α := by
          apply max_eq_left; linarith
        rw [hystar, hmax]
        field_simp [ne_of_gt hα]

end Route1.Quadratic
