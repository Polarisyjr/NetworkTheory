import Mathlib.Data.Real.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

namespace Route1.OneSided

theorem log_bounds_and_quarter_step :
    (∀ z : ℝ, 0 ≤ z → -Real.log (1 + z) ≤ 0) ∧
    (∀ z : ℝ, 0 ≤ z → z ≤ 1 / 4 →
      -Real.log (1 - z) ≤ z + (4 / 3 : ℝ) * z ^ 2 ∧ z + (4 / 3 : ℝ) * z ^ 2 ≤ 1 / 3) ∧
    (∀ u f_t f_star : ℝ, 0 < f_t → f_t < u → 0 ≤ f_star → f_star ≤ u →
      -(1 / 4 : ℝ) * f_t ≤ (1 / 4 : ℝ) * (f_star - f_t) ∧
      (1 / 4 : ℝ) * (f_star - f_t) ≤ (1 / 4 : ℝ) * (u - f_t)) ∧
    (∀ (m Phi_tot T : ℝ), 0 < m → 0 ≤ T →
      (2 * m) * Real.log (3 / 4 : ℝ) + m * (1 / 3 : ℝ) ≤ -(1 / 6 : ℝ) * m ∧
      (T * ((1 / 6 : ℝ) * m) ≤ Phi_tot → T ≤ 6 * Phi_tot / m)) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro z hz
    have h1 : (1 : ℝ) ≤ 1 + z := by linarith
    have hlog : 0 ≤ Real.log (1 + z) := Real.log_nonneg h1
    linarith
  · intro z hz0 hz4
    have h1mz_pos : 0 < 1 - z := by linarith
    have hinv_pos : 0 < (1 - z)⁻¹ := inv_pos.mpr h1mz_pos
    have hlog_inv : -Real.log (1 - z) = Real.log (1 - z)⁻¹ := (Real.log_inv (1 - z)).symm
    have hlog_ub : Real.log (1 - z)⁻¹ ≤ (1 - z)⁻¹ - 1 := Real.log_le_sub_one_of_pos hinv_pos
    have hfrac : (1 - z)⁻¹ - 1 ≤ z + (4 / 3 : ℝ) * z ^ 2 := by
      have h_eq : (1 - z)⁻¹ - 1 = z / (1 - z) := by
        field_simp [ne_of_gt h1mz_pos]
      rw [h_eq, div_le_iff₀ h1mz_pos]
      nlinarith
    constructor
    · linarith
    · nlinarith
  · intro u f_t f_star hft hftu hfs0 hfsu
    constructor <;> linarith
  · intro m Phi_tot T hm hT
    have hlog34 : Real.log (3 / 4 : ℝ) ≤ -(1 / 4 : ℝ) := by
      have h := Real.log_le_sub_one_of_pos (by norm_num : (0 : ℝ) < 3 / 4)
      linarith
    constructor
    · nlinarith
    · intro hbud
      rw [le_div_iff₀ hm]
      linarith

theorem snake_average_arithmetic
    (k : ℕ) (hk : 2 ≤ k) :
    (¬ ((1 : ℝ) < 1)) ∧
    (let kr : ℝ := (k : ℝ)
     let m : ℝ := 2 * kr * (kr - 1)
     let tree_sum : ℝ := kr ^ 2 - 1
     let offtree_sum : ℝ := (kr - 1) * (kr ^ 2 - 1)
     (tree_sum + offtree_sum) / m = (kr + 1) / 2 ∧
     (Real.sqrt (kr ^ 2) + 1) / 2 = (kr + 1) / 2 ∧
     (2 * Real.sqrt (kr ^ 2) - 1 = 2 * kr - 1)) := by
  have hk_real : (2 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
  have hk_pos : (0 : ℝ) < (k : ℝ) := by linarith
  have hk1_pos : (0 : ℝ) < (k : ℝ) - 1 := by linarith
  have hm_ne : 2 * (k : ℝ) * ((k : ℝ) - 1) ≠ 0 := by positivity
  have hsqrt : Real.sqrt ((k : ℝ) ^ 2) = (k : ℝ) := Real.sqrt_sq (le_of_lt hk_pos)
  refine ⟨lt_irrefl 1, ?_, ?_, ?_⟩
  · dsimp only
    field_simp [hm_ne]
    ring
  · dsimp only
    rw [hsqrt]
  · dsimp only
    rw [hsqrt]

end Route1.OneSided
