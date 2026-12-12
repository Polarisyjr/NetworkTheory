import Mathlib.Tactic

namespace Route1.Repairs

/-- M34. The input compares the returned objective with the quarter-gap witness.
Only nonnegativity of the penalty is needed for the gap contraction. -/
theorem asym_gap_contraction {m gap dc penalty : ℝ}
    (hm : 0 < m) (hg : 0 < gap) (hp : 0 ≤ penalty)
    (hobj : (2 * m / gap) * dc + penalty ≤ -(m / 2) + m / 3) :
    gap + dc ≤ (11 / 12 : ℝ) * gap := by
  have h : (2 * m * dc) / gap ≤ -(m / 6) := by
    rw [← div_mul_eq_mul_div]
    linarith
  have h' := (div_le_iff₀ hg).mp h
  apply le_of_mul_le_mul_left _ hm
  linarith

theorem geometric_gap (gap : ℕ → ℝ)
    (hstep : ∀ i, gap (i + 1) ≤ (11 / 12 : ℝ) * gap i) (t : ℕ) :
    gap t ≤ (11 / 12 : ℝ) ^ t * gap 0 := by
  induction t with
  | zero => simp
  | succ t ih =>
    apply (hstep t).trans
    rw [pow_succ', mul_assoc]
    exact mul_le_mul_of_nonneg_left ih (by norm_num)

/-- M45. A model of the scalar premises with strictly less work than t.
Here phi = c = log_parameter = t = 1. -/
theorem pruning_premises_allow_zero :
    ∃ vol ext cut redec : ℝ, 0 ≤ vol ∧ vol ≤ 8 ∧
      0 ≤ ext ∧ ext ≤ vol ∧ 0 ≤ cut ∧ cut ≤ vol ∧
      0 ≤ redec ∧ redec ≤ vol ∧ ext + cut + redec < 1 := by
  exact ⟨0, 0, 0, 0, by norm_num⟩

/-- M46. The hub and its q open arms before deletion have cut q+1.
This is the arithmetic comparison. The graph calculation is in barriers.md. -/
theorem broom_cut_lt_claim {L q : ℝ} (hl : 1 < L) (hq : 1 < q) :
    (q + 1) / ((2 * L - 1) * q + 1) < 1 / L := by
  have hl' : 0 < L := by linarith
  have hv : 0 < (2 * L - 1) * q + 1 := by nlinarith
  rw [div_lt_div_iff₀ hv hl']
  nlinarith [mul_pos (sub_pos.mpr hl) (sub_pos.mpr hq)]

/-- M48. No simultaneous admissible path is required by a sequence of pushes. -/
theorem staggered_heights :
    ∃ h : Fin 4 → ℕ, h 3 = 0 ∧ (∀ i, h i ≤ 2) ∧
      h 0 = h 1 + 1 ∧ h 1 = h 2 + 1 ∧ h 2 ≠ h 3 + 1 ∧
      (∃ h2' : ℕ, h2' ≤ 2 ∧ h2' = h 3 + 1) := by
  refine ⟨![2, 1, 0, 0], rfl, ?_, rfl, rfl, by decide, 1, by decide, rfl⟩
  intro i
  fin_cases i <;> decide

end Route1.Repairs
