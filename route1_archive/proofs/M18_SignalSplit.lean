import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.SignalSplit

theorem ratio_from_two_signals
    {g_core g_ext L_core L_ext L_c α M : ℝ}
    (hLc : 0 < L_c) (hα : 0 < α) (hM : 0 < M)
    (hLcore : 0 ≤ L_core) (hLext : 0 ≤ L_ext)
    (hsumL : L_core + L_ext ≤ M * L_c)
    (hwit : α * L_c ≤ |g_core + g_ext|)
    (hz_core : L_core = 0 → g_core = 0)
    (hz_ext : L_ext = 0 → g_ext = 0) :
    (0 < L_core ∧ α / M ≤ |g_core| / L_core) ∨
    (0 < L_ext ∧ α / M ≤ |g_ext| / L_ext) := by
  have htri : |g_core + g_ext| ≤ |g_core| + |g_ext| := abs_add_le g_core g_ext
  have hsum_ratio : (α / M) * L_core + (α / M) * L_ext ≤ |g_core| + |g_ext| := by
    have h1 : (α / M) * (L_core + L_ext) ≤ α * L_c := by
      have hdiv : (α / M) * (M * L_c) = α * L_c := by
        field_simp [ne_of_gt hM]
        ring
      calc (α / M) * (L_core + L_ext)
          ≤ (α / M) * (M * L_c) := mul_le_mul_of_nonneg_left hsumL (div_nonneg (le_of_lt hα) (le_of_lt hM))
        _ = α * L_c := hdiv
    linarith
  have hpos_sum : 0 < |g_core| + |g_ext| := by
    have hαLc : 0 < α * L_c := mul_pos hα hLc
    linarith
  by_cases h1 : (α / M) * L_core ≤ |g_core| ∧ 0 < L_core
  · left
    refine ⟨h1.2, ?_⟩
    rw [le_div_iff₀ h1.2]
    exact h1.1
  · right
    have hcore_not : |g_core| < (α / M) * L_core ∨ L_core = 0 := by
      by_cases hL0 : L_core = 0
      · right; exact hL0
      · left
        have hLpos : 0 < L_core := lt_of_le_of_ne hLcore (Ne.symm hL0)
        by_contra hge
        push_neg at hge
        exact h1 ⟨hge, hLpos⟩
    have hext_ineq : (α / M) * L_ext ≤ |g_ext| := by
      rcases hcore_not with hlt | hL0
      · linarith
      · have hg0 : g_core = 0 := hz_core hL0
        rw [hL0, hg0, abs_zero, mul_zero, zero_add, zero_add] at hsum_ratio
        exact hsum_ratio
    have hLext_pos : 0 < L_ext := by
      by_contra hle
      have hL0 : L_ext = 0 := le_antisymm (not_lt.mp hle) hLext
      have hg0 : g_ext = 0 := hz_ext hL0
      rcases hcore_not with hlt | hLc0
      · rw [hL0, hg0, abs_zero, mul_zero, add_zero, add_zero] at hsum_ratio
        linarith
      · have hgc0 : g_core = 0 := hz_core hLc0
        rw [hgc0, hg0, abs_zero, add_zero] at hpos_sum
        linarith
    refine ⟨hLext_pos, ?_⟩
    rw [le_div_iff₀ hLext_pos]
    exact hext_ineq

end Route1.SignalSplit
