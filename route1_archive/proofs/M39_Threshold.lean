import Mathlib.Data.Real.Basic
import Mathlib.Tactic

namespace Route1.Threshold

theorem threshold_for_given_cycle
    {alpha g_C ell_C : ℝ} (halpha : 0 < alpha) (hell : 0 < ell_C) :
    (g_C / ell_C ≤ -(alpha / 2) →
      g_C + (alpha / 4) * ell_C ≤ -(alpha / 4) * ell_C ∧
      g_C + (alpha / 4) * ell_C < 0) ∧
    (∀ g_C' ell_C' : ℝ, 0 < ell_C' →
      g_C' + (alpha / 4) * ell_C' < 0 →
      g_C' / ell_C' < -(alpha / 4)) := by
  constructor
  · intro hrat
    have hmul : g_C ≤ -(alpha / 2) * ell_C := (div_le_iff₀ hell).mp hrat
    have hneg : -(alpha / 4) * ell_C < 0 := by nlinarith
    constructor <;> linarith
  · intro g_C' ell_C' hell' hneg
    rw [div_lt_iff₀ hell']
    linarith

end Route1.Threshold
