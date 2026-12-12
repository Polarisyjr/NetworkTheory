import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.CutPairing

theorem two_edge_cut_zero_potential_pairing
    {R c₁ c₂ : ℝ} (hcancel : c₁ + c₂ = 0) :
    R * c₁ + R * c₂ = 0 := by
  calc R * c₁ + R * c₂ = R * (c₁ + c₂) := by ring
    _ = R * 0 := by rw [hcancel]
    _ = 0 := mul_zero R

theorem constant_potential_pairing {ι : Type*}
    (S : Finset ι) (c : ι → ℝ) (R : ℝ)
    (hnet : ∑ e ∈ S, c e = 0) :
    ∑ e ∈ S, R * c e = 0 := by
  rw [← Finset.mul_sum, hnet, mul_zero]

end Route1.CutPairing
