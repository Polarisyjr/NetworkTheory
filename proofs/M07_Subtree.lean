import Mathlib.LinearAlgebra.StdBasis
import Mathlib.Algebra.BigOperators.Group.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

open scoped BigOperators

namespace Route1.Subtree

theorem tree_subtree_volume_sum {n : ℕ}
    (anc : Fin n → Finset (Fin n)) (deg : Fin n → ℝ) (H : ℝ)
    (hdeg : ∀ w, 0 ≤ deg w)
    (hdepth : ∀ w, ((anc w).card : ℝ) ≤ H) :
    (∑ u : Fin n, ∑ w ∈ Finset.univ.filter (fun w => u ∈ anc w), deg w)
      = ∑ w : Fin n, deg w * ((anc w).card : ℝ) ∧
    (∑ u : Fin n, ∑ w ∈ Finset.univ.filter (fun w => u ∈ anc w), deg w)
      ≤ (∑ w : Fin n, deg w) * H := by
  have heq :
      (∑ u : Fin n, ∑ w ∈ Finset.univ.filter (fun w => u ∈ anc w), deg w)
        = ∑ w : Fin n, deg w * ((anc w).card : ℝ) := by
    calc (∑ u : Fin n, ∑ w ∈ Finset.univ.filter (fun w => u ∈ anc w), deg w)
        = ∑ u : Fin n, ∑ w : Fin n, if u ∈ anc w then deg w else 0 := by
          apply Finset.sum_congr rfl
          intro u _
          rw [Finset.sum_filter]
      _ = ∑ w : Fin n, ∑ u : Fin n, if u ∈ anc w then deg w else 0 := Finset.sum_comm
      _ = ∑ w : Fin n, ∑ _u ∈ anc w, deg w := by
          apply Finset.sum_congr rfl
          intro w _
          rw [← Finset.sum_filter]
          have hflt : Finset.univ.filter (fun u : Fin n => u ∈ anc w) = anc w := by
            ext u; simp
          rw [hflt]
      _ = ∑ w : Fin n, deg w * ((anc w).card : ℝ) := by
          apply Finset.sum_congr rfl
          intro w _
          rw [Finset.sum_const, nsmul_eq_mul, mul_comm]
  refine ⟨heq, ?_⟩
  rw [heq, Finset.sum_mul]
  apply Finset.sum_le_sum
  intro w _
  exact mul_le_mul_of_nonneg_left (hdepth w) (hdeg w)

noncomputable def stdVert {V : Type*} [DecidableEq V] (v : V) : V → ℝ :=
  Pi.single v 1

theorem overlay_lifted_routing_conservation {V : Type*} [DecidableEq V] {m : ℕ}
    (Bt : (Fin m → ℝ) →ₗ[ℝ] (V → ℝ))
    (h1 h2 : ℕ) (u1 u2 : ℕ → V) (W1 W2 : ℕ → (Fin m → ℝ))
    (hW1 : ∀ i < h1, Bt (W1 i) = stdVert (u1 (i + 1)) - stdVert (u1 i))
    (hW2 : ∀ i < h2, Bt (W2 i) = stdVert (u2 (i + 1)) - stdVert (u2 i))
    (hroot : u1 h1 = u2 h2) :
    Bt ((∑ i ∈ Finset.range h1, W1 i) - (∑ i ∈ Finset.range h2, W2 i))
      = stdVert (u2 0) - stdVert (u1 0) := by
  have ht1 : Bt (∑ i ∈ Finset.range h1, W1 i) = stdVert (u1 h1) - stdVert (u1 0) := by
    rw [map_sum]
    have hcongr : ∑ i ∈ Finset.range h1, Bt (W1 i)
        = ∑ i ∈ Finset.range h1, (stdVert (u1 (i + 1)) - stdVert (u1 i)) := by
      apply Finset.sum_congr rfl
      intro i hi
      exact hW1 i (Finset.mem_range.mp hi)
    rw [hcongr, Finset.sum_range_sub (fun i => stdVert (u1 i)) h1]
  have ht2 : Bt (∑ i ∈ Finset.range h2, W2 i) = stdVert (u2 h2) - stdVert (u2 0) := by
    rw [map_sum]
    have hcongr : ∑ i ∈ Finset.range h2, Bt (W2 i)
        = ∑ i ∈ Finset.range h2, (stdVert (u2 (i + 1)) - stdVert (u2 i)) := by
      apply Finset.sum_congr rfl
      intro i hi
      exact hW2 i (Finset.mem_range.mp hi)
    rw [hcongr, Finset.sum_range_sub (fun i => stdVert (u2 i)) h2]
  rw [map_sub, ht1, ht2, hroot]
  abel

end Route1.Subtree
