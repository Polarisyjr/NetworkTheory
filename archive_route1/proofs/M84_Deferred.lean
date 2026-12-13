import Mathlib.Tactic

namespace Route1.Deferred

theorem split_weight (a x y : ℝ) :
    a*(x+y) = a*x+a*y := mul_add a x y

theorem pending_bound (I : Finset ℕ) (f : ℕ → ℝ) (L J : ℝ)
    (hj : 0 < J) (hl : 0 < L) (hn : (I.card : ℝ) ≤ L)
    (h : ∀ i ∈ I, f i ≤ 1/(128*J*L)) :
    ∑ i ∈ I, f i ≤ 1/(128*J) := by
  calc
    _ ≤ ∑ _i ∈ I, 1/(128*J*L) := Finset.sum_le_sum h
    _ = (I.card : ℝ)*(1/(128*J*L)) := by simp
    _ ≤ L*(1/(128*J*L)) := mul_le_mul_of_nonneg_right hn (by positivity)
    _ = _ := by field_simp; ring

theorem work_bound (F L J A : ℝ) (hj : 0 < J) (hl : 0 < L)
    (h : F*(1/(128*J*L)) ≤ L*A) : F ≤ 128*J*L^2*A := by
  rw [← mul_div_assoc, mul_one, div_le_iff₀ (by positivity : 0 < 128*J*L)] at h
  nlinarith

end Route1.Deferred
