import Mathlib.Tactic

namespace Route1.Influence

theorem omitted_row (a b leak W J beta : ℝ)
    (hb : 1 ≤ beta) (hw : 0 ≤ W) (hj : 0 < J)
    (hl : leak ≤ 2*W) (hr : J*|a| ≤ 2*W)
    (hq : J*|b| ≤ beta*leak) :
    J*|a-b| ≤ 4*beta*W := by
  have h := mul_le_mul_of_nonneg_left (abs_sub a b) hj.le
  nlinarith [mul_le_mul_of_nonneg_left hl (by linarith : 0 ≤ beta),
    mul_le_mul_of_nonneg_right hb hw]

theorem sum_max (U : Finset ℕ) (f g : ℕ → ℝ) (W : ℝ)
    (hw : 0 ≤ W) (hm : ∀ i ∈ U, f i ≤ g i*W)
    (ht : ∑ i ∈ U, g i ≤ 2) : ∑ i ∈ U, f i ≤ 2*W := by
  calc
    _ ≤ ∑ i ∈ U, g i*W := Finset.sum_le_sum hm
    _ = (∑ i ∈ U, g i)*W := (Finset.sum_mul U g W).symm
    _ ≤ _ := mul_le_mul_of_nonneg_right ht hw

end Route1.Influence
