import Mathlib.Tactic

namespace Route1.Transfer

theorem available (z H W G : ℝ) (hz : |z| ≤ H)
    (hh : H ≤ 2*W+G) (hg : 0 ≤ G) :
    max 0 (|z|-2*W) ≤ G := by
  apply max_le hg
  linarith

theorem congestion (I : Finset ℕ) (q : ℕ → ℝ) (w : ℝ)
    (h : ∀ i ∈ I, |q i| ≤ w) :
    |∑ i ∈ I, q i| ≤ I.card*w := by
  calc
    _ ≤ ∑ i ∈ I, |q i| := Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ _i ∈ I, w := Finset.sum_le_sum h
    _ = _ := by simp

end Route1.Transfer
