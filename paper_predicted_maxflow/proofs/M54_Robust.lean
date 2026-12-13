import Mathlib.Tactic

namespace Route1.Robust

theorem rounded_margin (K g mid rounded target m : ℝ)
    (hc : K/2 ≤ g-rounded) (hf : g-target ≤ K/8)
    (hr : mid-rounded ≤ m) (hm : 8*m ≤ K) :
    K/4 ≤ target-mid := by linarith

/-- Apply the bound on ridge leverage in the direction of the
unknown parameter offset, then compare squared mass to absolute mass. -/
theorem ridge_max_bound (b M L S Z : ℝ)
    (hm : 0 < M) (hr : 8*b*M^2 ≤ S+Z)
    (hz : Z ≤ S) (hs : S ≤ M*L) :
    4*b*M ≤ L := by
  apply le_of_mul_le_mul_left _ hm
  nlinarith

/-- Dropping high-leverage rows leaves a sum that is positive despite
a bounded number of negative entries. -/
theorem robust_sum {ι : Type*} [Fintype ι] (v : ι → ℝ) (bad : Finset ι)
    (M : ℝ) (hm : ∀ i, |v i| ≤ M)
    (good : ∀ i, i ∉ bad → 0 ≤ v i)
    (hL : 0 < ∑ i, |v i|) (hb : 4*(bad.card:ℝ)*M ≤ ∑ i, |v i|) :
    0 < ∑ i, v i := by
  classical
  have hs : ∑ i, (|v i|-v i) ≤ ∑ i, if i ∈ bad then 2*M else 0 := by
    apply Finset.sum_le_sum
    intro i _
    by_cases hi : i ∈ bad
    · rw [if_pos hi]
      linarith [hm i, neg_le_abs (v i)]
    · rw [if_neg hi, abs_of_nonneg (good i hi)]
      linarith
  rw [Finset.sum_sub_distrib, ← Finset.sum_filter] at hs
  simp only [Finset.filter_mem_eq_inter, Finset.univ_inter, Finset.sum_const,
    nsmul_eq_mul] at hs
  linarith

theorem ridge_determinant_drop (D D' ell b : ℝ) (hd : 0 < D)
    (hupdate : D' = D*(1-ell)) (high : 1/(8*b) < ell) :
    D' < D*(1-1/(8*b)) := by
  rw [hupdate]
  exact mul_lt_mul_of_pos_left (by linarith) hd

end Route1.Robust
