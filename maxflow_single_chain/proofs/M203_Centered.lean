import M202_Replay

namespace Route1.Centered
open Finset Classical Lazy Decision Levels Replay AdaptiveRound
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {d : ℝ}

def mean (R : Finset I) (x : I → ℝ) := (∑ i ∈ R, x i)/(R.card:ℝ)
def center (R : Finset I) (x : I → ℝ) (i : I) :=
  if i ∈ R then x i - mean R x else 0
def rows (F : I → I → ℝ) (R : Finset I) (i j : I) := center R (fun k => F k j) i

theorem total (R : Finset I) (x : I → ℝ) : ∑ i, center R x i = 0 := by
  simp only [center,← sum_filter,filter_mem_eq_inter,univ_inter,sum_sub_distrib,
    sum_const,nsmul_eq_mul,mean]
  by_cases h : R = ∅
  · simp [h]
  rw [mul_div_cancel₀ _ (show (R.card:ℝ) ≠ 0 by exact_mod_cast card_ne_zero.mpr (nonempty_iff_ne_empty.mpr h)),
    sub_self]

theorem combine (F : I → I → ℝ) (R : Finset I) (w : I → ℝ) (i : I) :
    center R (fun v => ∑ j, F v j*w j) i = ∑ j, rows F R i j*w j := by
  by_cases hi : i ∈ R
  · simp only [rows,center,if_pos hi,mean,sub_mul,sum_sub_distrib,div_mul_eq_mul_div,
      ← sum_div, sum_mul]
    rw [sum_comm (s := R)]
  simp [rows,center,hi]

theorem signs (G : Graph I E d) (hd : 0 < d) (L : List (Finset I)) (R : Finset I)
    (g : I → Bool) :
    center R (run G L (fun j => Signs.r g j)) =
      Projected.project (rows (matrix G L) R) g := by
  funext i
  rw [show run G L (fun j => Signs.r g j) =
    fun v => ∑ j, matrix G L v j*Signs.r g j from funext (project G hd L _),combine]
  rfl

theorem rectangle (a : I → I → ℝ) (X : Finset I) (small : phi a ≤ 1/16) :
    4*(∑ i ∈ X, ∑ j ∈ X, a i j) ≤ X.card := by
  by_cases hx : X = ∅
  · simp [hx]
  let k := (X.card:ℝ)
  have pos : 0 < k := by unfold k; exact_mod_cast card_pos.mpr (nonempty_iff_ne_empty.mpr hx)
  have en : (∑ i ∈ X, ∑ j ∈ X, (a i j)^2) ≤ 1/16 := by
    refine le_trans ?_ small
    unfold phi Probe.norm
    apply le_trans _ (sum_le_sum_of_subset_of_nonneg (subset_univ X)
      (fun _ _ _ => sum_nonneg fun _ _ => sq_nonneg _))
    exact sum_le_sum fun i _ => sum_le_sum_of_subset_of_nonneg (subset_univ X)
      (fun _ _ _ => sq_nonneg _)
  have line (i j) : 8*k*a i j ≤ 16*k^2*(a i j)^2+1 := by
    linarith [sq_nonneg (4*k*a i j-1)]
  have h := sum_le_sum (s := X) fun i _ => sum_le_sum (s := X) fun j _ => line i j
  simp only [sum_add_distrib,← mul_sum,sum_const,nsmul_eq_mul,mul_one] at h
  apply le_of_mul_le_mul_left _ pos
  have y := mul_le_mul_of_nonneg_left en (show 0 ≤ k^2 by positivity)
  unfold k at *
  linarith

end
end Route1.Centered
