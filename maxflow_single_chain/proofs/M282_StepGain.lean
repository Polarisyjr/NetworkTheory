import M281_Tangent

namespace Route1.StepGain
open Tangent Finset
noncomputable section
variable {E : Type} [Fintype E] {τ J C η r : ℝ}
variable (s z h : E → ℝ)

-- z is the signed slack change. Pay by the sum of absolute motion,
-- allowing an overestimate C of the true cut capacity.
def bill := ∑ e, |z e| * h e
def logs (τ : ℝ) (s : E → ℝ) := ∑ e, barrier τ (s e)

theorem fromMotion (ht : 0 < τ) (hj : 1 ≤ J) (hh : ∀ e, 0 < h e)
    (near : ∀ e, |1/max (s e) τ-h e| ≤ h e/(16*J))
    (small : bill z h ≤ 1/8) :
    (∑ e, z e*h e) - bill z h/(16*J) - 2*(bill z h)^2 ≤
      logs τ (fun e => s e+z e) - logs τ s := by
  have pos (e) : 0 ≤ |z e| * h e := mul_nonneg (abs_nonneg _) (hh e).le
  have each (e) : |z e| * h e ≤ bill z h :=
    single_le_sum (s := univ) (fun j _ => pos j) (mem_univ e)
  have a := sum_le_sum (s := univ) fun e _ =>
    arc ht hj (hh e) (near e) ((each e).trans small)
  have b := sum_le_sum (s := univ) fun e _ =>
    mul_le_mul_of_nonneg_left (each e) (pos e)
  simp only [sum_sub_distrib,← sum_div,← mul_sum] at a
  rw [← sum_mul] at b
  simp_rw [← sq] at b
  unfold logs bill
  unfold bill at b
  linarith only [a,b]

theorem gain (ht : 0 < τ) (hj : 1 ≤ J) (hh : ∀ e, 0 < h e)
    (near : ∀ e, |1/max (s e) τ-h e| ≤ h e/(16*J))
    (width : bill z h ≤ η*C) (positive : 0 < η)
    (lo : 1/(16*J) ≤ η*C) (hi : η*C ≤ 1/(8*J))
    (pass : C/J < r) (linear : ℝ) (gradient : linear + ∑ e, z e*h e = η*r) :
    1/(32*J^2) ≤ linear + (logs τ (fun e => s e+z e) - logs τ s) := by
  have jp : 0 < J := by linarith
  have small : bill z h ≤ 1/8 :=
    (width.trans hi).trans (one_div_le_one_div_of_le (by norm_num) (by linarith))
  have a := fromMotion s z h ht hj hh near small
  have bp : 0 ≤ bill z h :=
    sum_nonneg (fun i _ => mul_nonneg (abs_nonneg _) (hh i).le)
  have b := div_le_div_of_nonneg_right width (show 0 ≤ 16*J by positivity)
  have c := (mul_le_mul width (width.trans hi) bp (bp.trans width))
  have d := mul_lt_mul_of_pos_left pass positive
  have e := mul_le_mul_of_nonneg_right lo (show 0 ≤ 1/(2*J) by positivity)
  rw [show 1/(16*J)*(1/(2*J)) = 1/(32*J^2) by ring] at e
  have f : 0 ≤ η*C/J := div_nonneg (bp.trans width) jp.le
  rw [show η*C/(16*J) = η*C/J/16 by ring] at b
  rw [show η*C*(1/(8*J)) = η*C/J/8 by ring] at c
  rw [show η*C*(1/(2*J)) = η*C/J/2 by ring] at e
  rw [← mul_div_assoc] at d
  linarith only [a,b,c,d,e,f,gradient]

end
end Route1.StepGain
