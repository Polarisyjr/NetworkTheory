import M200_Projected

namespace Route1.Kernel
open Finset Classical Lazy Decision Levels Terminal
noncomputable section
variable {I E V : Type} [Fintype I] [Fintype E] [Fintype V] {d : ℝ}
variable (G : Graph I E d)

def avg (x : I → ℝ) (i : I) := x i - net G.u G.v (diff G x) i / (2*d)

omit [Fintype I] in
theorem step (hd : 0 < d) (x : I → ℝ) : update G x (avg G x) := by
  intro i
  unfold avg
  field_simp

omit [Fintype I] in
theorem lower (hd : 0 < d) (x : I → ℝ) (pos : ∀ i, 0 ≤ x i) (i : I) :
    0 ≤ avg G x i := by
  have h := mul_le_mul_of_nonneg_right (G.degree i) (pos i)
  unfold avg
  rw [sub_nonneg,div_le_iff₀ (by positivity)]
  apply le_trans _ (h.trans (show d*x i ≤ x i*(2*d) by nlinarith [pos i]))
  unfold net collect
  rw [add_mul,sum_mul,sum_mul,← sum_sub_distrib,← sum_add_distrib]
  apply sum_le_sum
  intro e _
  unfold diff
  split_ifs <;> simp only [one_mul,zero_mul] <;>
    (try simp_all only [one_mul,zero_mul]) <;> linarith [pos i,pos (G.u e),pos (G.v e)]

omit [Fintype I] in
theorem linear (hd : 0 < d) (F : I → V → ℝ) (w : V → ℝ) :
    avg G (fun i => ∑ j, F i j*w j) =
    fun i => ∑ j, avg G (fun k => F k j) i*w j := by
  funext i
  have h := step G hd (fun i => ∑ j, F i j*w j) i
  have g := sum_congr (s₁ := univ) rfl (fun j _ => congrArg (fun z => z*w j)
    (step G hd (fun k => F k j) i))
  simp only [mul_assoc,← mul_sum,sub_mul,sum_sub_distrib] at g
  unfold net collect diff at h g
  simp only [one_mul,ite_mul,zero_mul,sub_mul,sum_sub_distrib] at g h
  have ex (u : E → I) :
      (∑ j, ∑ e, if u e = i then (F (G.u e) j*w j-F (G.v e) j*w j) else 0) =
      ∑ e, if u e = i then (∑ j, F (G.u e) j*w j)-(∑ j, F (G.v e) j*w j) else 0 := by
    rw [sum_comm]
    apply sum_congr rfl
    intro e _
    split <;> simp_all only [if_true,if_false,sum_sub_distrib,sum_const_zero]
  simp only [sum_mul,ite_mul,zero_mul,sub_mul,← mul_assoc] at g
  rw [ex,ex] at g
  have z := mul_left_cancel₀ (show (2:ℝ)*d ≠ 0 by positivity) (h.trans g.symm)
  linarith only [z]

omit [Fintype I] in
theorem unit (hd : 0 < d) (x : I → ℝ) (box : ∀ i, 0 ≤ x i ∧ x i ≤ 1) (i : I) :
    0 ≤ avg G x i ∧ avg G x i ≤ 1 := by
  refine ⟨lower G hd x (fun j => (box j).1) i,?_⟩
  have a := lower G hd (fun j => 1-x j) (fun j => sub_nonneg.mpr (box j).2) i
  have h (e : E) : diff G (fun j => 1-x j) e = -diff G x e := by unfold diff; ring
  unfold avg net collect at *
  have neg (p : Prop) [Decidable p] (y : ℝ) : (if p then -y else 0) = -(if p then y else 0) := by split <;> simp
  simp only [h,one_mul,neg, sum_neg_distrib,show ∀ u v : ℝ, -u - -v = -(u-v) from fun u v => by ring,neg_div] at a
  simp only [one_mul]
  linarith

theorem crossing (hd : 0 < d) (x : I → ℝ) (box : ∀ i, 0 ≤ x i ∧ x i ≤ 1) (X : Finset I) :
    2*d*((∑ i ∈ X, x i)-(∑ i ∈ X, avg G x i)) ≤ variation G (mark X) := by
  have h := pairing G x _ (step G hd x) (mark X)
  simp only [mark,mul_ite,mul_one,mul_zero,← sum_filter,filter_mem_eq_inter,univ_inter,
    sum_sub_distrib] at h
  rw [h]
  apply sum_le_sum
  intro e _
  apply le_trans (le_abs_self _)
  rw [abs_mul]
  apply mul_le_of_le_one_left (abs_nonneg _)
  unfold diff
  rw [abs_le]
  constructor <;> linarith [(box (G.u e)).1,(box (G.u e)).2,(box (G.v e)).1,(box (G.v e)).2]

end
end Route1.Kernel
