import M197_Levels

namespace Route1.Capture
open Finset Classical Lazy Decision Levels
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {d : ℝ}

def square (x : I → ℝ) (i : I) := (max (x i) 0)^2

theorem contraction (u v b : ℝ) :
    |max (u-b) 0-max (v-b) 0| ≤ |u-v| := by
  rw [abs_le]
  have h := le_abs_self (u-v)
  have g := neg_le_abs (u-v)
  simp only [max_def]
  split_ifs <;> constructor <;> linarith

theorem edge (x y p b : ℝ) (hp : 0 < p) :
    16*p*|max ((max x 0)^2-b) 0-max ((max y 0)^2-b) 0| ≤
      128*(x-y)^2+p^2*((max x 0)^2+(max y 0)^2) := by
  let u := max x 0
  let v := max y 0
  have c : |u-v| ≤ |x-y| := by simpa [u,v] using contraction x y 0
  have h := contraction (u^2) (v^2) b
  rw [show u^2-v^2 = (u-v)*(u+v) by ring,abs_mul,
    abs_of_nonneg (add_nonneg (le_max_right x 0) (le_max_right y 0))] at h
  apply (mul_le_mul_of_nonneg_left (h.trans (mul_le_mul_of_nonneg_right c
    (add_nonneg (le_max_right x 0) (le_max_right y 0)))) (show 0 ≤ 16*p by positivity)).trans
  have s := sq_nonneg (16*|x-y|-p*(u+v))
  rw [← sq_abs (x-y)]
  change _ ≤ 128*|x-y|^2+p^2*(u^2+v^2)
  linarith [sq_nonneg (p*(u-v))]

variable (G : Graph I E d)
theorem bound (x : I → ℝ) (p b : ℝ) (hp : 0 < p) (hd : 0 < d)
    (small : 128*energy G x < p^2*d*∑ i, (x i)^2)
    (sign : (∑ i, (x i)^2) ≤ 2*∑ i, square x i) :
    4*variation G (clip (square x) b) < p*d*∑ i, square x i := by
  have h := sum_le_sum (s := univ) fun e _ => edge (x (G.u e)) (x (G.v e)) p b hp
  rw [sum_add_distrib,← mul_sum,← mul_sum,← mul_sum] at h
  have c := mul_le_mul_of_nonneg_left (incidence G (fun i => max (x i) 0)) (sq_nonneg p)
  have z := mul_le_mul_of_nonneg_left sign (show 0 ≤ p^2*d by positivity)
  apply lt_of_mul_lt_mul_left _ (show 0 ≤ 4*p by positivity)
  have y := sum_nonneg (s := univ) fun i _ => sq_nonneg (max (x i) 0)
  have t := mul_nonneg (show 0 ≤ p^2*d by positivity) y
  unfold energy diff at small
  unfold variation diff clip square
  unfold square at z
  linarith

theorem capture (x : I → ℝ) (p b : ℝ) (hp : 0 < p) (hd : 0 < d)
    (small : 128*energy G x < p^2*d*∑ i, (x i)^2)
    (sign : (∑ i, (x i)^2) ≤ 2*∑ i, square x i)
    (R : Finset I) (live : ∀ i, i ∉ R → x i = 0)
    (hb : 0 ≤ b) (floor : 8*size R*b = ∑ i, (x i)^2) :
    ∃ a ∈ univ.image (square x), b < a ∧
      (∑ i, square x i) ≤ 2*mass (level (square x) a) (square x) ∧
      variation G (mark (level (square x) a)) ≤ p*d*size (level (square x) a) := by
  have h := bound G x p b hp hd small sign
  have sub : (∑ i, (square x i-mark R i*b)) ≤ ∑ i, clip (square x) b i := by
    apply sum_le_sum
    intro i _
    by_cases hi : i ∈ R
    · simp only [mark,if_pos hi,one_mul,clip]; exact le_max_left _ _
    · simp [mark,hi,square,live i hi,clip]
  rw [sum_sub_distrib,← sum_mul] at sub
  change (∑ i, square x i)-size R*b ≤ _ at sub
  have r : 0 < p*d := by positivity
  have cost : variation G (clip (square x) b) <
      p*d*((∑ i, clip (square x) b i)-(∑ i, square x i)/2) := by
    have h' : (∑ i, square x i) ≤ 4*((∑ i, clip (square x) b i)-(∑ i, square x i)/2) := by
      linarith
    linarith [mul_le_mul_of_nonneg_left h' r.le]
  have y : 0 ≤ ∑ i, square x i := sum_nonneg fun _ _ => sq_nonneg _
  obtain ⟨a,m,l,u,v⟩ := scan G (square x) (p*d) _ r (by positivity) b hb cost
  exact ⟨a,m,l,by linarith,v⟩

end
end Route1.Capture
