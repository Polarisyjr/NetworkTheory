import M198_Capture

namespace Route1.SweepCut
open Finset Classical Lazy Decision Levels Capture
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {d : ℝ}

theorem sides (x : I → ℝ) (R : Finset I) (live : ∀ i, i ∉ R → x i = 0)
    (center : ∑ i, x i = 0) (b t : ℝ) (pos : 0 < b) (above : b ≤ t)
    (floor : 8*size R*b = ∑ i, (x i)^2) :
    level (square x) t ⊆ R ∧ 9*size (level (square x) t) ≤ 8*size R := by
  let S := level (square x) t
  let z := Real.sqrt b
  have sq : z^2 = b := Real.sq_sqrt pos.le
  have zp : 0 < z := Real.sqrt_pos.mpr pos
  have large (i) (hi : i ∈ S) : z ≤ x i := by
    have g : t ≤ (max (x i) 0)^2 := (mem_filter.mp hi).2
    by_cases h : 0 ≤ x i
    · rw [max_eq_left h] at g
      nlinarith
    · rw [max_eq_right (le_of_not_ge h)] at g
      nlinarith
  have sub : S ⊆ R := by
    intro i hi
    by_contra h
    have l := large i hi
    rw [live i h] at l
    linarith
  refine ⟨sub,?_⟩
  have pt (i) : 81*b*mark S i ≤ (x i)^2+16*z*x i+64*b*mark R i := by
    by_cases h : i ∈ S
    · simp only [mark,if_pos h,if_pos (sub h),mul_one]
      nlinarith [large i h]
    · by_cases r : i ∈ R
      · simp only [mark,if_neg h,if_pos r,mul_zero,mul_one]
        linarith [sq_nonneg (x i+8*z)]
      · simp [mark,h,r,live i r]
  have u := sum_le_sum (s := univ) fun i _ => pt i
  simp only [sum_add_distrib,← mul_sum,center,mul_zero,add_zero,← floor] at u
  apply le_of_mul_le_mul_left _ pos
  unfold size at *
  linarith

def good (G : Graph I E d) (x : I → ℝ) (p b : ℝ) :=
  (univ.image (square x)).filter fun t =>
    b ≤ t ∧ variation G (mark (level (square x) t)) ≤ p*d*size (level (square x) t)

def cert (G : Graph I E d) (x : I → ℝ) (R : Finset I) (p : ℝ) (S : Finset I) :=
  S.Nonempty ∧ S ⊆ R ∧ 9*size S ≤ 8*size R ∧ variation G (mark S) ≤ p*d*size S ∧
    (∑ i, (x i)^2) ≤ 4*mass S (fun i => (x i)^2)

variable (G : Graph I E d)
theorem first (x : I → ℝ) (R : Finset I) (live : ∀ i, i ∉ R → x i = 0)
    (center : ∑ i, x i = 0) (p b : ℝ) (hp : 0 < p) (hd : 0 < d)
    (small : 128*energy G x < p^2*d*∑ i, (x i)^2)
    (sign : (∑ i, (x i)^2) ≤ 2*∑ i, square x i)
    (hb : 0 < b) (floor : 8*size R*b = ∑ i, (x i)^2) :
    ∃ ne : (good G x p b).Nonempty,
      cert G x R p (level (square x) ((good G x p b).min' ne)) := by
  obtain ⟨a,m,l,u,v⟩ := capture G x p b hp hd small sign R live hb.le floor
  have ma : a ∈ good G x p b := mem_filter.mpr ⟨m,l.le,v⟩
  have ne : (good G x p b).Nonempty := ⟨a,ma⟩
  let t := (good G x p b).min' ne
  have mt : t ∈ good G x p b := min'_mem _ _
  have ta : t ≤ a := min'_le _ _ ma
  obtain ⟨_,bt,width⟩ := mem_filter.mp mt
  obtain ⟨sub,balance⟩ := sides x R live center b t hb bt floor
  obtain ⟨i,_,hi⟩ := mem_image.mp m
  refine ⟨ne,⟨i,mem_filter.mpr ⟨mem_univ _,ta.trans hi.ge⟩⟩,sub,balance,width,?_⟩
  have h : mass (level (square x) a) (square x) ≤
      mass (level (square x) t) (fun j => (x j)^2) := by
    apply sum_le_sum
    intro j _
    by_cases h : a ≤ square x j
    · simp only [mark,level,mem_filter,mem_univ,true_and,if_pos h,if_pos (ta.trans h),one_mul]
      unfold square
      rw [max_def]
      split <;> nlinarith
    · simp only [mark,level,mem_filter,mem_univ,true_and,if_neg h,zero_mul]
      split <;> simp [sq_nonneg]
  linarith

end
end Route1.SweepCut
