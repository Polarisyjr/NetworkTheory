import M199_SweepCut

namespace Route1.Projected
open Finset Classical Lazy Levels Decision Capture SweepCut Probe
noncomputable section
variable {I E V : Type} [Fintype I] [Fintype E] [Fintype V] {d : ℝ}

def side (x : I → ℝ) :=
  if (∑ i, square (fun j => -x j) i) ≤ ∑ i, square x i then x else (fun i => -x i)

theorem heavier (x : I → ℝ) : (∑ i, (side x i)^2) ≤ 2*∑ i, square (side x) i := by
  have step (i) : (x i)^2 = square x i + square (fun j => -x j) i := by
    simp only [square,max_def]
    split_ifs <;> nlinarith
  have h := sum_congr (s₁ := univ) rfl (fun i _ => step i)
  rw [sum_add_distrib] at h
  unfold side
  split
  · linarith
  · simp only [neg_sq]
    linarith

theorem sq (x : I → ℝ) (i : I) : (side x i)^2 = (x i)^2 := by
  unfold side
  split <;> simp

def project (a : I → V → ℝ) (g : V → Bool) (i : I) := Signs.scalar (a i) univ g

variable (G : Graph I E d) (a : I → V → ℝ) (g : V → Bool)
theorem projectedEnergy :
    energy G (side (project a g)) = ∑ e, val (row G a) g e := by
  apply sum_congr rfl
  intro e _
  unfold diff side
  split <;> simp only [project,Probe.val,row,Signs.scalar,sub_mul,sum_sub_distrib]
  ring

-- The result is tied to the first accepted level of the actual signed
-- projection. Outside R all rows were already zero before the step.
theorem remove (R : Finset I) (live : ∀ i, i ∉ R → ∀ j, a i j = 0)
    (center : ∀ j, ∑ i, a i j = 0) (p b : ℝ) (hp : 0 < p) (hd : 0 < d)
    (failed : 128*walk G a g < p^2*∑ i, val a g i)
    (floor : 8*size R*b = ∑ i, val a g i) :
    let x := side (project a g)
    ∃ ne : (good G x p b).Nonempty,
      let S := level (square x) ((good G x p b).min' ne)
      cert G x R p S ∧
      ∀ (y : I → V → ℝ) (mu : V → ℝ),
        (∀ i j, y i j = if i ∈ R ∧ i ∉ S then a i j-mu j else 0) →
        (∀ j, ∑ i, y i j = 0) →
        Outcome G a (p^2) g 0 (mark (Rᶜ ∪ S)) y := by
  let x := side (project a g)
  have e (i) : (x i)^2 = val a g i := sq (project a g) i
  have l (i) (hi : i ∉ R) : x i = 0 := by
    unfold x side
    split <;> simp [project,Signs.scalar,live i hi]
  have h : ∑ i, project a g i = 0 := by
    unfold project Signs.scalar
    rw [sum_comm]
    simp only [← sum_mul,center,zero_mul,sum_const_zero]
  have c : ∑ i, x i = 0 := by
    unfold x side
    split <;> simp [h]
  have n : 0 < ∑ i, val a g i := pos_of_mul_pos_right
    ((mul_nonneg (by norm_num) (Decision.nonneg G a hd g)).trans_lt failed) (sq_nonneg _)
  have f : 0 < b := by
    have z : 0 ≤ size R := sum_nonneg fun i _ => by unfold mark; split <;> norm_num
    exact pos_of_mul_pos_right (floor.symm ▸ n : 0 < 8*size R*b) (by positivity)
  have cost : 128*energy G x < p^2*d*∑ i, (x i)^2 := by
    unfold walk at failed
    rw [← mul_div_assoc,div_lt_iff₀ hd] at failed
    simp_rw [e]
    rw [show energy G x = _ from projectedEnergy G a g]
    linarith
  have fl : 8*size R*b = ∑ i, (x i)^2 := by simp_rw [e]; exact floor
  obtain ⟨ne,ok⟩ := first G x R l c p b hp hd cost (heavier _) f fl
  refine ⟨ne,ok,?_⟩
  intro y mu after cy
  let S := level (square x) ((good G x p b).min' ne)
  apply Outcome.remove (Rᶜ ∪ S) y mu _ _ cy
  · have u : (∑ i, (x i)^2) ≤ 4*mass S (fun i => (x i)^2) := ok.2.2.2.2
    unfold mass at u
    simp_rw [e] at u
    apply u.trans
    apply mul_le_mul_of_nonneg_left _ (by norm_num)
    apply sum_le_sum
    intro i _
    apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
    by_cases hi : i ∈ S
    · simp [mark,hi]
    · simp only [mark,if_neg hi]; split <;> norm_num
  · intro i j
    rw [after]
    by_cases hi : i ∈ R <;> by_cases si : i ∈ S <;> simp [hi,si]

end
end Route1.Projected
