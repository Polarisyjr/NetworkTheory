import M203_Centered

namespace Route1.ActiveRows
open Finset Classical Lazy Decision Replay Centered Terminal Kernel
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {d : ℝ}
variable (G : Graph I E d) (R : Finset I)

omit [Fintype I] in
theorem ends (e : ↥(edges G R)) :
    (induced G R).u e ∈ R ∧ (induced G R).v e ∈ R :=
  (mem_filter.mp e.property).2

omit [Fintype I] in
theorem unchanged (x : I → ℝ) (i : I) (hi : i ∉ R) :
    avg (induced G R) x i = x i := by
  have u (e : ↥(edges G R)) : (induced G R).u e ≠ i := fun eq => hi (eq ▸ (ends G R e).1)
  have v (e : ↥(edges G R)) : (induced G R).v e ≠ i := fun eq => hi (eq ▸ (ends G R e).2)
  simp [avg,net,collect,u,v]

theorem commute (hd : 0 < d) (x : I → ℝ) :
    update (induced G R) (center R x) (center R (avg (induced G R) x)) := by
  let y := avg (induced G R) x
  have eq : Centered.mean R x = Centered.mean R y := by
    have sum := preserve (induced G R) hd x y (step _ hd x)
    have out : (∑ i ∈ Rᶜ, y i) = ∑ i ∈ Rᶜ, x i :=
      sum_congr rfl fun i hi => unchanged G R x i (mem_compl.mp hi)
    have a := sum_add_sum_compl R x
    have b := sum_add_sum_compl R y
    rw [out] at b
    unfold Centered.mean
    congr 1
    linarith
  have diffEq : diff (induced G R) (center R x) = diff (induced G R) x := by
    funext e
    simp only [diff,center,if_pos (ends G R e).1,if_pos (ends G R e).2]
    ring
  intro i
  rw [diffEq,← step _ hd x i]
  by_cases hi : i ∈ R
  · simp only [center,if_pos hi,eq,y]
    ring
  simp [center,hi,unchanged G R x i hi]

theorem average (hd : 0 < d) (L : List (Finset I)) (j : I) :
    update (induced G R)
      (fun i => rows (matrix G L) R i j) (fun i => rows (matrix G (R::L)) R i j) :=
  commute G R hd (fun i => matrix G L i j)

omit [Fintype I] in
theorem after (F : I → I → ℝ) (S : Finset I) :
    ∃ mu : I → ℝ, ∀ i j, rows F (R \ S) i j =
      if i ∈ R ∧ i ∉ S then rows F R i j-mu j else 0 := by
  refine ⟨fun j => Centered.mean (R \ S) (fun v => F v j) -
    Centered.mean R (fun v => F v j),?_⟩
  intro i j
  by_cases hi : i ∈ R <;> by_cases si : i ∈ S <;> simp [rows,center,hi,si]

theorem monotone (hd : 0 < d) (L : List (Finset I)) :
    AdaptiveRound.phi (rows (matrix G (R::L)) R) ≤ AdaptiveRound.phi (rows (matrix G L) R) := by
  have a := Lazy.mean (induced G R) hd _ _ (average G R hd L)
  have b := sum_nonneg (s := univ) (fun g _ => mul_nonneg (Probe.unit I)
    (Decision.nonneg (induced G R) (rows (matrix G L) R) hd g))
  linarith

end
end Route1.ActiveRows
