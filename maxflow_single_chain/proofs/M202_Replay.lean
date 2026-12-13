import M201_Kernel

namespace Route1.Replay
open Finset Classical Lazy Decision Levels Terminal Kernel
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {d : ℝ}
variable (G : Graph I E d)

def edges (R : Finset I) := univ.filter fun e => G.u e ∈ R ∧ G.v e ∈ R

omit [Fintype I] in
theorem restrict (R : Finset I) (f : E → ℝ) (pos : ∀ e, 0 ≤ f e) :
    ∑ e : ↥(edges G R), f e.val ≤ ∑ e, f e := by
  rw [Finset.sum_coe_sort]
  exact sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun i _ _ => pos i)

def induced (R : Finset I) : Graph I ↥(edges G R) d where
  u e := G.u e.val
  v e := G.v e.val
  degree i := by
    apply le_trans _ (G.degree i)
    unfold collect
    apply add_le_add
    · exact restrict G R (fun e => if G.u e = i then 1*1 else 0) (by intro e; dsimp only; split <;> simp)
    · exact restrict G R (fun e => if G.v e = i then 1*1 else 0) (by intro e; dsimp only; split <;> simp)

-- L stores just the live sets at actual averaging rounds, newest first.
def run : List (Finset I) → (I → ℝ) → (I → ℝ)
  | [], x => x
  | R :: L, x => avg (induced G R) (run L x)

def matrix (L : List (Finset I)) (i j : I) :=
  run G L (fun v => if v = j then 1 else 0) i

theorem project (hd : 0 < d) (L : List (Finset I)) (x : I → ℝ) (i : I) :
    run G L x i = ∑ j, matrix G L i j*x j := by
  induction L generalizing i with
  | nil => simp [run,matrix]
  | cons R L ih =>
    have eq : run G L x = fun i => ∑ j, matrix G L i j*x j := funext ih
    rw [run,eq,linear _ hd]
    rfl

theorem walk (hd : 0 < d) (L : List (Finset I)) (X : Finset I) :
    let x := run G L (mark X)
    (∀ i, 0 ≤ x i ∧ x i ≤ 1) ∧ (∑ i, x i) = X.card ∧
      2*d*((X.card:ℝ)-(∑ i ∈ X, x i)) ≤ L.length*variation G (mark X) := by
  induction L with
  | nil =>
    simp [run,mark,← sum_filter]
    intro i; split <;> norm_num
  | cons R L ih =>
    obtain ⟨box,mass,bill⟩ := ih
    refine ⟨unit _ hd _ box, (preserve _ hd _ _ (step (induced G R) hd _)).symm.trans mass,?_⟩
    have h := crossing (induced G R) hd _ box X
    have k : variation (induced G R) (mark X) ≤ variation G (mark X) :=
      restrict G R (fun e => |diff G (mark X) e|) (fun _ => abs_nonneg _)
    simp only [run,List.length_cons,Nat.cast_add,Nat.cast_one]
    linarith

end
end Route1.Replay
