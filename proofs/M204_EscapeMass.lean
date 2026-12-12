import M203_Centered

namespace Route1.EscapeMass
open Finset Classical Lazy Decision Levels Replay AdaptiveRound Centered
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {d : ℝ}

variable (G : Graph I E d) (L : List (Finset I)) (R X : Finset I)
theorem escaped (hd : 0 < d) (inside : X ⊆ R) (half : 2*X.card ≤ R.card)
    (small : phi (rows (matrix G L) R) ≤ 1/16) :
    4*(∑ i ∈ X, run G L (mark X) i) ≤ 3*(X.card:ℝ) := by
  by_cases hn : R = ∅
  · simp [show X = ∅ from subset_empty.mp (hn ▸ inside)]
  let v := run G L (mark X)
  obtain ⟨box,total,_⟩ := Replay.walk G hd L X
  have sum : (∑ i ∈ R, v i) ≤ (X.card:ℝ) :=
    (sum_le_sum_of_subset_of_nonneg (subset_univ _) (fun i _ _ => (box i).1)).trans_eq total
  have m : mean R v ≤ 1/2 := by
    have rp : (0:ℝ) < R.card := by exact_mod_cast card_pos.mpr (nonempty_iff_ne_empty.mpr hn)
    rw [Centered.mean,div_le_iff₀ rp]
    linarith [show 2*(X.card:ℝ) ≤ R.card by exact_mod_cast half]
  have row (i) (hi : i ∈ X) :
      v i - mean R v = ∑ j ∈ X, rows (matrix G L) R i j := by
    have p : v = fun k => ∑ j, matrix G L k j*mark X j := funext (project G hd L _)
    have e : center R v i = ∑ j, rows (matrix G L) R i j * mark X j := by
      rw [p,combine]
    simpa only [center,if_pos (inside hi),mark,mul_ite,mul_one,mul_zero,← sum_filter,
        filter_mem_eq_inter,univ_inter] using e
  have b := rectangle _ X small
  rw [← sum_congr rfl row, sum_sub_distrib,sum_const,nsmul_eq_mul] at b
  change 4*(∑ i ∈ X, v i) ≤ _
  linarith [mul_le_mul_of_nonneg_left m (Nat.cast_nonneg (α := ℝ) X.card)]

-- Boundary in the original node, including edges lost before this test.
theorem original (hd : 0 < d) (inside : X ⊆ R) (half : 2*X.card ≤ R.card)
    (small : phi (rows (matrix G L) R) ≤ 1/16) (t : ℕ) (time : L.length ≤ t) :
    d*X.card ≤ 2*(t:ℝ)*variation G (mark X) := by
  have a := escaped G L R X hd inside half small
  have b := (Replay.walk G hd L X).2.2.trans
    (mul_le_mul_of_nonneg_right (Nat.cast_le.mpr time) (positive G (mark X)))
  linarith [mul_le_mul_of_nonneg_left a hd.le]

end
end Route1.EscapeMass
