import M247_SingleTrial

namespace Route1.Cutoff
open Classical Finset Accounts Experiment Execution Fibers Isolation OneTree SingleTrial
noncomputable section

def miss (L : ℝ) (o : Out) := if L < o.work then 1 else retry o

-- A single bound pays for both ordinary rejection and external interruption.
theorem pointwise (B : Budget) {tie L : ℝ} (pos : 0 ≤ tie)
    (low : 0 ≤ L) (high : L ≤ B.cap) (o : Out) :
    L*(miss L o-tie) ≤ grade B tie o := by
  unfold miss grade
  split
  · rename_i h
    exact le_max_of_le_left (le_trans (mul_le_of_le_one_right low (by linarith)) h.le)
  rcases le_total (retry o) tie with h|h
  · exact le_max_of_le_left ((mul_nonpos_of_nonneg_of_nonpos low (sub_nonpos.mpr h)).trans o.paid)
  exact le_max_of_le_right (mul_le_mul_of_nonneg_right high (sub_nonneg.mpr h))

variable {E : Type} [Fintype E] {r h : ℕ}

theorem truncated (B : Budget) (X : Set (E → ℝ)) (c : E → ℝ)
    (pos : 0 < r) (room : 8*Fintype.card E ≤ r)
    (T : Seed E r → Tree) (x : State h)
    (paths : ∀ z, Valid B (tie X c z) x (T z))
    {L : ℝ} (low : 0 ≤ L) (high : L ≤ B.cap) :
    L*(expected T (miss L)-1/8) ≤ score B x := by
  have h (z) : L*(avg (miss L) (T z)-tie X c z) ≤ score B x := by
    rw [← center]
    exact (Experiment.mono (pointwise B (bit_pos _) low high) (T z)).trans
      (coupled (bit_pos _) (paths z))
  exact (mul_le_mul_of_nonneg_left
    (sub_le_sub_left (Isolation.bound X c pos room) _) low).trans
      (integrate pos (fun z => avg (miss L) (T z)) (tie X c) h)

theorem group (Q : Params) (X : Set (E → ℝ)) (c : E → ℝ)
    (pos : 0 < r) (room : 8*Fintype.card E ≤ r)
    (T : Seed E r → Tree)
    (paths : ∀ z, Valid (budget Q) (tie X c z) (start Q) (T z))
    {L : ℝ} (low : 0 < L) (high : L ≤ (Q.S:ℝ)^4)
    (fit : 4*(ordinary Q+1) ≤ L) :
    expected T (miss L) ≤ 3/8 := by
  have h := truncated (budget Q) X c pos room T _ paths low.le high
  have a : score (budget Q) (start Q) ≤ ordinary Q+1 := by
    rw [start,open_score]
    exact add_le_add le_rfl (rare Q)
  apply le_of_mul_le_mul_left _ low
  linarith only [h,a,fit]

end
end Route1.Cutoff
