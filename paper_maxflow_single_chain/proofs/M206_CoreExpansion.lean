import M205_OuterPorts

namespace Route1.CoreExpansion
open Finset Classical Lazy Decision Levels Replay AdaptiveRound Centered OuterPorts
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {D : ℤ}
variable (G : Graph I E (D:ℝ)) (L : List (Finset I)) (R C : Finset I)

-- t counts ordinary decisions. There may be fewer than t averages.
theorem output (hd : 0 < D) (sub : C ⊆ R)
    (small : phi (rows (matrix G L) R) ≤ 1/16) (t : ℕ) (time : L.length ≤ t)
    (h : I → ℤ) (quiet : ∀ i ∈ C,
      HeightCut.q (core G C) h (8*t) (8*t) i ≤ 16*D)
    (X : Finset I) (inside : X ⊆ C) (half : 2*X.card ≤ C.card) :
    3*D*X.card ≤ 16*(t:ℤ)*(∑ e, HeightCut.width (core G C) X e) := by
  have a := EscapeMass.original G L R X (by exact_mod_cast hd) (inside.trans sub)
    (half.trans (card_le_card sub)) small t time
  rw [OuterPorts.split G C X inside] at a
  have b : D*(X.card:ℤ) ≤ 2*(t:ℤ)*((∑ e, HeightCut.width (core G C) X e) +
      ∑ i ∈ X, (core G C).lost i) := by exact_mod_cast a
  have vol : ∑ i ∈ X, (core G C).d i = D*X.card := by
    simp [core,mul_comm]
  have q := HeightCut.stable (core G C) h (8*t) (8*t) X (by positivity)
    (fun i hi => quiet i (inside hi)) (by rw [vol]; linarith)
  rw [vol] at q
  linarith

-- This implication is for the event in the node's own history, even
-- if the number of rounds and the core were chosen adaptively.
theorem fault (hd : 0 < D) (sub : C ⊆ R) (t : ℕ) (time : L.length ≤ t)
    (h : I → ℤ) (quiet : ∀ i ∈ C,
      HeightCut.q (core G C) h (8*t) (8*t) i ≤ 16*D)
    (X : Finset I) (inside : X ⊆ C) (half : 2*X.card ≤ C.card)
    (bad : 16*(t:ℤ)*(∑ e, HeightCut.width (core G C) X e) < 3*D*X.card) :
    1/16 < phi (rows (matrix G L) R) := by
  exact lt_of_not_ge fun small => (not_lt_of_ge
    (output G L R C hd sub small t time h quiet X inside half)) bad

end
end Route1.CoreExpansion
