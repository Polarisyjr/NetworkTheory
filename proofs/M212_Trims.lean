import M211_CutChange

namespace Route1.Trims
open Finset Classical Decision Levels Replay OuterPorts CutChange
noncomputable section
variable {I E : Type} [Fintype E] {D : ℤ}
variable (G : Lazy.Graph I E (D:ℝ)) (b : ℤ)

-- Only actual removals are recorded here. Heights may change between
-- any two removals. Vertices outside C are padded below the threshold.
inductive Chain (R : Finset I) : Finset I → Prop
  | start : Chain R R
  | trim {C : Finset I} (past : Chain R C) (S : Finset I) (sub : S ⊆ C)
      (h : I → ℤ) (a : ℤ) (cut : ∀ i, i ∈ S ↔ a ≤ h i)
      (thin : 16*b*(∑ i ∈ HeightCut.band h b S a, (core G C).d i) ≤ ∑ i ∈ S, (core G C).d i)
      (high : ∀ i ∈ S, 14*(core G C).d i ≤ HeightCut.q (core G C) h b b i) :
      Chain R (C \ S)

theorem account (R C : Finset I) (pos : 0 < b) (run : Chain G b R C) :
    C ⊆ R ∧ 16*b*bd G C + 13*D*((R.card:ℤ)-C.card) ≤ 16*b*bd G R := by
  induction run with
  | start => simp
  | @trim C past S sub h a cut thin high ih =>
    have charge := HeightCut.trim (core G C) h b b S a pos.le cut thin high
    have vol : (∑ i ∈ S, (core G C).d i) = D*S.card := by simp [core,mul_comm]
    rw [vol] at charge
    have eq := congrArg (fun w => 16*b*w) (change G C S sub)
    dsimp only at eq
    refine ⟨(sdiff_subset.trans ih.1),?_⟩
    rw [card_sdiff sub,Nat.cast_sub (card_le_card sub)]
    linarith only [ih.2,charge,eq]

variable [Fintype I]

theorem large (hd : 0 < D) (p : ℝ) (hp : 0 < p) (one : p ≤ 1)
    (t : ℕ) (ht : 0 < t) (R C : Finset I) (old : cheap G p R)
    (stay : 128*t*(Fintype.card I-R.card) < Fintype.card I)
    (run : Chain G (8*t) R C) :
    C ⊆ R ∧ Fintype.card I < 2*C.card ∧ cheap G p C := by
  obtain ⟨sub,h⟩ := account G (8*t) R C (by positivity) run
  have cr := card_le_card sub
  have rn : R.card ≤ Fintype.card I := card_le_univ _
  have cr' : (C.card:ℝ) ≤ R.card := by exact_mod_cast cr
  have rn' : (R.card:ℝ) ≤ Fintype.card I := by exact_mod_cast rn
  have d : 0 < (D:ℝ) := by exact_mod_cast hd
  have t' : (1:ℝ) ≤ t := by exact_mod_cast ht
  have key : 128*(t:ℝ)*variation G (mark C) +
      13*(D:ℝ)*((R.card:ℝ)-C.card) ≤ 128*t*variation G (mark R) := by
    rw [orig,orig]
    have cast := (Int.cast_le (R := ℝ)).mpr h
    push_cast at cast
    linarith
  have drop : variation G (mark C) ≤ variation G (mark R) := by
    apply le_of_mul_le_mul_left _ (show 0 < 128*(t:ℝ) by positivity)
    exact (le_add_of_nonneg_right (mul_nonneg (by positivity) (sub_nonneg.mpr cr'))).trans key
  refine ⟨sub,?_,drop.trans (old.trans (mul_le_mul_of_nonneg_left
    (sub_le_sub_left cr' _) (by positivity)))⟩
  have a : 128*(t:ℝ)*((Fintype.card I:ℝ)-R.card) < Fintype.card I := by
    rw [← Nat.cast_sub rn]
    exact_mod_cast stay
  have b : variation G (mark R) ≤ (D:ℝ)*((Fintype.card I:ℝ)-R.card) :=
    old.trans (mul_le_mul_of_nonneg_right (mul_le_of_le_one_left d.le one) (sub_nonneg.mpr rn'))
  have x : 13*((R.card:ℝ)-C.card) < Fintype.card I := by
    apply lt_of_mul_lt_mul_left _ d.le
    linarith [mul_lt_mul_of_pos_left a d,mul_le_mul_of_nonneg_left b (show 0 ≤ 128*(t:ℝ) by positivity),
      mul_nonneg (show 0 ≤ 128*(t:ℝ) by positivity) (positive G (mark C))]
  have y := mul_le_mul_of_nonneg_right t' (sub_nonneg.mpr rn')
  have z : (Fintype.card I:ℝ) < 2*C.card := by linarith
  exact_mod_cast z

end
end Route1.Trims
