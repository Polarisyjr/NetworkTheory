import M212_Trims

namespace Route1.Split
open Finset Classical Decision Levels Replay OuterPorts CutChange Evolve
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {D : ℤ}
variable (G : Lazy.Graph I E (D:ℝ)) (p : ℝ)

inductive Reach : ℕ → List (Finset I) → Finset I → Prop
  | start : Reach 0 [] univ
  | go {t L R} (prev : Reach t L R)
      (stay : 128*t*(Fintype.card I-R.card) < Fintype.card I) (g : I → Bool) :
      Reach (t+1) (history G p L R g) (active G p L R g)

variable {t : ℕ} {L : List (Finset I)} {R : Finset I}

theorem invariant (hd : 0 < D) (hp : 0 < p) (r : Reach G p t L R) :
    cheap G p R ∧ Fintype.card I ≤ 17*R.card ∧ L.length ≤ t ∧ (t = 0 → R = univ) := by
  induction r with
  | start => exact ⟨start G p,by rw [card_univ]; omega,le_rfl,fun _ => rfl⟩
  | @go t L R prev stay g ih =>
    obtain ⟨a,b⟩ := keep G hd p hp L R g ih.1
    have h : 128*(Fintype.card I-R.card) ≤ Fintype.card I := by
      by_cases z : t = 0
      · simp [ih.2.2.2 z]
      exact le_trans (Nat.mul_le_mul_right _ (show 128 ≤ 128*t by omega)) stay.le
    exact ⟨a,by omega,(Evolve.length G p L R g).trans (Nat.succ_le_succ ih.2.2.1),by simp⟩

def Price (C : Finset I) :=
  variation G (mark C) ≤ 16*p*D*(min C.card (Fintype.card I-C.card):ℕ)

theorem bill (hd : 0 < D) (hp : 0 < p) (C : Finset I) (h : cheap G p C)
    (balance : Fintype.card I ≤ 17*C.card) : Price G p C := by
  have le : C.card ≤ Fintype.card I := card_le_univ _
  have bd : Fintype.card I-C.card ≤ 16*min C.card (Fintype.card I-C.card) := by omega
  have q : (Fintype.card I:ℝ)-C.card ≤ 16*(min C.card (Fintype.card I-C.card):ℕ) := by
    rw [← Nat.cast_sub le]
    exact_mod_cast bd
  unfold Price
  apply h.trans
  linarith [mul_le_mul_of_nonneg_left q (show 0 ≤ p*(D:ℝ) by positivity)]

theorem recurse (hd : 0 < D) (hp : 0 < p) (r : Reach G p t L R)
    (stop : Fintype.card I ≤ 128*t*(Fintype.card I-R.card)) (ht : 0 < t) :
    Price G p R ∧ Fintype.card I ≤ 128*t*min R.card (Fintype.card I-R.card) := by
  obtain ⟨h,a,_⟩ := invariant G p hd hp r
  refine ⟨bill G p hd hp R h a,?_⟩
  rcases le_total R.card (Fintype.card I-R.card) with m|m
  · rw [min_eq_left m]
    exact a.trans (Nat.mul_le_mul_right _ (by omega))
  rw [min_eq_right m]
  exact stop

theorem output (hd : 0 < D) (hp : 0 < p) (one : p ≤ 1) (r : Reach G p t L R)
    (stay : 128*t*(Fintype.card I-R.card) < Fintype.card I) (ht : 0 < t)
    (C : Finset I) (run : Trims.Chain G (8*t) R C) :
    Price G p C ∧ Fintype.card I < 2*C.card ∧ C ⊆ R := by
  obtain ⟨sub,a,h⟩ := Trims.large G hd p hp one t ht R C (invariant G p hd hp r).1 stay run
  exact ⟨bill G p hd hp C h (by omega),a,sub⟩

end
end Route1.Split
