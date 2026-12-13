import M251_ProbeLaw

namespace Route1.NodeTape
open Finset Classical Bank Evolve ProbeLaw NodeLaw
noncomputable section
variable {I E : Type} [Fintype I] [Fintype E] {D : ℤ}

structure Result (I : Type) where
  time : ℕ
  log : List (Finset I)
  live : Finset I

variable (G : Lazy.Graph I E (D:ℝ)) (p : ℝ) (probe : Schedule I)

-- Stops before drawing any further vectors once the split test passes.
-- Equal terminal records can have different indices and continuations.
def tape : ℕ → ℕ → ℕ → List (Finset I) → Finset I → Law (Result I)
  | 0,t,_,L,R => FlatLaw.pure ⟨t,L,R⟩
  | n+1,t,j,L,R =>
    if 128*t*(Fintype.card I-R.card) ≥ Fintype.card I then FlatLaw.pure ⟨t,L,R⟩ else
    FlatLaw.bind (gate (state G L R) (12*j) (probe t R)) (fun stop =>
      if stop then FlatLaw.pure ⟨t,L,R⟩ else
      FlatLaw.bind (signs I) (fun g =>
        tape n (t+1) (if probe t R then j+1 else j)
          (history G p L R g) (active G p L R g)))

def fault (o : Result I) := Used.onEvent (finish G o.time o.live = 1)

theorem bit (t : ℕ) (L : List (Finset I)) (R : Finset I) :
    Used.flag (fault G ⟨t,L,R⟩) = finish G t R := by
  have h : finish G t R = 0 ∨ finish G t R = 1 := by
    unfold finish bad
    split_ifs <;> simp
  change Used.flag (Used.onEvent (finish G t R = 1)) = _
  rcases h with h|h <;> simp [h,Used.onEvent,Used.flag]

theorem exact_risk (n t j : ℕ) (L : List (Finset I)) (R : Finset I) :
    Bank.expect (tape G p probe n t j L R) (fun o => Used.flag (fault G o)) =
      risk G p probe n t j L R := by
  induction n generalizing t j L R with
  | zero => rw [tape,FlatLaw.point,bit,risk]
  | succ n ih =>
    rw [tape,risk]
    split
    · rename_i h
      rw [FlatLaw.point,bit,finish,if_pos h]
    rename_i h
    rw [FlatLaw.nested,mixture]
    simp only [if_true,Bool.false_eq_true,if_false,FlatLaw.point,bit,FlatLaw.nested,
      ProbeLaw.average,ih,finish,if_neg h]

end
end Route1.NodeTape
