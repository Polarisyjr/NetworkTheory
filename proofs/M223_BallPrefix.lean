import M222_RootScale

namespace Route1.BallPrefix
open Classical Finset Star Routes Predecessors ParentCuts RootScale
noncomputable section
variable {V : Type} {p n m : ℕ} (G : Input V p)

theorem positive (f : Fin p) : 0 ≤ length G.c G.w f :=
  div_nonneg (add_nonneg (mul_nonneg (by positivity) (G.hw f))
    (sum_nonneg fun i _ => G.hw i)) (G.pos f).le

variable {N : Node V} (O : Order G N n)
include O in
theorem distances (x : V) (hx : x ∈ N.U) : 0 ≤ N.dist x := by
  suffices ∀ k : ℕ, ∀ v ∈ N.U, O.index v ≤ k → 0 ≤ N.dist v from this _ x hx le_rfl
  intro k
  induction k using Nat.strong_induction_on with
  | h k ih =>
    intro v hv le
    by_cases eq : v = N.o
    · rw [eq,O.label.zero]
    obtain ⟨u,hu,lt,e,_,tight⟩ := O.pred v hv eq
    rw [tight]
    exact add_nonneg (ih _ (lt.trans_le le) _ hu le_rfl) (positive G e)

variable (P : Parts N m) (r : ℝ)

def central (same : (P.child P.mid).o = N.o)
    (ball : ∀ v ∈ N.U, v ∈ (P.child P.mid).U ↔ N.dist v ≤ r) :
    Search G (P.child P.mid) N.dist 0 where
  d := fun _ => 0
  order := O.index
  start := rfl
  limit := fun _ _ => le_rfl
  prev := by
    intro v hv ne
    have inside := ((P.cell P.mid _).mp hv).1
    rw [same] at ne
    obtain ⟨u,hu,lt,e,link,tight⟩ := O.pred v inside ne
    have ub := (ball v inside).mp hv
    exact ⟨u,(ball u hu).mpr (by linarith [positive G e]),lt,e,link,by linarith⟩

-- A nonempty remainder with no missing tight predecessor must still
-- contain a bridge candidate. Strict order handles distance ties.
include O in
theorem frontier (free : Set V) (live : free.Nonempty) (sub : free ⊆ N.U)
    (out : N.o ∉ free)
    (closed : ∀ v ∈ free, ∀ u ∈ N.U, ∀ e, joins (G.a e) (G.b e) u v →
      N.dist v = N.dist u + length G.c G.w e → u ∈ free ∨ u ∈ (P.child P.mid).U) :
    ∃ v ∈ free, ∃ u ∈ (P.child P.mid).U, ∃ e, joins (G.a e) (G.b e) u v ∧
      N.dist v = N.dist u + length G.c G.w e := by
  obtain ⟨x,hx⟩ := live
  suffices ∀ k : ℕ, ∀ y ∈ free, O.index y ≤ k →
      ∃ v ∈ free, ∃ u ∈ (P.child P.mid).U, ∃ e, joins (G.a e) (G.b e) u v ∧
        N.dist v = N.dist u + length G.c G.w e from this _ x hx le_rfl
  intro k
  induction k using Nat.strong_induction_on with
  | h k ih =>
    intro y hy le
    have ne : y ≠ N.o := fun e => out (e ▸ hy)
    obtain ⟨u,hu,lt,e,link,tight⟩ := O.pred y (sub hy) ne
    rcases closed y hy u hu e link tight with l|l
    · exact ih _ (lt.trans_le le) u l le_rfl
    exact ⟨y,hy,u,l,e,link,tight⟩

end
end Route1.BallPrefix
