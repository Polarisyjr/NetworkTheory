import M231_Install

namespace Route1.Drift
open Classical Finset ParentCuts Forest Coarea
noncomputable section

variable {V : Type} [Fintype V] {p : ℕ} {a b : Fin p → V}
variable (w : Fin p → ℝ) (T U : Parent a b)

def Priced : Prop := ∀ v, T.F.par v ≠ v → T.F.price v = w (T.id v)

theorem decrease (pos : ∀ f, 0 ≤ w f) (old : Priced w T) (new : Priced w U)
    (sub : ids U ⊆ ids T) (x : V → ℝ) : loss U.F x ≤ loss T.F x := by
  rw [Install.reindex U w new,Install.reindex T w old]
  apply sum_le_sum
  intro f _
  apply mul_le_mul_of_nonneg_right _ (abs_nonneg _)
  by_cases h : f ∈ ids U
  · simp [h,sub h]
  simp only [if_neg h]
  split
  · exact pos f
  exact le_rfl

def change {a b : Fin p → V} (x y : V → ℝ) (f : Fin p) :=
  w f*|(y (a f)-y (b f))-(x (a f)-x (b f))|

-- A lift changes at most one surviving difference in this forest.
-- The optional tag is allowed to refer to an edge deleted before the move.
def Move (x y : V → ℝ) (j : Option (Fin p)) (u : ℝ) :=
  0 ≤ u ∧ ∀ f ∈ ids T,
    (some f = j → change (a := a) (b := b) w x y f ≤ u) ∧
    (some f ≠ j → y (a f)-y (b f) = x (a f)-x (b f))

theorem step (pos : ∀ f, 0 ≤ w f) (old : Priced w T) {x y : V → ℝ}
    {j : Option (Fin p)} {u : ℝ} (move : Move w T x y j u) :
    loss T.F y ≤ loss T.F x+u := by
  rw [Install.reindex T w old, Install.reindex T w old]
  apply sub_le_iff_le_add'.mp
  unfold tv
  rw [← sum_sub_distrib]
  apply le_trans (b := ∑ f : Fin p, if some f = j then u else 0)
  · apply sum_le_sum
    intro f _
    by_cases h : f ∈ ids T
    · simp only [if_pos h]
      split
      · rename_i eq
        rw [← mul_sub]
        apply le_trans _ ((move.2 f h).1 eq)
        exact mul_le_mul_of_nonneg_left
          ((le_abs_self _).trans (abs_abs_sub_abs_le _ _)) (pos f)
      rw [(move.2 f h).2 (by assumption),sub_self]
    simp only [if_neg h,zero_mul,sub_zero]
    split
    · exact move.1
    exact le_rfl
  cases j with
  | none => simpa using move.1
  | some e => simp

inductive Trail (w : Fin p → ℝ) (T : Parent a b) (x : V → ℝ) :
    Parent a b → (V → ℝ) → ℝ → Prop
  | init (ok : Priced w T) : Trail w T x T x 0
  | next {U Y z y t j u} (path : Trail w T x U z t)
      (sub : ids Y ⊆ ids U) (new : Priced w Y) (move : Move w Y z y j u) :
      Trail w T x Y y (t+u)

theorem bound (pos : ∀ f, 0 ≤ w f) {x y : V → ℝ} {t : ℝ}
    (path : Trail w T x U y t) : Priced w U ∧ loss U.F y ≤ loss T.F x+t := by
  induction path with
  | init ok => exact ⟨ok,by simp⟩
  | next path sub new move ih =>
    exact ⟨new,(step _ _ pos new move).trans (by
      rw [← add_assoc]
      exact add_le_add ((decrease _ _ _ pos ih.1 new sub _).trans ih.2) le_rfl)⟩

end
end Route1.Drift
