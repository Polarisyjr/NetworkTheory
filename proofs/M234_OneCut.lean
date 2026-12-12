import M233_StableLayer

namespace Route1.OneCut
open Finset Classical Coarea Forest ParentCuts Drift
noncomputable section
variable {V E : Type} [Fintype V] [Fintype E] {p : ℕ} {a b : Fin p → V}
variable (T : Parent a b) (w : Fin p → ℝ)

-- Any indicator constant across the forest includes a cut lifted
-- through its root map, or one disjoint from both endpoints.
omit [Fintype V] in
theorem free (x y : V → ℝ) (d : ℝ) (S : Set V)
    (shift : ∀ v, y v = x v + d*ind S v)
    (flat : ∀ v, T.F.par v ≠ v → ind S v = ind S (T.F.par v)) :
    Move w T x y none 0 := by
  refine ⟨le_rfl,?_⟩
  rintro _ ⟨v,h,rfl⟩
  refine ⟨by simp,fun _ => ?_⟩
  rw [shift,shift]
  rcases T.link v h with ⟨l,r⟩|⟨l,r⟩ <;> rw [l,r,flat v h] <;> ring

omit [Fintype V] in
theorem local_move (x y : V → ℝ) (d : ℝ) (k : V) (live : T.F.par k ≠ k)
    (shift : ∀ v, y v = x v+d*ind (side T.F k) v)
    (u : ℝ) (pos : 0 ≤ u) (pay : w (T.id k)*|d| ≤ u) :
    Move w T x y (some (T.id k)) u := by
  refine ⟨pos,?_⟩
  intro f hf
  have eq : (y (a f)-y (b f))-(x (a f)-x (b f)) =
      d*(indicator T (T.id k) (a f)-indicator T (T.id k) (b f)) := by
    rw [shift,shift,slot T k live]
    ring
  constructor
  · intro same
    have h := Option.some.inj same
    unfold change
    rw [eq,abs_mul,identity T f hf,h,if_pos rfl,mul_one]
    exact pay
  intro ne
  apply sub_eq_zero.mp
  rw [eq]
  have a := identity T f hf (T.id k)
  rw [if_neg (fun h => ne (congrArg some h.symm))] at a
  rw [abs_eq_zero.mp a,mul_zero]

-- Cost of the still-live installations since the last simultaneous reset.
-- All inactive dates are filled by zero. An amount may be discarded.
theorem budget {m l : ℕ} (I : Quiet.Input V E)
    (dates : m ≤ Fintype.card E) (slot : Fin m → Option (Fin l))
    (u : Fin m → Fin l → ℝ)
    (small : ∀ i j, u i j ≤ if slot i = some j then 1 else 0) :
    ∑ j, ∑ i, u i j ≤ Quiet.W I := by
  rw [sum_comm]
  have h (i) : ∑ j, u i j ≤ 1 := by
    apply le_trans (sum_le_sum (s := univ) (fun j _ => small i j))
    cases slot i <;> simp
  apply le_trans (sum_le_sum (s := univ) (fun i _ => h i))
  simp only [sum_const,card_univ,Fintype.card_fin,nsmul_eq_mul,mul_one]
  exact le_add_of_le_of_nonneg (by exact_mod_cast dates)
    (sum_nonneg fun f _ => mul_nonneg (I.cost f).1 (abs_nonneg _))

end
end Route1.OneCut
