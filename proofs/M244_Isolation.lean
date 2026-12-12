import M243_Fibers

namespace Route1.Isolation
open Classical Finset Fibers
noncomputable section
variable {E : Type} [Fintype E] {r : ℕ}
variable (X : Set (E → ℝ)) (c : E → ℝ)

def cost (x : Seed E r) (f : E → ℝ) :=
  ∑ j, (c j + ((x j).val:ℝ) + 1)*f j
def optimal (x : Seed E r) (f : E → ℝ) :=
  f ∈ X ∧ ∀ g ∈ X, cost c x f ≤ cost c x g
def clash (e : E) (x : Seed E r) :=
  ∃ f g, optimal X c x f ∧ optimal X c x g ∧ f e = 0 ∧ 0 < g e

def tie (x : Seed E r) := bit (∃ e, clash X c e x)

theorem support (x : Seed E r) (f g : E → ℝ)
    (a : optimal X c x f) (b : optimal X c x g)
    (nf : ∀ j, 0 ≤ f j) (ng : ∀ j, 0 ≤ g j)
    (diff : {j | 0 < f j} ≠ {j | 0 < g j}) : tie X c x = 1 := by
  unfold tie bit
  apply if_pos
  by_contra no
  apply diff
  ext j
  change 0 < f j ↔ 0 < g j
  constructor
  · intro h
    by_contra q
    exact no ⟨j,g,f,b,a,le_antisymm (le_of_not_gt q) (ng j),h⟩
  intro h
  by_contra q
  exact no ⟨j,f,g,a,b,le_antisymm (le_of_not_gt q) (nf j),h⟩

theorem delta (x : Seed E r) (e : E) (a b : Fin r) (f : E → ℝ) :
    cost c (Function.update x e b) f - cost c (Function.update x e a) f =
      ((b.val:ℝ)-a.val)*f e := by
  unfold cost
  rw [← sum_sub_distrib,sum_eq_single e]
  · simp; ring
  · intro j _ h
    simp [h]
  simp

theorem order (e : E) (x : Seed E r) (a b : Fin r)
    (left : clash X c e (Function.update x e a))
    (right : clash X c e (Function.update x e b)) : b ≤ a := by
  obtain ⟨f,_,A,_,zero,_⟩ := left
  obtain ⟨_,g,_,B,_,pos⟩ := right
  by_contra! h
  have lt : (a.val:ℝ) < b.val := by exact_mod_cast h
  have u := delta c x e a b f
  rw [zero,mul_zero] at u
  linarith only [u,delta c x e a b g,A.2 g B.1,B.2 f A.1,mul_pos (sub_pos.mpr lt) pos]

theorem bound (pos : 0 < r) (room : 8*Fintype.card E ≤ r) :
    average (r := r) (tie X c) ≤ 1/8 := by
  apply Fibers.union pos room (clash X c)
  intro e x a b u v
  exact le_antisymm (order X c e x b a v u) (order X c e x a b u v)

end
end Route1.Isolation
