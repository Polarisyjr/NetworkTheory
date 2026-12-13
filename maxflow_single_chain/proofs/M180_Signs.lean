import Mathlib.Tactic

namespace Route1.Signs
open Finset Classical
noncomputable section

variable {V : Type} [Fintype V]

def flip (v : V) (g : V → Bool) := Function.update g v (!(g v))
def r (g : V → Bool) (i : V) : ℝ := if g i then 1 else -1
def scalar (a : V → ℝ) (S : Finset V) (g : V → Bool) := ∑ i ∈ S, a i*r g i

omit [Fintype V] in
theorem involution (v : V) : Function.Involutive (flip v) := by
  intro g
  funext i
  by_cases h : i = v <;> simp [flip,h]

omit [Fintype V] in
theorem untouched (v : V) (g : V → Bool) (a : V → ℝ) (S : Finset V) (out : v ∉ S) :
    scalar a S (flip v g) = scalar a S g := by
  apply sum_congr rfl
  intro i hi
  have ne : i ≠ v := fun h => out (h ▸ hi)
  simp [flip,r,ne]

theorem symm (F : (V → Bool) → ℝ) (i : V) :
    ∑ g, F (flip i g) = ∑ g, F g :=
  Equiv.sum_comp (⟨flip i,flip i,involution i,involution i⟩ : (V → Bool) ≃ (V → Bool)) F

def count (V : Type) [Fintype V] : ℝ := Fintype.card (V → Bool)

theorem two (a : V → ℝ) (S : Finset V) :
    ∑ g, (scalar a S g)^2 = count V * ∑ i ∈ S, (a i)^2 := by
  induction S using Finset.induction_on with
  | empty => simp [scalar]
  | @insert i S hi ih =>
    let F := fun g => (scalar a (insert i S) g)^2
    have each (g) : F g + F (flip i g) = 2*((scalar a S g)^2+(a i)^2) := by
      have eq (g) : scalar a (insert i S) g = a i*r g i + scalar a S g :=
        sum_insert hi
      simp only [F,eq,untouched i g a S hi]
      cases h : g i <;> simp [r,flip,h] <;> ring
    have w := sum_congr (s₁ := univ) rfl (fun g _ => each g)
    rw [sum_add_distrib,symm F i,← mul_sum,sum_add_distrib,ih,sum_const,nsmul_eq_mul,
      card_univ] at w
    rw [sum_insert hi]
    unfold F count at *
    linarith

theorem four (a : V → ℝ) (S : Finset V) :
    ∑ g, (scalar a S g)^4 ≤ count V * (3*(∑ i ∈ S, (a i)^2)^2) := by
  induction S using Finset.induction_on with
  | empty => simp [scalar]
  | @insert i S hi ih =>
    let F := fun g => (scalar a (insert i S) g)^4
    have each (g) : F g + F (flip i g) =
        2*((scalar a S g)^4+6*(a i)^2*(scalar a S g)^2+(a i)^4) := by
      have eq (g) : scalar a (insert i S) g = a i*r g i + scalar a S g :=
        sum_insert hi
      simp only [F,eq,untouched i g a S hi]
      cases h : g i <;> simp [r,flip,h] <;> ring
    have w := sum_congr (s₁ := univ) rfl (fun g _ => each g)
    rw [sum_add_distrib,symm F i,← mul_sum,sum_add_distrib,sum_add_distrib,← mul_sum,
      two,sum_const,nsmul_eq_mul,card_univ] at w
    rw [sum_insert hi]
    have z : 0 ≤ count V * (a i)^4 := by unfold count; positivity
    unfold F count at *
    linarith

theorem positive (V : Type) [Fintype V] : 0 < count V := by
  unfold count
  positivity

end
end Route1.Signs
