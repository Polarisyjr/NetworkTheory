import Mathlib.Data.Real.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Logic.Relation
import Mathlib.Tactic

namespace Route1.Symmetry

lemma transGen_topo_lt {V : Type*} {edge : V → V → Prop} {pi : V → ℕ}
    (htopo : ∀ u v, edge u v → pi u < pi v) {u v : V}
    (hpath : Relation.TransGen edge u v) : pi u < pi v := by
  induction hpath with
  | single h => exact htopo _ _ h
  | tail _ hstep ih => exact Nat.lt_trans ih (htopo _ _ hstep)

theorem even_function_obstruction_and_dag
    {V : Type*} {edge : V → V → Prop} {pi : V → ℕ}
    (htopo : ∀ u v, edge u v → pi u < pi v) :
    (∀ (N : ℝ → ℝ), (∀ x, N (-x) = N x) → ∀ (C M d : ℝ), C < M →
      ¬ (N d ≤ C ∧ M ≤ N (-d))) ∧
    (∀ u v : V, Relation.ReflTransGen edge u v → Relation.ReflTransGen edge v u → u = v) := by
  constructor
  · intro N hsym C M d hCM ⟨h1, h2⟩
    rw [hsym] at h2
    linarith
  · intro u v huv hvu
    by_contra hne
    have h1 : Relation.TransGen edge u v :=
      (Relation.reflTransGen_iff_eq_or_transGen.mp huv).resolve_left (Ne.symm hne)
    have h2 : Relation.TransGen edge v u :=
      (Relation.reflTransGen_iff_eq_or_transGen.mp hvu).resolve_left hne
    have hlt1 : pi u < pi v := transGen_topo_lt htopo h1
    have hlt2 : pi v < pi u := transGen_topo_lt htopo h2
    exact Nat.lt_asymm hlt1 hlt2

end Route1.Symmetry
