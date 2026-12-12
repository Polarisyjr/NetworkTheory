import Mathlib.Tactic

namespace Route1.Lift

variable {V : Type}

-- A graph on a fixed set of physical vertices, with possibly isolated vertices.
abbrev Reach (F : V → V → Prop) := Relation.EqvGen F

theorem extend {F G : V → V → Prop} (inc : ∀ x y, F x y → G x y)
    {x y : V} (p : Reach F x y) : Reach G x y := by
  induction p with
  | rel x y h => exact .rel x y (inc x y h)
  | refl x => exact .refl x
  | symm x y _ ih => exact .symm x y ih
  | trans x y z _ _ ih jh => exact .trans x y z ih jh

theorem constant {F : V → V → Prop} (c : V → ℤ)
    (h : ∀ u v, F u v → c u = c v) {x y : V} (p : Reach F x y) :
    c x = c y := by
  induction p with
  | rel x y e => exact h x y e
  | refl => rfl
  | symm _ _ _ ih => exact ih.symm
  | trans _ _ _ _ _ ih jh => exact ih.trans jh

-- For cuts of deeper origin. F may already have had some links removed.
theorem lift (F G : V → V → Prop) (r : V → V)
    (inside : ∀ x, Reach F x (r x)) (uniform : ∀ x y, F x y → r x = r y)
    (fixedEnds : ∀ x y, G x y → r x = x ∧ r y = y) (x y : V) :
    Reach (fun a b => F a b ∨ G a b) x y ↔ Reach G (r x) (r y) := by
  constructor
  · intro p
    induction p with
    | rel a b h =>
      rcases h with e|e
      · rw [uniform a b e]
        exact .refl _
      · rw [(fixedEnds a b e).1, (fixedEnds a b e).2]
        exact .rel a b e
    | refl => exact .refl _
    | symm _ _ _ ih => exact .symm _ _ ih
    | trans _ _ _ _ _ ih jh => exact .trans _ _ _ ih jh
  · intro h
    exact .trans _ _ _ (extend (fun _ _ => Or.inl) (inside x))
      (.trans _ _ _ (extend (fun _ _ => Or.inr) h)
        (.symm _ _ (extend (fun _ _ => Or.inl) (inside y))))

-- A local side with no root cannot be joined to anything outside through G.
theorem local_side (F G : V → V → Prop) (side : V → ℤ)
    (internal : ∀ x y, F x y → side x = side y)
    (away : ∀ x y, G x y → side x = 0 ∧ side y = 0)
    (x y : V) (walk : Reach (fun a b => F a b ∨ G a b) x y) :
    side x = side y := by
  apply constant side _ walk
  intro u v h
  rcases h with e|e
  · exact internal u v e
  · exact (away u v e).1.trans (away u v e).2.symm

-- The net mass detected in one complete block only uses movement of original edges.
theorem block_cost {ι : Type} [Fintype ι] (d : ℕ → ι → ℝ) (w : ι → ℝ)
    (nw : ∀ e, 0 ≤ w e) (a : ℕ → ℝ) (n : ℕ)
    (budget : ∀ i < n, ∑ e, w e * |d i e| ≤ a i) :
    ∑ e, w e * |∑ i ∈ Finset.range n, d i e| ≤ ∑ i ∈ Finset.range n, a i := by
  have h := Finset.sum_le_sum (s := Finset.univ) (fun e _ =>
    mul_le_mul_of_nonneg_left (Finset.abs_sum_le_sum_abs (fun i => d i e) (Finset.range n)) (nw e))
  simp only [Finset.mul_sum] at h
  rw [Finset.sum_comm (s := Finset.univ) (t := Finset.range n)] at h
  exact h.trans (Finset.sum_le_sum fun i hi => budget i (Finset.mem_range.mp hi))

end Route1.Lift
