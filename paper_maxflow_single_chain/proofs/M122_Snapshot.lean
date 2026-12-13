import Mathlib.Tactic

namespace Route1.Snapshot

variable {V E : Type}

-- Outside the current activation set, an old point has exactly the same
-- preimage in the physical graph. New names are always activated.
def Protected (old new : V → V) (R : Set V) : Prop :=
  ∀ v, old v ≠ new v → old v ∈ R ∧ new v ∈ R

-- r and s are consecutive root projections. Every old point changing its
-- representative moves to a new root in its old tree component.
theorem forward (old new r s : V → V) (R D : Set V)
    (h : Protected old new R)
    (fixed : ∀ x ∈ R, s x = x)
    (split : ∀ v, r (old v) ≠ s (old v) →
      s (old v) ∈ D ∧ r (s (old v)) = r (old v)) :
    Protected (r ∘ old) (s ∘ new) (D ∪ R ∪ r '' (D ∪ R)) := by
  intro v hv
  simp only [Function.comp_apply] at hv ⊢
  by_cases hm : old v = new v
  · rw [← hm] at hv ⊢
    obtain ⟨hd, hr⟩ := split v hv
    exact ⟨Or.inr ⟨s (old v), Or.inl hd, hr⟩, Or.inl (Or.inl hd)⟩
  obtain ⟨ha, hb⟩ := h v hm
  rw [fixed _ hb]
  exact ⟨Or.inr ⟨old v, Or.inr ha, rfl⟩, Or.inl (Or.inr hb)⟩

-- The root requests accumulate throughout a single installation.
theorem accumulate (a b c : V → V) (R S : Set V)
    (h : Protected a b R) (k : Protected b c S) :
    Protected a c (R ∪ S) := by
  intro v hv
  by_cases h1 : a v = b v
  · rw [h1] at hv ⊢
    exact ⟨Or.inr (k _ hv).1, Or.inr (k _ hv).2⟩
  by_cases h2 : b v = c v
  · rw [← h2]
    exact ⟨Or.inl (h _ h1).1, Or.inl (h _ h1).2⟩
  exact ⟨Or.inl (h _ h1).1, Or.inr (k _ h2).2⟩

theorem unchanged (a b : V → V) (R : Set V) (h : Protected a b R)
    (X : Set V) (away : ∀ x ∈ R, x ∉ X) (v : V) : a v ∈ X ↔ b v ∈ X := by
  by_cases he : a v = b v
  · rw [he]
  exact iff_of_false (away _ (h _ he).1) (away _ (h _ he).2)

open Classical in
noncomputable def width [Fintype E] (u v : E → V) (w : E → ℝ)
    (p : V → V) (X : Set V) :=
  ∑ e, if (p (u e) ∈ X ↔ p (v e) ∈ X) then 0 else w e

open Classical in
theorem frozen [Fintype E] (a b : V → V) (R : Set V)
    (h : Protected a b R) (X : Set V) (away : ∀ x ∈ R, x ∉ X)
    (u v : E → V) (w z : E → ℝ)
    (edited : ∀ e, w e ≠ z e → b (u e) ∈ R ∧ b (v e) ∈ R) :
    width u v w a X = width u v z b X := by
  unfold width
  apply Finset.sum_congr rfl
  intro e _
  simp only [unchanged a b R h X away]
  by_cases he : w e = z e
  · rw [he]
  have hu := away _ (edited _ he).1
  have hv := away _ (edited _ he).2
  simp [hu,hv]

end Route1.Snapshot
