import Mathlib.Tactic

namespace Route1.Cross

theorem stable {V : Type} [DecidableEq V] (X : Finset V) (a b : V) (y : V → ℝ)
    (s : ℝ) (same : a ∈ X ↔ b ∈ X) :
    (y a + if a ∈ X then s else 0) - (y b + if b ∈ X then s else 0) = y a - y b := by
  simp only [same, add_sub_add_right_eq_sub]

theorem removed {V : Type} [DecidableEq V] (X R : Finset V) (a b : V)
    (notify : ¬(a ∈ X ↔ b ∈ X) → a ∈ R ∧ b ∈ R)
    (retained : ¬(a ∈ R ∧ b ∈ R)) : a ∈ X ↔ b ∈ X := by
  by_contra h
  exact retained (notify h)

theorem endpoints {V E : Type} [DecidableEq V] (s : Finset E) (a b : E → V)
    {L : ℕ} (low : s.card ≤ L) : (s.image a ∪ s.image b).card ≤ 2*L := by
  have ha : (s.image a).card ≤ L := le_trans Finset.card_image_le low
  have hb : (s.image b).card ≤ L := le_trans Finset.card_image_le low
  have h := Finset.card_union_le (s.image a) (s.image b)
  omega

-- Relative histograms remain exact after lazily shifting the entire node.
theorem offset {a b k : ℤ} : (a+k)-(b+k) = a-b := by ring

theorem merge {v child parent limit : ℤ}
    (sub : parent ≤ child) (live : v-parent ≤ limit) :
    v-child ≤ limit := by omega

-- A root with absolute minimum nonnegative need not inspect larger buckets.
theorem prune {v parent limit : ℤ}
    (hp : 0 ≤ parent) (discard : limit < v-parent) : limit < v := by omega

-- Extra links, each of tiny weight, can still disable a count-based test.
theorem pad {V : Type} (x : V → Bool) {a b : V} (diff : x a ≠ x b) (v : V) :
    x a ≠ x v ∨ x v ≠ x b := by
  by_cases h : x a = x v
  · exact Or.inr (h ▸ diff)
  · exact Or.inl h

end Route1.Cross
