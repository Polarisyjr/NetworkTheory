import M183_Terminal

namespace Route1.Layers

variable {V : Type}

/-- Every arc after augmentation was already present or is the reversal of
an arc on the chosen shortest path. Unreachable heights are capped at n. -/
theorem arc (d : V → ℕ) (old new : V → V → Prop)
    (before : ∀ u v, old u v → d v ≤ d u + 1)
    (change : ∀ u v, new u v → old u v ∨ d u = d v + 1)
    (u v : V) (a : new u v) : d v ≤ d u + 1 := by
  rcases change u v a with same|back
  · exact before u v same
  omega

-- New sources form a subset of the old sources. Each reachable non-source
-- has a predecessor along a shortest path.
theorem monotone (d e : V → ℕ) (new : V → V → Prop) (n : ℕ)
    (cap : ∀ u, d u ≤ n)
    (source : ∀ u, e u = 0 → d u = 0)
    (step : ∀ v, 0 < e v → e v < n → ∃ u, new u v ∧ e v = e u + 1)
    (edge : ∀ u v, new u v → d v ≤ d u + 1) (v : V) :
    d v ≤ e v := by
  suffices ∀ k, ∀ u, e u = k → d u ≤ k from this (e v) v rfl
  intro k
  induction k with
  | zero => exact fun u a => (source u a).le
  | succ k ih =>
    intro w hw
    by_cases h : e w < n
    · obtain ⟨u,a,r⟩ := step w (by omega) h
      have := ih u (by omega)
      have := edge u w a
      omega
    have := cap w
    omega

theorem again (u v x y z : ℕ) (first : v = u+1) (reverse : x = y+1)
    (later : v ≤ y) (last : x ≤ z) : u+2 ≤ z := by omega

theorem count (d : ℕ → ℕ) (n k : ℕ)
    (next : ∀ i, i+1 < k → d i+2 ≤ d (i+1))
    (bound : ∀ i, i < k → d i < n) : k ≤ n := by
  have a : ∀ i, i < k → i ≤ d i := by
    intro i
    induction i with
    | zero => simp
    | succ i ih =>
      intro hi
      have := ih (by omega)
      have := next i hi
      omega
  by_contra! h
  exact not_lt_of_ge (a n h) (bound n h)

end Route1.Layers
