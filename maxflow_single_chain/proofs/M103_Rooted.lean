import Mathlib.Tactic

namespace Route1.Rooted

theorem two_sides (x y u v : ℝ) (hx : |x| ≤ u) (hy : |y| ≤ v)
    (h : v ≤ u) : |x-y| ≤ 2*u :=
  le_trans (abs_sub x y) (by linarith)

theorem project (x y a b : ℝ) :
    |(|x-y| - |a-b|)| ≤ |x-a| + |y-b| := by
  apply le_trans (abs_abs_sub_abs_le _ _)
  rw [show x-y-(a-b) = (x-a)-(y-b) by ring]
  exact abs_sub _ _

theorem nested (s : ℕ → Finset ℕ) (n : ℕ) (h : Antitone s)
    (ne : (s n).Nonempty) : ∃ v, ∀ i ≤ n, v ∈ s i := by
  obtain ⟨v,hv⟩ := ne
  exact ⟨v, fun _ hi => h hi hv⟩

end Route1.Rooted
