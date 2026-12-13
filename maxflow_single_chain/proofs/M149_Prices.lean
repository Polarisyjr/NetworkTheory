import M145_Forest

namespace Route1.Prices

open Coarea Forest

variable {V E A : Type} [Fintype E] [Fintype A]

theorem two (a b : A → V) (w : A → ℝ) (hw : ∀ i, 0 ≤ w i)
    (Z X Y : Set V) (eq : ∀ v, ind Z v = |ind X v - ind Y v|)
    (small : tv a b w (ind Y) ≤ tv a b w (ind X)) :
    tv a b w (ind Z) ≤ 2 * tv a b w (ind X) := by
  apply le_trans (b := tv a b w (ind X) + tv a b w (ind Y)) _ (by linarith)
  unfold tv
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_le_sum
  intro i _
  rw [← mul_add, eq, eq]
  apply mul_le_mul_of_nonneg_left _ (hw i)
  apply le_trans (abs_abs_sub_abs_le _ _)
  rw [show ind X (a i) - ind Y (a i) - (ind X (b i) - ind Y (b i)) =
    ind X (a i) - ind X (b i) - (ind Y (a i) - ind Y (b i)) by ring]
  exact abs_sub _ _

-- X and Y are old fundamental cuts, taking Y empty off a virtual path.
-- Names outside the original vertex set may be made isolated.
def freeze (F : Layer V) (a b : E → V) (w : E → ℝ) (p old : V → V)
    (init : E → ℝ) (R : Set V) (roots : ∀ v ∈ R, F.par v = v)
    (covered : Snapshot.Protected old p R)
    (edited : ∀ i, init i ≠ w i → p (a i) ∈ R ∧ p (b i) ∈ R)
    (c d : A → V) (u : A → ℝ) (hu : ∀ i, 0 ≤ u i)
    (dom : ∀ S : Set V, tv a b init (ind S ∘ old) ≤ tv c d u (ind S))
    (path : ∀ k, ∃ X Y : Set V,
      (∀ v, ind (side F k) v = |ind X v - ind Y v|) ∧
      tv c d u (ind Y) ≤ tv c d u (ind X) ∧
      2*tv c d u (ind X) = F.price k) :
    Frozen F a b w p where
  old := old
  init := init
  R := R
  roots := roots
  covered := covered
  edited := edited
  cost := by
    intro k
    obtain ⟨X,Y,eq,small,price⟩ := path k
    rw [← cut_width, ← price]
    exact (dom _).trans (two c d u hu _ X Y eq small)

end Route1.Prices
