import Mathlib.Tactic

namespace Route1.CutGraph

-- A crossing forest edge contributes its price and changes the
-- restricted true cut by at most that price.
inductive Path (w : ℝ) : ℝ → ℝ → Prop
  | init : Path w w 0
  | step {u c : ℝ} (prev : Path w u c) (v p : ℝ)
      (err : |v-u| ≤ p) : Path w v (c+p)

theorem deviation {w u c : ℝ} (tr : Path w u c) :
    |u-w| ≤ c := by
  induction tr with
  | init => simp
  | step _ _ _ h ih =>
    rw [abs_le] at h ih ⊢
    constructor <;> linarith [h.1, h.2, ih.1, ih.2]

theorem sandwich {w u c D : ℝ} (tr : Path w u c) (h : u ≤ D) (k : D ≤ 2*u) :
    w ≤ c + D ∧ c + D ≤ 2*w+3*c := by
  have z := abs_le.mp (deviation tr)
  constructor <;> linarith [z.1,z.2]

-- On any chosen orientation of the original side, each forest
-- atom contributes at most its price in absolute value.
theorem transfer {ι : Type} (s : Finset ι) (x p : ι → ℝ) (y D : ℝ)
    (hb : ∀ i ∈ s, |x i| ≤ p i) (ht : |y| ≤ D) :
    |(∑ i ∈ s, x i) + y| ≤ (∑ i ∈ s, p i) + D := by
  exact (abs_add_le _ _).trans
    (add_le_add ((Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum hb)) ht)

theorem survive {w u c D g old J : ℝ} (tr : Path w u c)
    (hi : D ≤ 2*u) (mono : c ≤ old) (gap : 2*w+3*old < J*|g|) :
    c+D < J*|g| := by
  linarith [(abs_le.mp (deviation tr)).2]

theorem uniform {w u c D K : ℝ} (tr : Path w u c)
    (hi : D ≤ 2*u) (cap : c ≤ K*w) :
    c+D ≤ (2+3*K)*w := by
  linarith [(abs_le.mp (deviation tr)).2]

end Route1.CutGraph
