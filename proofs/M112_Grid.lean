import Mathlib.Tactic

namespace Route1.Grid

-- Split on an even number of ticks and carry the last tick locally.
theorem even_send (x t : ℕ) (ht : 2 ≤ t) (hx : t ≤ x) :
    x = 2*(x/2) + x%2 ∧ x%2 < t ∧ x ≤ 2*(2*(x/2)) := by
  omega

theorem replay (e : ℕ → ℝ) (u : ℝ) (h : e 0 = 0)
    (step : ∀ i, e (i+1) ≤ e i + u) (i : ℕ) : e i ≤ i*u := by
  induction i with
  | zero => simp [h]
  | succ i ih =>
    push_cast
    linarith [step i]

theorem projection (p z z' err : ℝ) (hp : 0 ≤ p)
    (good : p/2 ≤ z) (budget : 8192*err ≤ p)
    (noise : z ≤ 2*z' + 2*err) : p/8 ≤ z' := by
  linarith

-- E and F are energies divided by the degree. a is psi squared.
theorem average (p z' E F a L err drop : ℝ) (ha : 0 ≤ a) (hL : 0 ≤ L)
    (good : p/8 ≤ z') (budget : 8192*err ≤ a*p)
    (branch : a*z'/128 ≤ E) (noise : E ≤ 2*L*F + 4*err)
    (cost : F/2 ≤ drop) : a*p ≤ 8192*L*drop := by
  linarith [mul_le_mul_of_nonneg_left good ha, mul_le_mul_of_nonneg_left cost hL]

theorem sweep (p z' mass lost L err : ℝ) (hp : 0 ≤ p) (good : p/8 ≤ z')
    (budget : 8192*err ≤ p) (branch : z'/4 ≤ mass)
    (noise : mass ≤ 2*L*lost + 2*err) : p ≤ 128*L*lost := by
  linarith

end Route1.Grid
