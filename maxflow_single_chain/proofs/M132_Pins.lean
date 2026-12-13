import Mathlib.Tactic

namespace Route1.Pins

-- A terminal centre and its attached input have the same comparison value.
theorem tether {x y z w : ℝ} (copy : z = x) (held : w = y) :
    (z-w) - (x-y) = 0 := by rw [copy, held, sub_self]

-- A physical cut on the first tree crosses at most one retained edge.
theorem residual {a b r t : ℝ} (same : r = t) :
    (a-r)-(b-t) = a-b := by rw [same]; ring

theorem one_edge {u w η J : ℝ} (hw : 0 ≤ w) (hη : 0 ≤ η) (hj : 0 ≤ J)
    (paid : 8*J*η*(w+2*u) ≤ 1) : 8*J*(2*u*η) ≤ 1 := by
  nlinarith [mul_nonneg (mul_nonneg hj hη) hw]

-- More than ell marked points on one side can never become eligible again.
theorem expired {V : Type} [DecidableEq V] {a b s : Finset V} {l : ℕ}
    (sub : a ⊆ b) (bad : l < (a ∩ s).card) : l < (b ∩ s).card := by
  apply lt_of_lt_of_le bad
  apply Finset.card_le_card
  intro v hv
  exact Finset.mem_inter.mpr ⟨sub (Finset.mem_inter.mp hv).1, (Finset.mem_inter.mp hv).2⟩

-- Distinct old-root requests and local releases enter the next layer.
theorem forward {o f e r t : ℕ} (extra : e ≤ 4*o) (cuts : r ≤ o)
    (old : t ≤ o) : t+(f+e+r) ≤ f+6*o := by omega

theorem chain (o f : ℕ → ℕ) (h : f 0 = 0)
    (old : ∀ i, o (i+1) ≤ o i)
    (fresh : ∀ i, f (i+1) ≤ f i + 5*o i) (d : ℕ) :
    o d ≤ o 0 ∧ f d ≤ 5*d*o 0 := by
  induction d with
  | zero => simp [h]
  | succ d ih =>
    constructor
    · exact (old d).trans ih.1
    · have := fresh d
      rw [mul_add, add_mul]
      omega

-- With a first-tree fundamental cut on the M131 graph the deficit is linear.
theorem triangle {s r q J : ℝ} (hs : 0 ≤ s)
    (hq : 0 < q) (hr : 2 ≤ r) (hj : 9*r ≤ J) :
    3*((1+4*r+s)*q) < J*((2+s)*q) := by
  rw [← mul_assoc, ← mul_assoc]
  apply mul_lt_mul_of_pos_right _ hq
  nlinarith

end Route1.Pins
