import Mathlib.Tactic

namespace Route1.Triangles

-- The next spine edge is strictly cheaper than the first.
theorem split {r s q : ℝ} (hr : 2 ≤ r) (ht : s ≤ 1)
    (hq : 0 < q) :
    (2+s)*(r*q) < (1+4*r+s)*q := by
  rw [← mul_assoc]
  apply mul_lt_mul_of_pos_right _ hq
  nlinarith

-- Truncation at the prescribed exception scale.
theorem trigger {u c H T : ℝ} (hc : 0 < c) (ht : T < H)
    (lo : H*c ≤ u) : T*c < u :=
  lt_of_lt_of_le (mul_lt_mul_of_pos_right ht hc) lo

-- A light pendant chosen in each round has unchanged MWU weight.
theorem row {P p W H j z a b : ℝ} (hp : 0 < p) (hw : 0 ≤ W)
    (hh : 0 ≤ H) (hz : 0 ≤ z)
    (hn : 512*z ≤ j) (hc : H*j ≤ 8*P*p)
    (regular : a ≤ P*W/2) (exceptional : b*p ≤ 4*H*z*W) :
    a+b ≤ P*W := by
  have h : 512*(H*z) ≤ 8*P*p := by
    nlinarith [mul_le_mul_of_nonneg_left hn hh]
  have h' : 8*(H*z) ≤ P*p := by nlinarith [mul_nonneg hh hz]
  have hb : b ≤ P*W/2 := by
    apply le_of_mul_le_mul_right _ hp
    nlinarith [mul_le_mul_of_nonneg_right h' hw]
  linarith

-- Exact terminal minimum when the remaining helper is put on either side.
theorem terminal {r s q : ℝ} (hr : 2 ≤ r) (hq : 0 ≤ q)
    (helper : Bool) :
    (2+s)*q ≤ q + (if helper then (4*r+s)*q else (1+s)*q) := by
  cases helper <;> simp <;> nlinarith

-- The top signal is far in the scalar test even with the m term.
theorem far {m s q : ℝ} (hm : m ≤ q) (hq : 0 ≤ q) (hs : 0 ≤ s) :
    (m + (2+s)*q)/2 ≤ (2+s)*q := by nlinarith

-- A chain of d contractions. All retained sides have zero demand.
theorem missed {r s q J : ℝ} {d : ℕ} (hq : 0 < q) (hs : 0 ≤ s)
    (hj : 1 < J) (cap : J ≤ r^d) :
    (2+s)*q < J*((2+s)*q) ∧
    J*((2+s)*q) ≤ (2+s)*(r^d*q) := by
  have pos : 0 < (2+s)*q := by positivity
  constructor
  · simpa using (mul_lt_mul_of_pos_right hj pos)
  · calc J*((2+s)*q) ≤ r^d*((2+s)*q) := mul_le_mul_of_nonneg_right cap pos.le
         _ = _ := by ring

-- The promised window schedule can have polynomial loss in input size.
theorem scale (r a b d : ℕ) (h : 2*b ≤ a*d) (hr : 1 ≤ r) :
    (r^a)^d * (r^b)^2 ≤ (r^d)^(2*a) := by
  rw [← pow_mul, ← pow_mul, ← pow_add, ← pow_mul]
  exact Nat.pow_le_pow_right hr (by nlinarith)

end Route1.Triangles
