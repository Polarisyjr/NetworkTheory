import Mathlib.Tactic

namespace Route1.Parallel

theorem bridge {a b r : ℝ} (hab : b < a) (hr : 0 < r) :
    r*b+r*b < r*a+r*b := by
  nlinarith

theorem load {a b q d : ℝ} (ha : a ≤ (2+4*d)*q) (hb : b ≤ 3*d*q)
    (hd : 2 ≤ d) (hq : 0 ≤ q) :
    a+b ≤ 8*d*q := by nlinarith

-- The last vertex of every ordinary branch is connected directly to the source.
theorem untouched {V : Type} (r : Finset V) (X : Set V) [DecidablePred (· ∈ X)]
    (few : 2 * (r.filter (· ∉ X)).card ≤ r.card) :
    r.card ≤ 2 * (r.filter (· ∈ X)).card := by
  have h := Finset.filter_card_add_filter_neg_card_eq_card (s := r) (p := (· ∈ X))
  omega

theorem miss {r q s a J w : ℝ} (hr : 0 ≤ r) (hq : 0 ≤ q)
    (hs : s ≤ 1) (hj : 0 ≤ J) (cap : 12*J ≤ a) (cut : r*(a*q) ≤ 2*w) :
    J*(2*r*((2+s)*q)) ≤ w := by
  have hi : 2*J*(2*r*((2+s)*q)) ≤ r*(a*q) := by
    have h : 4*J*(2+s) ≤ a := by nlinarith
    convert mul_le_mul_of_nonneg_right h (mul_nonneg hr hq) using 1 <;> ring
  linarith

theorem exponent (d a b t : ℕ) (h : 2*(a+b) ≤ a*t) (hd : 1 ≤ d) :
    (d^a)^(2*t)*(d^(a+b))^2 ≤ (d^t)^(3*a) := by
  rw [← pow_mul, ← pow_mul, ← pow_add, ← pow_mul]
  exact Nat.pow_le_pow_right hd (by nlinarith)

end Route1.Parallel
