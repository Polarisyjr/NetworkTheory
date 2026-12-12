import Mathlib.Tactic

namespace Route1.Rows

-- v original vertices of one batch, m live input edges at its construction.
-- D is its dyadic chunk size, B is the window scale k*P0.
theorem copies (v m D B j a : ℕ) (hd : 0 < D)
    (choice : m ≤ 2*D*v ∨ D = B) (peak : m ≤ 2*B*j)
    (ports : a*D ≤ 2*m + v*D) : a ≤ 5*v+4*j := by
  apply le_of_mul_le_mul_right _ hd
  rcases choice with h|h
  · nlinarith [show 0 ≤ j*D by omega]
  · subst B
    nlinarith [show 0 ≤ v*D by omega]

theorem volume (v m D a : ℕ) (small : D*v ≤ m)
    (ports : a*D ≤ 2*m + v*D) : a*(2*D) ≤ 6*m := by
  nlinarith

-- Count scans separately from emitted edits.
theorem scans (B t f b : ℕ) (mandatory : f = t) (repairs : b ≤ t) :
    (f+b)*B ≤ 2*B*t := by
  have h := Nat.mul_le_mul_right B repairs
  subst f
  nlinarith

theorem edits (s r t u a w : ℕ) (new : a ≤ s*r)
    (old : u ≤ s*r+t+a) (out : w ≤ a+u) (cap : r ≤ 2*t) :
    w ≤ (6*s+1)*t := by
  nlinarith [Nat.mul_le_mul_left s cap]

end Route1.Rows
