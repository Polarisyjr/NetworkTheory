import Mathlib.Tactic

namespace Route1.CubeChain

-- Within-copy and between-copy energy pay the two parts of the variance.
theorem gap (D e f u v : ℝ) (hd : 0 ≤ D) (hv : 0 ≤ v)
    (inside : D*u ≤ 8*e) (between : D*v ≤ 2*f) :
    D*(u+v) ≤ 8*(e+f) := by
  linarith [mul_nonneg hd hv]

-- M106 cannot scan a nonempty set of size at most 8/9 on this block.
theorem no_scan (D n x w p : ℝ) (hd : 0 < D) (hn : 0 < n)
    (hx : 0 < x) (small : 9*x ≤ 8*n)
    (expansion : D*x*(n-x) ≤ 8*n*w) (psi : 512*p ≤ 1) :
    p*D*x < w := by
  apply lt_of_mul_lt_mul_left _ (show 0 ≤ 8*n by positivity)
  have hu := mul_le_mul_of_nonneg_left small (show 0 ≤ D*x by positivity)
  have hp := mul_le_mul_of_nonneg_right psi (show 0 ≤ D*x*n by positivity)
  linarith [show 0 < D*x*n by positivity]

-- A parent has t children at each vertex. Its output degree is 2*s.
theorem ratio (s t : ℕ) (w : ℕ → ℕ)
    (step : ∀ i, w (i+1) = s*t*w i) (L : ℕ) :
    2*s*w L = s^L*(t^L*(2*s*w 0)) := by
  induction L with
  | zero => simp
  | succ i ih =>
    rw [step, pow_succ, pow_succ t]
    calc
      _ = s*t*(2*s*w i) := by ring
      _ = _ := by rw [ih]; ring

-- s=2^q, q*L=s, t=s^a. The input uses 2^s * 2*s * t^L ports.
theorem growth (q L s a : ℕ) (hs : s = 2^q) (hl : q*L = s)
    (hq : q+1 ≤ s) :
    2^s * (2*s) * (s^a)^L ≤ (s^L)^(a+2) := by
  have he : s^L = 2^s := by
    calc
      s^L = (2^q)^L := by rw [← hs]
      _ = 2^s := by rw [← pow_mul, hl]
  have hp : 2*s ≤ 2^s := by
    calc
      2*s = 2^(q+1) := by rw [pow_succ, ← hs, mul_comm]
      _ ≤ 2^s := Nat.pow_le_pow_right (by decide) hq
  rw [show (s^a)^L = (s^L)^a by rw [← pow_mul, ← pow_mul, mul_comm a], he]
  apply le_trans (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hp))
  rw [pow_add]
  exact le_of_eq (by ring)

end Route1.CubeChain
