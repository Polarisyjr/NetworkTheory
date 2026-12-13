import Mathlib.Tactic

namespace Route1.Rank

-- The independent chord test is relative to costs on a fixed forest.
theorem chord {x y z L : ℝ} {n : ℕ}
    (arc : |x-y| ≤ L) (path : |y-z| ≤ n*L) :
    |x-z| ≤ ((n:ℝ)+1)*L := by
  rw [abs_le] at arc path ⊢
  constructor <;> linarith [arc.1, arc.2, path.1, path.2]

theorem weight {h w f s L : ℝ} (hl : 0 < L)
    (cache : h ≤ 2*f) (round : w ≤ 2*h) (heavy : 4 ≤ w*L)
    (response : f*s ≤ 1) (low : -L ≤ s) :
    |s| ≤ L := by
  have a : 1 ≤ f*L := by nlinarith
  have b : 0 < f := by
    by_contra! hb
    nlinarith
  rw [abs_le]
  exact ⟨low, le_of_mul_le_mul_left (response.trans a) b⟩

theorem count {a r m : ℕ} (hm : 1 ≤ m) (s : ℕ) (many : s ≤ a*r) :
    m^s * m^(31*s) ≤ (m^(32*a))^r := by
  rw [← pow_add, ← pow_mul]
  exact Nat.pow_le_pow_right hm (by nlinarith)

-- Sum a truncated geometric series without an infinite probability space.
theorem sum_bound {x : ℝ} (hx : 0 ≤ x) (lo : x ≤ 1/2) (n : ℕ) :
    (∑ i ∈ Finset.range n, x^(i+1)) ≤ 2*x := by
  induction n with
  | zero => simp; linarith
  | succ n ih =>
    rw [Finset.sum_range_succ']
    simp_rw [show ∀ i : ℕ, x^(i+1+1) = x^(i+1)*x from fun i => pow_succ _ _]
    rw [← Finset.sum_mul]
    norm_num
    nlinarith [mul_le_mul_of_nonneg_right ih hx]

theorem minor {a R s e u : ℕ} (excess : e ≤ u)
    (sparse : a*u < s) (radius : s ≤ (2*R+1)*e)
    (small : 2*R+1 ≤ a) : False := by
  nlinarith [Nat.mul_le_mul small excess]

theorem contraction {a R e v u s : ℕ}
    (rank : e ≤ v+u) (sparse : a*u < s) (radius : s ≤ (2*R+1)*e) :
    a*e < a*v+(2*R+1)*e := by
  nlinarith [Nat.mul_le_mul_left a rank]

end Route1.Rank
