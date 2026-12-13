import Mathlib.Tactic

namespace Route1.Cones

-- A failed sweep interval costs more than twice its starting volume.
theorem sweep (b : ℕ) (v area : ℕ → ℝ)
    (limit : v b < 2^b*v 0)
    (upper : ∀ i < b, area i ≤ 2*v (i+1)) :
    ∃ i < b, area i ≤ 4*v i := by
  by_contra! bad
  have grow (i : ℕ) (hi : i ≤ b) : 2^i*v 0 ≤ v i := by
    induction i with
    | zero => simp
    | succ i ih =>
      rw [pow_succ]
      have lt : i < b := hi
      linarith [bad i lt, upper i lt, ih lt.le]
  exact (not_le.mpr limit) (grow b le_rfl)

-- r is the ball threshold. x is the cone root's distance, possibly far beyond r.
theorem radii (R r x E B C : ℝ)
    (h1 : R/3 ≤ r) (h2 : r ≤ R/2) (h3 : r ≤ x) (h4 : E ≤ R/12)
    (hb : B ≤ r) (hc : C ≤ R-x+E) :
    B ≤ 3*R/4 ∧ C ≤ 3*R/4 ∧ B+C ≤ R+E := by
  constructor
  · linarith
  constructor <;> linarith

-- a is the child additive-error coefficient. No small-bridge assumption.
theorem stitch (a E R B C dp l dx dy tb tc : ℝ)
    (ha : 0 ≤ a) (ha' : a ≤ 1) (he : 0 ≤ E)
    (hs : B+C ≤ R+E) (bridge : dp+l = dx)
    (center : tb ≤ dp+a*B) (cone : tc ≤ dy-dx+E+a*C) :
    tb+l+tc ≤ dy+a*R+2*E := by
  linarith [mul_le_mul_of_nonneg_left hs ha, mul_le_mul_of_nonneg_right ha' he]

-- Each first-separated edge pays at its unique separating node.
theorem recurse {ι : Type*} [Fintype ι] (child size : ι → ℝ)
    (M K t cost : ℝ) (hm : 0 ≤ K) (ht : 0 ≤ t)
    (mass : ∑ i, size i ≤ M) (cut : cost ≤ K*M)
    (step : ∀ i, child i ≤ t*K*size i) :
    cost + ∑ i, child i ≤ (t+1)*K*M := by
  have hs := Finset.sum_le_sum (s := Finset.univ) (fun i _ => step i)
  rw [← Finset.mul_sum] at hs
  linarith [mul_le_mul_of_nonneg_left mass (mul_nonneg ht hm)]

-- The row bound is exactly for the fundamental-cut ratios used in MWU.
theorem weighted (p W K Z H : ℝ) (hp : 0 < p) (h : H = 2*p*W)
    (cost : p*Z ≤ K*H) : Z ≤ (2*K)*W := by
  apply le_of_mul_le_mul_left _ hp
  rw [h] at cost
  linarith

end Route1.Cones
